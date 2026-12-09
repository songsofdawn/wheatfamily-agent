"""提取 22 座的归档证据并做一次有界参考比对。"""
from collections import Counter, defaultdict
from hashlib import sha256 as digest
from pathlib import Path
import re
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from replay_panels import (EXACT_HV, HMM_NAMES, MAIN, MODES, OUT, PREVIOUS, PRIOR, PROJECT_META, REPLAY,
                           ROOT, RULES, SDR, TA_SHORT_SCOPE, WORK, catalog, dump, emit, fasta_records, indexed,
                           read_json, relative, require, sha256, src_dir, tsv)
from evidence import grouping, joined, yes
from classify_species import homology
from families.build_reference_catalog import write_fasta
from phase02b_models import align
from inputs import version


QUEUE=REPLAY/"comparison/manual_review_queue.tsv"
CMP=REPLAY/"comparison"
CATALOG=PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv"
ISO_CATALOG=PREVIOUS/"integration/Triticeae_SDR_isoform_evidence.tsv"
FOCUS=("AET1Gv20441900","TuG1812G0100001929.01","HORVU.MOREX.r3.1HG0047060")
ANCHORS=("historical:783","historical:785","P21218","Q8W3D9","historical:233","historical:236",
         "historical:302","historical:304")
CLUSTER_REP={"historical:783","historical:785","historical:233","historical:236","historical:302","historical:304"}
PATTERNS={"cofactor_like":r"TG...G.G","catalytic_YxxxK_like":r"Y...K"}
ALIGN=HERE/"alignments"


class Provenance:
    def __init__(self):
        self.input={}
        self.known={}
        for stage in (PREVIOUS,PRIOR,REPLAY):
            m=read_json(stage/"run_manifest.json")
            self.known.update({p:r["sha256"] for p,r in m["artifacts"].items()})
        for manifest in (OUT/"historical_input_manifest.tsv",PRIOR/"historical_input_manifest.tsv",
                         PREVIOUS/"input_manifest.tsv",REPLAY/"input_manifest.tsv"):
            self.known.update({r["path"]:r["sha256"] for r in tsv(manifest)})

    def lock(self,path,role):
        name=relative(path)
        if name not in self.input:
            d=sha256(path)
            prior=self.known.get(name)
            require(not prior or prior==d,f"归档输入 SHA-256 不符：{name}")
            self.input[name]=dict(path=name,role=role,bytes=path.stat().st_size,sha256=d,prior_sha256=prior or "NA")
        return path

    def read(self,path,role):
        return tsv(self.lock(path,role))

    def verify(self):
        for r in self.input.values():
            p=ROOT/r["path"]
            require(p.stat().st_size==r["bytes"] and sha256(p)==r["sha256"],f"归档输入在整理中改变：{r['path']}")
        emit(HERE/"input_manifest.tsv",(self.input[k] for k in sorted(self.input)))


def sequence_catalog(prov, selected, proteins):
    result=[]
    seen=set()
    entries=catalog()
    prov.lock(ROOT/"database/metadata/genome_catalog.json","reference_assembly")
    for sid,group in sorted(grouping(selected.values(),"species_id").items()):
        wanted=indexed(group,"protein_id")
        organism=entries[sid]
        path=prov.lock(ROOT/organism["files"]["protein"],"original_protein_fasta")
        rel=ROOT/f"database/genomes/{sid}/processed/gene_transcript_protein.tsv"
        official=indexed((r for r in prov.read(rel,"official_id_mapping") if r["protein_fasta_id"] in wanted),"protein_fasta_id")
        require(official.keys()==wanted.keys(),f"{sid} 蛋白 ID 关联不全")
        for h,raw in fasta_records(path):
            pid=h[0]
            if pid not in wanted:
                continue
            r=wanted[pid]
            seq=raw.decode("ascii")
            require(r["gene_id"]==official[pid]["gene_id"] and r["transcript_id"]==official[pid]["transcript_id"],
                    f"{sid}/{pid} 基因和转录本无法回溯")
            require(digest(raw).hexdigest()==r["sequence_sha256"],f"{sid}/{pid} 原蛋白序列摘要不符")
            key=(sid,pid)
            proteins[key]=seq
            seen.add(key)
            token=f"C{len(result)+1:03}"
            result.append(dict(species=sid,scientific_name=organism["scientific_name"],cultivar=organism["cultivar"],
               assembly_version=organism["assembly_accession"],annotation_version=organism["annotation_version"],
               **{k:r[k] for k in ("gene_id","stable_locus_key","protein_id","transcript_id","gff_transcript_id",
                    "cds_fasta_id","sequence_sha256","exact_sequence_group","official_representative",
                    "rule_selected_representative","cds_integrity","translation_status","model_integrity","model_flags")},
               length_aa=len(seq.removesuffix("*")),alignment_id=token,source_fasta=relative(path),
               known_Hv_self_exact_match=(sid,pid)==("Hv",EXACT_HV)))
    require(seen==selected.keys(),"未找到全部官方蛋白")
    return result


def panel_proteins(prov):
    meta=indexed((r for r in prov.read(PROJECT_META,"reference_metadata") if r["reference_id"] in (*ANCHORS,MAIN)),"reference_id")
    fasta=prov.lock(SDR/"phase02b/reference/sdr_reference_expanded.fasta","reference_sequences")
    seqs={h[0]:s.decode() for h,s in fasta_records(fasta) if h[0] in meta}
    require(seqs.keys()==meta.keys(),"缺少锚点序列")
    rows=[]
    for i,rid in enumerate((*ANCHORS,MAIN),1):
        r=meta[rid]
        seq=seqs[rid]
        require(digest(seq.encode()).hexdigest()==r["sequence_sha256"],f"锚点序列变动 {rid}")
        rows.append(dict(reference_id=rid,alignment_id=f"R{i:02}",family=r["family"],species=r["species"],
            label=r["label"],partition=r["partition"],cluster=r["cluster"],length_aa=len(seq.removesuffix("*")),
            sequence_sha256=r["sequence_sha256"],source=r["source"],source_version=r["source_version"],
            included_in_alignment=rid!=MAIN,represents_cluster_for_conservation=rid in CLUSTER_REP,
            special_note="excluded_from_MSA_as_exact_Hv_target_match" if rid==MAIN else
                         "same_cluster_as_Q42850_and_historical783" if r["cluster"]==meta[MAIN]["cluster"] else "NA"))
    return rows,seqs


def archive_hits(prov, members):
    domains=[]; hmms=[]; positive=[]; negative=[]; trees=[]
    policy={(r["origin"],r["model"]):r for r in prov.read(PREVIOUS/"config/hmm_model_policy.tsv","frozen_hmm_calibration")
            if r["path"]!="NA"}
    pf={r["accession"].split(".")[0]:r["role"] for r in prov.read(SDR/"reference/metadata/sdr_model_registry.tsv","frozen_pfam_roles")}
    tables=grouping(members,"species")
    meta_all=indexed(prov.read(PROJECT_META,"reference_hit_annotations"),"reference_id")
    for sid,group in sorted(tables.items()):
        items={r["protein_id"]:r for r in group}
        archived=src_dir(sid)
        for label in HMM_NAMES:
            path=archived/f"{label}.tsv"
            for r in prov.read(path,"archived_domain_or_hmm_hits"):
                if r["protein_id"] not in items:
                    continue
                base=dict(species=sid,gene_id=items[r["protein_id"]]["gene_id"],source_file=relative(path),search_layer=label)
                if label in {"multi","pfam_sensitivity_ga","far"}:
                    role="FAR_component" if label=="far" else pf[r["model"].split(".")[0]]
                    domains.append(base|r|dict(profile_role=role,passes_core_coverage=(
                        role=="core" and yes(r["passed"]) and float(r["hmm_coverage"])>=RULES["core_hmm_coverage"])))
                else:
                    origin="phase02b_rebuilt" if label=="family" else "phase02_rebuilt"
                    m=policy[origin,r["model"]]
                    hmms.append(base|r|{k:m[k] for k in ("family","origin","phase02b_status","phase02c_status",
                        "sequence_cutoff","domain_cutoff","identity_use")})
        for mode in MODES:
            pos=WORK/mode/sid/"runs"/("expanded_blast" if sid=="Ta" else f"{sid}/expanded_positive")/"blast.tsv"
            for r in prov.read(pos,"existing_three_panel_positive_hits"):
                if r["protein_id"] in items:
                    h={k:float(r[k]) for k in ("pident","query_coverage","target_coverage")}
                    ref=meta_all[r["query_id"]]
                    positive.append(dict(species=sid,gene_id=items[r["protein_id"]]["gene_id"],panel=mode,
                         reference_family=ref["family"],reference_species=ref["species"],reference_label=ref["label"],
                         reference_cluster=ref["cluster"],v03_homology_gate_passed=homology(h),source_file=relative(pos),**r))
            path=WORK/mode/sid/"scoped_tree_assessments.tsv"
            for r in prov.read(path,"existing_local_tree_assessment"):
                if r["protein_id"] in items:
                    trees.append(dict(species=sid,gene_id=items[r["protein_id"]]["gene_id"],panel=mode,source_file=relative(path),**r))
        for cohort,path in (("v03_negative", archived/("negative_blast" if sid=="Ta" else "v03_negative")/"blast.tsv"),
                            ("supplemental",TA_SHORT_SCOPE if sid=="Ta" else archived/"supplemental_negative/blast.tsv")):
            for r in prov.read(path,"archived_competing_homology"):
                if r["protein_id"] in items:
                    negative.append(dict(species=sid,gene_id=items[r["protein_id"]]["gene_id"],cohort=cohort,
                                         source_file=relative(path),**r))
    emit(HERE/"pfam_far_domain_hits.tsv",domains)
    emit(HERE/"family_hmm_hits.tsv",hmms)
    emit(HERE/"positive_blast_hsps.tsv",positive)
    emit(HERE/"competing_blast_hsps.tsv",negative,
         list(negative[0]) if negative else ["species","gene_id","cohort","source_file","query_id","protein_id"])
    emit(HERE/"archived_local_tree_evidence.tsv",trees,
         ["species","gene_id","panel","source_file","scope","protein_id","anchors","aligned_sites",
          "families","candidate_family","support","supported","membership_changed"])
    emit(HERE/"SDR73C_SDR7C_model_calibration.tsv",[r for r in policy.values() if r["family"] in {"SDR73C","SDR7C"}])
    return domains


def clean(sequence):
    return sequence.removesuffix("*").replace("*","X")


def site_columns(ali, anchors):
    clusters={family:[r["alignment_id"] for r in anchors if r["family"]==family and r["represents_cluster_for_conservation"]]
              for family in ("SDR73C","SDR7C")}
    summary=[]
    for i in range(len(next(iter(ali.values())))):
        views={k:Counter(ali[name][i] for name in refs if ali[name][i] not in {"-","X","?"}) for k,refs in clusters.items()}
        for family,other in (("SDR73C","SDR7C"),("SDR7C","SDR73C")):
            own=views[family]
            opposite=views[other]
            n=sum(own.values())
            diff=sum(opposite.values())
            if n>=2 and diff>=2 and n>=.8*len(clusters[family]) and diff>=.6*len(clusters[other]):
                residue,count=own.most_common(1)[0]
                if count/n>=.8 and opposite[residue]/diff<=.3:
                    summary.append(dict(alignment_column=i+1,family=family,conserved_residue=residue,own_clusters=n,
                         same_own_clusters=count,opposite_clusters=diff,opposite_same_clusters=opposite[residue],
                         interpretation="small_anchor_panel_descriptive_only"))
    return summary


def make_alignments(members, proteins, anchors, refs, domains, locus_panel):
    ALIGN.mkdir(exist_ok=True)
    frozen=read_json(PRIOR/"execution_snapshot.json")["versions"]["mafft"]
    require(version("mafft","--version","v")==frozen,"MAFFT 版本与已验证环境不同")
    target_by_token={r["alignment_id"]:r for r in members}
    seq_ref={r["alignment_id"]:clean(refs[r["reference_id"]]) for r in anchors if r["included_in_alignment"]}
    populated={token:clean(proteins[r["species"],r["protein_id"]]) for token,r in target_by_token.items()}
    pairs=seq_ref|populated
    original = ALIGN/"review_proteins_official.fasta"
    write_fasta(original,((r["protein_id"],proteins[r["species"],r["protein_id"]]) for r in members))
    write_fasta(ALIGN/"reference_sequences.fasta",refs.items())
    fasta,out=ALIGN/"bounded_alignment_input.fasta",ALIGN/"bounded_alignment.fasta"
    write_fasta(fasta,pairs.items())
    align(ROOT,ALIGN,fasta,out)
    ali={h[0]:s.decode() for h,s in fasta_records(out)}
    require(ali.keys()==pairs.keys() and len({len(s) for s in ali.values()})==1,"MAFFT 序列集合或长度异常")
    require(all(s.replace("-","")==pairs[k] for k,s in ali.items()),"比对改变了残基")
    expected_hv=next(r["alignment_id"] for r in members if r["known_Hv_self_exact_match"])
    require(sum(s==pairs[expected_hv] for s in seq_ref.values())==0,"大麦精确自匹配进入参考锚点比对")
    stats=[]
    for token,record in target_by_token.items():
        for anchor in anchors:
            name=anchor["alignment_id"]
            if name not in ali:
                continue
            paired=[(a,b) for a,b in zip(ali[token],ali[name],strict=True) if a not in {"-","X","?"} and b not in {"-","X","?"}]
            matches=sum(a==b for a,b in paired)
            stats.append(dict(species=record["species"],gene_id=record["gene_id"],protein_id=record["protein_id"],
                anchor=anchor["reference_id"],anchor_family=anchor["family"],anchor_cluster=anchor["cluster"],
                aligned_residues=len(paired),identity_fraction=round(matches/len(paired),6) if paired else "NA",
                candidate_coverage=round(len(paired)/len(pairs[token]),6),anchor_coverage=round(len(paired)/len(pairs[name]),6)))
    emit(HERE/"alignment_pair_summary.tsv",stats)
    scope=grouping(members,"stable_locus_key")
    tree_rows=[]
    for key, group in scope.items():
        gp=locus_panel[key]["primary"]
        r=next(x for x in group if x["protein_id"]==gp["evidence_protein"])
        tree_rows.append(dict(alignment_id=r["alignment_id"],species=r["species"],gene_id=r["gene_id"],
             original_id=r["protein_id"],record_type="locus_evidence_isoform",family=gp["formal_family"],
             cluster=r["exact_sequence_group"],cds_integrity=r["cds_integrity"],model_integrity=r["model_integrity"],
             q42850_exact_candidate_only=r["known_Hv_self_exact_match"]))
    for r in anchors:
        if r["included_in_alignment"]:
            tree_rows.append(dict(alignment_id=r["alignment_id"],species=r["species"],gene_id="NA",original_id=r["reference_id"],
                 record_type="archived_reference",family=r["family"],cluster=r["cluster"],cds_integrity="NA",
                 model_integrity="NA",q42850_exact_candidate_only=False))
    emit(ALIGN/"phylogeny_input_manifest.tsv",tree_rows)
    names=[r["alignment_id"] for r in tree_rows]
    cols=[i for i in range(len(next(iter(ali.values())))) if any(ali[k][i]!="-" for k in names)]
    write_fasta(ALIGN/"phylogeny_alignment.fasta",((k,"".join(ali[k][i] for i in cols)) for k in names))
    write_fasta(ALIGN/"phylogeny_sequences.fasta",((k,pairs[k]) for k in names))
    projected=site_columns(ali,anchors)
    emit(HERE/"reference_conserved_columns.tsv",projected,["alignment_column","family","conserved_residue",
                                                          "own_clusters","same_own_clusters","opposite_clusters",
                                                          "opposite_same_clusters","interpretation"])
    projection=[]
    for token,r in target_by_token.items():
        seq=ali[token]
        positions=dict(zip((i for i,c in enumerate(seq,1) if c!="-"),range(1,len(pairs[token])+1)))
        for site in projected:
            col=site["alignment_column"]
            observed=seq[col-1]
            projection.append(dict(species=r["species"],gene_id=r["gene_id"],protein_id=r["protein_id"],**site,
                                   candidate_position=positions.get(col,"NA"),candidate_residue=observed,
                                   match=observed==site["conserved_residue"]))
    emit(HERE/"candidate_conserved_site_projection.tsv",projection,
         ["species","gene_id","protein_id","alignment_column","family","conserved_residue","own_clusters","same_own_clusters",
          "opposite_clusters","opposite_same_clusters","interpretation","candidate_position","candidate_residue","match"])
    passed=defaultdict(list)
    for d in domains:
        if yes(d["passed"]) and d["profile_role"]=="core":
            passed[d["species"],d["protein_id"]].append((int(d["protein_from"]),int(d["protein_to"]),d["model"]))
    motifs=[]
    for token,seq in pairs.items():
        r=target_by_token.get(token)
        columns=[i for i,c in enumerate(ali[token],1) if c!="-"]
        for label,rx in PATTERNS.items():
            for match in re.finditer(rx,seq):
                models=joined(m for a,b,m in passed[r["species"],r["protein_id"]] if a<=match.start()+1 and match.end()<=b) if r else "NA"
                motifs.append(dict(alignment_id=token,record_type="candidate" if r else "archived_reference",
                    species=r["species"] if r else next(a["species"] for a in anchors if a["alignment_id"]==token),
                    gene_id=r["gene_id"] if r else "NA",protein_or_reference=r["protein_id"] if r else
                         next(a["reference_id"] for a in anchors if a["alignment_id"]==token),
                    pattern=label,substring=match.group(),protein_from=match.start()+1,protein_to=match.end(),
                    msa_from=columns[match.start()],msa_to=columns[match.end()-1],inside_ga_core_profiles=models,
                    interpretation="sequence_pattern_only"))
    emit(HERE/"motif_observations.tsv",motifs)
    return dict(command=["mafft","--quiet","--auto","--thread","1","--out",out.name,fasta.name],version=frozen,
                alignment_sequences=len(ali),alignment_columns=len(next(iter(ali.values()))),
                tree_ready_sequences=len(names),tree_ready_columns=len(cols),conserved_columns=len(projected),
                exact_Q42850_excluded=True)


def historical(prov, queue_ids):
    history=list(prov.read(CMP/"historical_17_locus_review.tsv","verified_historical_17"))
    expected={(r["species"],r["gene_id"]):r for r in prov.read(PRIOR/"comparison/changed_loci.tsv","historical_source_comparison")}
    before=prov.read(PRIOR/"reassessment/ta_unified_isoform_comparison.tsv","historical_isoform_pairs")
    prior_iso=indexed(before,"protein_id")
    old=list(prov.read(PRIOR/"runs/blast/replay_inputs/historical_supplemental.tsv","historical_candidate_native_negatives"))
    new=list(prov.read(TA_SHORT_SCOPE,"historical_full_stat_negatives"))
    aa,bb=grouping(old,"protein_id"),grouping(new,"protein_id")
    ap,bp=[grouping(prov.read(PRIOR/"runs/blast/replay_inputs"/f"{name}.tsv","historical_positive_query_comparison"),"protein_id")
           for name in ("historical_positive","unified_positive")]
    def best(rows):
        return max(rows,key=lambda h:(float(h["bitscore"]),-float(h["evalue"]),h["query_id"]),default={})
    result=[]; raw=[]
    for r in history:
        key=(r["species"],r["gene_id"])
        require(r["gene_id"]==expected[key]["gene_id"],"历史座不全")
        positive=yes(r["prior_positive_reference_changed"])
        for pid in r["prior_affected_proteins"].split(";"):
            source=prior_iso[pid]
            checks=dict(prior_best_positive=best(ap[pid]),normalized_best_positive=best(bp[pid]),
                        prior_best_hard_negative=best(aa[pid]),normalized_best_hard_negative=best(bb[pid]))
            for phase,prefix in (("prior","before"),("normalized","after")):
                for name in ("best_positive","best_hard_negative"):
                    require(checks[f"{phase}_{name}"].get("query_id","NA")==source[f"{prefix}_{name}_query_id"],
                            f"原始 HSP 与历史最佳命中不符 {pid}/{phase}/{name}")
            raw.append(dict(species=r["species"],gene_id=r["gene_id"],protein_id=pid,comparison_type="positive_query_exchange" if positive
                else "supplemental_search_space_reporting",prior_best_positive=source["before_best_positive_query_id"],
                normalized_best_positive=source["after_best_positive_query_id"],
                prior_best_supplemental=source["before_best_hard_negative_query_id"],
                normalized_best_supplemental=source["after_best_hard_negative_query_id"],
                old_supplemental_hsps=len(aa[pid]),new_supplemental_hsps=len(bb[pid]),
                **{f"{label}_{field}":h.get(field,"NA") for label,h in checks.items() for field in ("evalue","bitscore")},
                source_file=relative(PRIOR/"reassessment/ta_unified_isoform_comparison.tsv")))
        flags=[yes(v) for k,v in r.items() if k.startswith("control_reproduces_prior_")]
        require(len(flags)==5 and all(flags),f"历史重放不一致：{key}")
        result.append(r|dict(in_queue=key in queue_ids,review_basis="historical_evidence_reconciled",
                            change_reason="positive_reference_exchange_same_SDR73C_group" if positive else
                                          "reporting_space_increased_supplemental_hits_dropped"))
    emit(HERE/"historical_17_locus_audit.tsv",result)
    emit(HERE/"historical_17_isoform_causes.tsv",raw)
    return result


def main():
    prov=Provenance()
    queue=list(prov.read(QUEUE,"confirmed_22_locus_queue"))
    queue_ids={(r["species"],r["gene_id"]) for r in queue}
    require(len(queue)==len(queue_ids)==22,"人工复核范围不是 22 座")
    ids={r["stable_locus_key"] for r in queue}
    selected={(r["species_id"],r["protein_id"]):r for r in prov.read(ISO_CATALOG,"original_isoform_catalog") if r["stable_locus_key"] in ids}
    official={r["stable_locus_key"]:r for r in prov.read(CATALOG,"original_gene_catalog") if r["stable_locus_key"] in ids}
    require(official.keys()==ids,"官方候选基因座缺失")
    proteins={}
    iso_meta=sequence_catalog(prov,selected,proteins)
    sizes=Counter(r["stable_locus_key"] for r in iso_meta)
    require(all(sizes[k]==int(r["isoform_count"]) for k,r in official.items()),"异构体数量与原名录不符")
    emit(HERE/"isoform_inventory.tsv",iso_meta)
    selected_keys={(s,r["gene_id"],pid) for (s,pid),r in selected.items()}
    iso_panel=[r for r in prov.read(REPLAY/"isoform_panel_evidence.tsv","three_panel_isoform_replay")
               if (r["species"],r["gene_id"],r["protein_id"]) in selected_keys]
    locus_panel=[r for r in prov.read(REPLAY/"locus_panel_evidence.tsv","three_panel_locus_replay") if r["stable_locus_key"] in ids]
    require(len(iso_panel)==3*len(selected) and len(locus_panel)==3*len(ids),"三面板异构体或基因座证据不全")
    emit(HERE/"isoform_three_panel_results.tsv",iso_panel)
    emit(HERE/"locus_three_panel_results.tsv",(r|{k:official[r["stable_locus_key"]][k] for k in
         ("scientific_name","cultivar","assembly_version","annotation_version","chromosome","start","end","strand",
          "representative_transcript_id","representative_protein_id")} for r in locus_panel))
    panel=defaultdict(dict)
    for r in locus_panel:
        panel[r["stable_locus_key"]][r["panel"]]=r
    anchors,refs=panel_proteins(prov)
    emit(ALIGN/"reference_anchor_manifest.tsv",anchors)
    domains=archive_hits(prov,iso_meta)
    historical_rows=historical(prov,queue_ids)
    provenance=make_alignments(iso_meta,proteins,anchors,refs,domains,panel)
    for name,reason in (("hv_exact_match_replay_check.tsv","self_match_exclusion"),
                        ("three_unqualified_hits_review.tsv","weak_homology_controls")):
        emit(HERE/name,list(prov.read(CMP/name,reason)))
    prov.verify()
    dump(HERE/"evidence_receipt.json",dict(queue_loci=len(ids),isoforms=len(iso_meta),historical_loci=len(historical_rows),
         historical_overlap=sum(r["in_queue"] for r in historical_rows),archives_verified=len(prov.input),
         alignment=provenance,stage="manual_review_preparation",experimental_validation="not_performed",
         search_or_hmm_training_performed=False,next_action="awaiting_manual_review"))
    print(f"证据整理完成：{len(ids)} 座、{len(iso_meta)} 个蛋白异构体、{len(historical_rows)} 个历史座",flush=True)


if __name__=="__main__":
    main()
