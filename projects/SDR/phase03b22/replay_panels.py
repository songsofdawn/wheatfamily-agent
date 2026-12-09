"""仅对确认范围重放三套阳性面板，保留原 v0.3 分类及困难阴性审计。"""
from collections import Counter, defaultdict
import csv
from functools import partial
import gzip
from pathlib import Path
import shutil
from unittest.mock import patch

from search_missing import (CONTROL, EXACT_HV, MAIN, OUT, PANELS, PREVIOUS, PRIOR, ROOT, RULES, SDR, SPECIES, dump,
                            emit, fasta_records, indexed, read_json, relative, require, sha256, tsv)
from audit_inputs import A, HARD, V03, src_dir
from audit_members import negative_isoform, negative_verdict
from classify import load_blast
import classify as wheat
import classify_species as grass
from evidence import ADMITTED, FORMAL, admitted_families, grouping, joined, original, present, yes
from families.run_blast_search import FIELDS
from inputs import catalog
from integrate import named_family
from phase02b_benchmark import old_rows
import phase02b_phylogeny as phylogeny


REPLAY = OUT/"replay"
WORK = OUT/"runs/panel_replay"
MODES = {"baseline":"baseline_291", "primary":"main_Q42850_292", "control":"control_historical783_292"}
HMM_NAMES = ("multi","pfam_sensitivity_ga","family","old_hmm","far")
PROJECT_META = SDR/"phase02b/reference/sdr_reference_metadata.tsv"
TA_SHORT_SCOPE = PRIOR/"runs/blast/replay_inputs/unified_supplemental.tsv"


def hold_provenance():
    search = indexed(tsv(OUT/"historical_input_manifest.tsv"),"path")
    prior = indexed(tsv(PRIOR/"historical_input_manifest.tsv"),"path")
    baseline = indexed(tsv(PREVIOUS/"input_manifest.tsv"),"path")
    old_outputs = read_json(PREVIOUS/"run_manifest.json")["artifacts"]
    checkpoint = read_json(OUT/"checkpoint_manifest.json")["artifacts"]
    panel_receipt = indexed(tsv(PANELS/"sha256_manifest.tsv"),"file")
    locked = {}

    def lock(path, reason, expected=""):
        key=relative(path)
        if key in locked:
            return
        ref=search.get(key) or prior.get(key) or baseline.get(key) or old_outputs.get(key) or checkpoint.get(key) or panel_receipt.get(key)
        digest=sha256(path)
        historical=expected or (ref["sha256"] if ref else "")
        require(not historical or digest==historical,f"归档输入校验失败：{key}")
        locked[key]=dict(path=key,role=reason,bytes=path.stat().st_size,sha256=digest,
                         expected_sha256=historical or "NA")

    for r in search.values():
        lock(ROOT/r["path"],"search_checkpoint_historical_input",r["sha256"])
    for table in (OUT/"new_single_query_hits.tsv",OUT/"paired_reference_hits.tsv",OUT/"hv_exact_match.tsv",
                  OUT/"search_manifest.json",OUT/"baseline_291_receipts.tsv",OUT/"checkpoint_manifest.json",
                  PRIOR/"comparison/changed_loci.tsv",PRIOR/"reassessment/ta_unified_gene_assessments.tsv",
                  PRIOR/"reassessment/ta_unified_isoform_comparison.tsv",PRIOR/"reassessment_receipt.json",
                  PRIOR/"targeted_blast_receipt.json",PRIOR/"run_manifest.json",
                  PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv",V03,HARD,PROJECT_META,
                  SDR/"phase02b/reference/sdr_reference_expanded.fasta",SDR/"phase02c/runs/panel_sequences.fasta",
                  A/"Ta_SDR_model_policy.tsv",Path(wheat.__file__),Path(grass.__file__),Path(phylogeny.__file__),
                  PREVIOUS/"audit_members.py",PREVIOUS/"integrate.py",ROOT/"scripts/phase02b_benchmark.py",
                  PREVIOUS/"config/query_reference_metadata.tsv",PREVIOUS/"config/hmm_model_policy.tsv",
                  PREVIOUS/"config/v03_execution_snapshot.yaml",PANELS/"sha256_manifest.tsv"):
        lock(table,"replay_rule_or_observed_evidence")
    for scope in ("At","Os","external_curated"):
        p=SDR/"phase02b"/f"runs/{scope}/negative_blast/blast_queries.fasta"
        if p.is_file():
            lock(p,"legacy_tree_reference")
    ta_supp_expected = read_json(PRIOR/"targeted_blast_receipt.json")["replay_input_sha256"]["unified_supplemental.tsv"]
    lock(TA_SHORT_SCOPE,"Ta_verified_full_stat_supplemental_hits",ta_supp_expected)
    for r in tsv(PANELS/"sha256_manifest.tsv"):
        lock(ROOT/r["file"],"approved_panel",r["sha256"])
    for r in tsv(OUT/"baseline_291_receipts.tsv"):
        lock(ROOT/r["file"],"frozen_291_hits",r["sha256"])
    for sid in SPECIES:
        directory=src_dir(sid)
        _,gene,iso=original(sid)[:3]
        for path in (gene,iso,ROOT/catalog()[sid]["files"]["gff3"],ROOT/catalog()[sid]["files"]["cds"],
                     directory/sid/"local_trees/tree_assessments.tsv" if sid=="Ta" else directory/"local_trees/tree_assessments.tsv",
                     *(directory/f"{name}.tsv" for name in HMM_NAMES)):
            lock(path,"original_annotation_or_candidate_evidence")
        if sid=="Ta":
            lock(directory/"negative_blast/blast.tsv","v03_negative")
        else:
            for cohort in ("v03_negative","supplemental_negative"):
                lock(directory/cohort/"blast.tsv","v03_negative_or_supplemental")
    emit(REPLAY/"input_manifest.tsv",(locked[k] for k in sorted(locked)))
    return locked


def scope_rows():
    latest=set()
    for r in tsv(OUT/"new_single_query_hits.tsv"):
        latest.add((r["species"],r["gene_id"]))
    old={(r["species"],r["gene_id"]) for r in tsv(PRIOR/"comparison/changed_loci.tsv")}
    require(len(latest)==206 and len(old)==17,"复核范围与检查点不符")
    catalog_rows={(r["species_id"],r["gene_id"]):r for r in tsv(PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv")}
    require(latest|old <= catalog_rows.keys(),"复核座不在原有名录")
    return {key:dict(species=key[0],gene_id=key[1],stable_locus_key=catalog_rows[key]["stable_locus_key"],
                     new_query_hit=key in latest,historical_03b21_change=key in old) for key in sorted(latest|old)}


def read_positive_context(sid, baseline_record, paired):
    with gzip.open(ROOT/baseline_record["file"],"rt",encoding="utf-8",newline="") as handle:
        common=list(csv.DictReader(handle,delimiter="\t"))
    return common,grouping(({k:r[k] for k in FIELDS} for r in paired),"query_id")


def order_hits(hits, query_ids):
    order={q:i for i,q in enumerate(query_ids)}
    require(all(r["query_id"] in order for r in hits),"命中存在未授权的查询")
    return sorted(hits,key=lambda r:order[r["query_id"]])


def panel_inputs(common, extra, panel_ids, targets, sid):
    """保留共享命中及单参考证据，排除大麦同序列自匹配的判定用途。"""
    combined=[r for r in common if r["protein_id"] in targets]
    for query in (MAIN,CONTROL):
        if query in panel_ids:
            combined.extend(r for r in extra[query] if r["protein_id"] in targets and
                            not (sid=="Hv" and query==MAIN and r["protein_id"]==EXACT_HV))
    return order_hits(combined,panel_ids)


def background_tree(sid, selected, historical_iso, original_hits, cache, statistics, root, project, scope, members,
                    sequences, blast, references, ref_sequences, rules):
    """用固定的归档背景占用原树预算，只为范围内蛋白计算局部树。"""
    background = {r["protein_id"]:dict(r, improved_combined=yes(r["improved_combined"])) for r in historical_iso
                  if r["protein_id"] not in selected and yes(r["direct_candidate"])}
    # 背景长度参与原有 120–900 aa 门槛。背景序列本身不会进入树评估。
    lengths={p: "X"*int(r["protein_length"]) for p,r in background.items()}
    old_pos=grouping(original_hits,"protein_id")
    reserved=[]
    gated=[]
    cache_hits=0
    reserve_count=0
    standardized={p.replace(":","_") for p in selected}

    def assess(root,directory,sequence,refs,labels,replicates=40):
        nonlocal cache_hits,reserve_count
        if directory.name not in standardized:
            reserved.append(directory.name)
            reserve_count+=1
            # 只占用既有全物种预算，范围外的状态不进入输出或生物学判定。
            return "NA",0.0,0
        key=(sequence,tuple(refs.items()),tuple(labels.items()),replicates)
        if key in cache:
            cache_hits+=1
        else:
            cache[key]=phylogeny_assess(root,directory,sequence,refs,labels,replicates)
        gated.append(directory.name)
        return cache[key]

    phylogeny_assess=phylogeny.tree_assessment
    with patch.object(phylogeny,"tree_assessment",assess):
        steps=phylogeny.apply_phylogeny(root,project,scope,background|members,lengths|sequences,
                                       dict(old_pos)|blast,references,ref_sequences,rules)
    statistics.update(species=sid, reserved_background_slots=reserve_count, scoped_tree_assessments=len(gated),
                      scoped_tree_reused=cache_hits, reserved_proteins=joined(reserved), scored_proteins=joined(gated))
    filtered=[step for step in steps if step["protein_id"] in selected]
    emit(project/"scoped_tree_assessments.tsv",filtered,
         ["scope","protein_id","anchors","aligned_sites","families","candidate_family","support","supported","membership_changed"])
    return filtered


def run_classifier(sid, mode, panel_ids, positive, negative, supplemental, proteins, relations, coords, tree):
    project=WORK/mode/sid
    project.mkdir(parents=True,exist_ok=True)
    archived=src_dir(sid)
    run=project/"runs" if sid=="Ta" else project/"runs"/sid
    run.mkdir(parents=True,exist_ok=True)
    for name in HMM_NAMES:
        source=archived/f"{name}.tsv"
        with source.open(encoding="utf-8-sig") as handle:
            fields=handle.readline().rstrip().split("\t")
        emit(run/f"{name}.tsv",(r for r in tsv(source) if r["protein_id"] in proteins),fields)
    emit(run/"expanded_blast/blast.tsv" if sid=="Ta" else run/"expanded_positive/blast.tsv",positive,FIELDS)
    emit(run/"negative_blast/blast.tsv" if sid=="Ta" else run/"v03_negative/blast.tsv",negative,FIELDS)
    if sid=="Ta":
        shutil.copyfile(A/"Ta_SDR_model_policy.tsv",project/"Ta_SDR_model_policy.tsv")
        def reuse_negative(root, actual_targets, queries, destination, rules):
            require(root==ROOT and rules==RULES and actual_targets.keys()<=proteins.keys(),"旧 Ta 分类提取范围改变")
            data=[r for r in load_blast(TA_SHORT_SCOPE) if r["protein_id"] in actual_targets]
            require(all(r["query_id"] in queries for r in data),"负向参考不是原面板")
            return data,[["archived_full_stat_negative_reuse",relative(TA_SHORT_SCOPE),sha256(TA_SHORT_SCOPE)]]
        paths=wheat.paths()
        with patch.multiple(wheat,OUT=project,RUN=run,paths=lambda:paths,
                            proteome=lambda _:(proteins,relations),gff_positions=lambda _:coords,
                            run_blast=reuse_negative,apply_phylogeny=tree):
            wheat.evidence()
        return project/"Ta_SDR_final_classification.tsv",project/"Ta_SDR_member_evidence.tsv"
    emit(run/"supplemental_negative/blast.tsv",supplemental,FIELDS)
    config=project/"config"
    config.mkdir(exist_ok=True)
    for name in ("v03_execution_snapshot.yaml","hmm_model_policy.tsv","v03_negative.fasta"):
        shutil.copyfile(PREVIOUS/"config"/name,config/name)
    shutil.copyfile(PANELS/f"{MODES[mode]}.fasta",config/"expanded_positive.fasta")
    metadata=indexed(tsv(PREVIOUS/"config/query_reference_metadata.tsv"),"reference_id")
    if MAIN in panel_ids:
        source=next(r for r in tsv(PROJECT_META) if r["reference_id"]==MAIN)
        metadata[MAIN]=source
    emit(config/"query_reference_metadata.tsv", (r for k,r in metadata.items()
                                                if k in panel_ids or r["label"] in {"negative","hard_negative"}))
    panel=project.parent/"phase02c/benchmark/hard_negative_panel.tsv"
    panel.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(HARD,panel)
    dump(run/"search_status.json",dict(status="complete",snapshot_sha256=sha256(config/"v03_execution_snapshot.yaml"),
         source_scope="existing_targeted_locus_evidence_only",target_proteins=len(proteins)))
    with patch.multiple(grass,OUT=project,RUN=project/"runs",read_species=lambda _:(proteins,relations,{"targeted_proteins":len(proteins)}),
                        coord_audit=lambda *_:coords,apply_phylogeny=tree):
        grass.classify_species(sid)
    results=project/"results"/sid
    return results/"final_classification.tsv",results/"isoform_evidence.tsv"


def summarize_panel(sid, gepath, isopath, positive, negative, supplemental, relations, panel_meta, source_annot, source_scope):
    loci=indexed(tsv(gepath),"gene_id")
    isoforms=indexed(tsv(isopath),"protein_id")
    domains=grouping((r for name in ("multi","pfam_sensitivity_ga","far") for r in old_rows(src_dir(sid)/f"{name}.tsv")
                    if r["protein_id"] in relations),"protein_id")
    def hits(rows):
        # 复用归档的数值类型，与原有规则接口一致。
        numeric=("pident","bitscore","evalue","query_coverage","target_coverage")
        coords=("length","sstart","send")
        return grouping((r|{k:float(r[k]) for k in numeric}|{k:int(r[k]) for k in coords} for r in rows),"protein_id")
    pos,neg,supp=map(hits,(positive,negative,supplemental))
    iso_by_gene=defaultdict(list)
    for pid,r in relations.items():
        g=r["gene_id"]
        raw=isoforms.get(pid,{})
        # 若全座失去候选入口，仍比较每条原始异构体。
        family=raw.get("family_call","NA")
        identity=raw.get("identity_status","not_candidate")
        best=grass.top_fields(pos[pid],"best_positive",source_annot)
        best_negative=grass.top_fields(supp[pid],"best_supplemental",panel_meta)
        audit={}
        level="not_admitted"
        if raw:
            audit=negative_isoform(raw,pos[pid],neg[pid],supp[pid],domains[pid],panel_meta)
            level,_,_=named_family(raw,sid,source_annot,pos[pid])
        iso_by_gene[g].append(dict(species=sid,gene_id=g,protein_id=pid,transcript_id=r["transcript_id"],
             gff_transcript_id=r["gff_transcript_id"],identity_status=identity,family_call=family,family_level=level,
             direct_candidate=yes(raw.get("direct_candidate")),best_positive=best["best_positive_query_id"],
             best_positive_bits=best["best_positive_bitscore"],best_positive_evalue=best["best_positive_evalue"],
             best_supplemental=best_negative["best_supplemental_query_id"],
             best_supplemental_bits=best_negative["best_supplemental_bitscore"],
             best_supplemental_evalue=best_negative["best_supplemental_evalue"],
             qualified_positive=raw.get("positive_query","NA"),core_pfam=raw.get("core_pfam","NA"),
             broad_pfam=raw.get("broad_pfam","NA"),far_pair=raw.get("far_architecture","NA"),
             family_hmm=raw.get("accepted_family_hmms","NA"),phylogeny_status=raw.get("phylogeny_status","NA"),
             phylogeny_family=raw.get("phylogeny_family","NA"),phylogeny_support=raw.get("phylogeny_support","NA"),
             supplemental_dominant=audit.get("supplemental_dominant",False),
             concordant_competing_pfam=audit.get("concordant_competing_pfam","NA"),
             concordant_non_sdr=audit.get("concordant_non_sdr",False),
             negative_audit_evidence=audit, support_record=raw))
    results=[]
    all_iso=[]
    for gid in sorted(source_scope):
        locus=loci.get(gid,{})
        entries=iso_by_gene[gid]
        raw_status=locus.get("identity_status","not_candidate")
        updated, audit_reason=negative_verdict(raw_status,[r["negative_audit_evidence"] for r in entries if r["negative_audit_evidence"]])
        families=admitted_families([r for r in entries])
        conflict=len(families)>1
        family_competing=conflict or any(r["identity_status"] in ADMITTED and r["family_level"]=="competing_family_evidence" for r in entries)
        raw_family=locus.get("family_call","NA")
        formal=raw_family if FORMAL.fullmatch(raw_family) and not family_competing and updated in ADMITTED else "NA"
        family_status=("not_candidate" if raw_status=="not_candidate" else "unresolved_identity" if updated=="ambiguous" else
                       "not_admitted" if updated=="rejected" else "competing_family_evidence" if family_competing else
                       "formal_supported" if present(formal) and any(r["family_call"]==formal and r["family_level"]=="formal_supported"
                       for r in entries if r["identity_status"] in ADMITTED) else "formal_provisional" if present(formal) else
                       "historical_reference_group" if present(raw_family) and not FORMAL.fullmatch(raw_family) else "unassigned")
        focal=locus.get("representative_protein","NA")
        best_data=next((r for r in entries if r["protein_id"]==focal),{})
        results.append(source_scope[gid] | dict(candidate=bool(locus),raw_identity=raw_status,audited_identity=updated,
            raw_family=raw_family,formal_family=formal,family_confidence=family_status,isoform_family_conflict=conflict,
            competing_family_evidence=family_competing,admitted_isoform_families=joined(families),evidence_protein=focal,
            best_positive=best_data.get("best_positive","NA"),best_supplemental=best_data.get("best_supplemental","NA"),
            raw_hard_negative_support_proteins=joined(r["protein_id"] for r in entries if present(r["best_supplemental"])),
            dominant_hard_negative_proteins=joined(r["protein_id"] for r in entries if r["supplemental_dominant"]),
            concordant_non_sdr_proteins=joined(r["protein_id"] for r in entries if r["concordant_non_sdr"]),
            audit_reason=audit_reason,isoforms=len(entries),raw_gene_file=relative(gepath),raw_isoform_file=relative(isopath)))
        for r in entries:
            all_iso.append({k:v for k,v in r.items() if k not in {"negative_audit_evidence","support_record"}})
    return results,all_iso


def run():
    WORK.mkdir(parents=True,exist_ok=True)
    scope=scope_rows()
    inputs=hold_provenance()
    catalog_rows=catalog()
    scan_by_species=grouping(scope.values(),"species")
    base_meta=indexed(tsv(OUT/"baseline_291_receipts.tsv"),"species")
    panel_ids={k:{h[0]:s for h,s in fasta_records(PANELS/f"{v}.fasta")} for k,v in MODES.items()}
    paired=grouping(tsv(OUT/"paired_reference_hits.tsv"),"species")
    source_annot=indexed(tsv(PROJECT_META),"reference_id")
    hard_meta=indexed(tsv(HARD),"panel_id")
    results=[]; isoforms=[]; reservations=[]; controls=[]
    from search_missing import version
    prior=read_json(PRIOR/"execution_snapshot.json")
    require(prior["versions"]["mafft"]==version("mafft","--version","v") and prior["rules"]==RULES,
            "局部树工具或原判定参数有变化")
    for sid in SPECIES:
        genes=indexed(scan_by_species[sid],"gene_id")
        phase, old_gene_path, old_iso_path, old_genes, old_isos=original(sid)
        historical_iso=[r for group in old_isos.values() for r in group]
        selected={r["protein_id"] for gid in genes for r in old_isos[gid]}
        official={h[0]:s.decode("ascii") for h,s in fasta_records(ROOT/catalog_rows[sid]["files"]["protein"]) if h[0] in selected}
        relations=indexed((r for r in tsv(ROOT/f"database/genomes/{sid}/processed/gene_transcript_protein.tsv")
                          if r["protein_fasta_id"] in selected),"protein_fasta_id")
        require(official.keys()==relations.keys()==selected,f"{sid} 参与复核的异构体回查不完整")
        require(all(relations[r["protein_id"]]["gene_id"]==g and
                    relations[r["protein_id"]]["transcript_id"]==r["transcript_id"] for g in genes for r in old_isos[g]),
                f"{sid} 参与复核的基因／转录本映射改变")
        coords = wheat.gff_positions(ROOT/catalog_rows[sid]["files"]["gff3"]) if sid=="Ta" else grass.coord_audit(sid,relations)
        common,extra=read_positive_context(sid,base_meta[sid],paired[sid])
        archival_common=[r for r in load_blast(ROOT/base_meta[sid]["archived_source"])
                         if r["query_id"] in panel_ids["baseline"]]
        directory=src_dir(sid)
        neg=[r for r in tsv(directory/("negative_blast" if sid=="Ta" else "v03_negative")/"blast.tsv") if r["protein_id"] in selected]
        supp=[r for r in tsv(TA_SHORT_SCOPE if sid=="Ta" else directory/"supplemental_negative/blast.tsv")
              if r["protein_id"] in selected]
        cache={}
        for mode in MODES:
            positive=panel_inputs(common,extra,panel_ids[mode],selected,sid)
            statistic=dict(panel=mode)
            tree=partial(background_tree,sid,selected,historical_iso,archival_common,cache,statistic)
            gene_path,iso_path=run_classifier(sid,mode,panel_ids[mode],positive,neg,supp,official,relations,coords,tree)
            s,t=summarize_panel(sid,gene_path,iso_path,positive,neg,supp,relations,hard_meta,source_annot,genes)
            if mode==("primary" if sid=="Ta" else "control"):
                old_proteins={r["protein_id"]:r for gid in genes for r in old_isos[gid]}
                for r in s:
                    prev=old_genes[r["gene_id"]]
                    for k,k0 in (("raw_identity","identity_status"),("raw_family","family_call")):
                        if r[k]!=prev[k0]:
                            controls.append(dict(species=sid,record_type="gene",record_id=r["gene_id"],field=k,
                                                 archived=prev[k0],replayed=r[k],panel=mode))
                for r in t:
                    prev=old_proteins[r["protein_id"]]
                    for k in ("identity_status","family_call"):
                        if r[k]!=prev[k]:
                            controls.append(dict(species=sid,record_type="isoform",record_id=r["protein_id"],field=k,
                                                 archived=prev[k],replayed=r[k],panel=mode))
            results.extend(dict(panel=mode,**r) for r in s)
            isoforms.extend(dict(panel=mode,**r) for r in t)
            reservations.append(statistic)
            print(f"{sid} {mode} 复核 {len(s)} 座、{len(t)} 条异构体；定向局部树 {statistic['scoped_tree_assessments']}",flush=True)
    emit(REPLAY/"locus_panel_evidence.tsv",results)
    emit(REPLAY/"isoform_panel_evidence.tsv",isoforms)
    emit(REPLAY/"tree_scope_receipt.tsv",reservations)
    emit(REPLAY/"historical_native_control_discrepancies.tsv",controls,
         ["species","record_type","record_id","field","archived","replayed","panel"])
    emit(REPLAY/"review_scope.tsv",scope.values())
    for r in inputs.values():
        require(sha256(ROOT/r["path"])==r["sha256"],f"原输入发生变化：{r['path']}")
    dump(REPLAY/"replay_receipt.json",dict(status="complete",species=list(SPECIES),scope_loci=len(scope),
         cases=len(results),isoform_cases=len(isoforms),previous_input_count=len(inputs),native_control_differences=len(controls),
         background_policy="archived_species_wide_priority_context_with_shared291_hits_and_no_off_scope_tree_inference",
         audited_supplemental_policy="Ta_phase03b21_full_stat_and_six_proteome_archives",hv_self_exact_used_for_identity=False,
         rules=RULES,next_action="awaiting_user_review"))


if __name__=="__main__":
    run()
