"""重放普通小麦历史 v0.3 与统一参考证据，附加七物种只读比较。"""
from collections import Counter, defaultdict
from pathlib import Path
import shutil
from unittest.mock import patch

from audit_inputs import A, OUT, PREVIOUS, ROOT, RULES, SPECIES, HARD, EXPANDED, dump, emit, indexed, read_json, relative, require, sha256, tsv
from targeted_blast import RUN
import classify as wheat
from classify import load_blast
from audit_members import negative_isoform, negative_verdict
from integrate import named_family
from evidence import ADMITTED, FORMAL, admitted_families, grouping, joined, present, yes
from phase02b_benchmark import old_rows


OUTPUT=OUT/"reassessment"
COMPARISON=OUT/"comparison"


def replay(name, positive, supplemental, targets, inputs, relations, gff):
    folder=OUT/"runs/replay"/name
    search=folder/"runs"
    search.mkdir(parents=True,exist_ok=True)
    for origin,destination in ((positive,"expanded_blast/blast.tsv"),
                               ("archived_v03_negative","negative_blast/blast.tsv")):
        dst=search/destination
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(RUN/"replay_inputs"/f"{origin}.tsv",dst)
    for name in ("multi","pfam_sensitivity_ga","family","old_hmm","far"):
        original=A/"runs"/f"{name}.tsv"
        rows=[r for r in tsv(original) if r["protein_id"] in targets]
        fields=original.read_text(encoding="utf-8").split("\n",1)[0].strip().split("\t")
        emit(search/f"{name}.tsv",rows,fields)
    shutil.copyfile(A/"Ta_SDR_model_policy.tsv",folder/"Ta_SDR_model_policy.tsv")
    supplemental_path=RUN/"replay_inputs"/f"{supplemental}.tsv"
    # 历史 classify.evidence() 只在此处发起困难阴性 BLAST。交回已验证命中，
    # 当前阶段从而不在其内部再次调用搜索。
    def replay_supplemental(root, actual_targets, queries, path, rules):
        require(root==ROOT and rules==RULES and set(actual_targets)<=targets.keys(),"重放补充阴性的范围或规则改变")
        rows=[r for r in load_blast(supplemental_path) if r["protein_id"] in actual_targets]
        require(all(r["query_id"] in queries for r in rows),"补充阴性存在未知查询")
        command=[["archive_replay",relative(supplemental_path),sha256(supplemental_path)]]
        return rows,command
    require(Path(wheat.__file__).resolve()==A/"classify.py","普通小麦分类入口不是归档版本")
    with patch.multiple(wheat,OUT=folder,RUN=search,paths=lambda:inputs,
                        proteome=lambda _: (targets,relations),gff_positions=lambda _:gff,
                        run_blast=replay_supplemental):
        wheat.evidence()
    return folder


def snapshots(folder, positive, supplemental, metadata):
    gene_path=folder/"Ta_SDR_final_classification.tsv"
    iso_path=folder/"Ta_SDR_member_evidence.tsv"
    genes=indexed(tsv(gene_path),"gene_id")
    iso=grouping(tsv(iso_path),"gene_id")
    positives=grouping(load_blast(RUN/"replay_inputs"/f"{positive}.tsv"),"protein_id")
    negatives=grouping(load_blast(RUN/"replay_inputs/archived_v03_negative.tsv"),"protein_id")
    supplements=grouping(load_blast(RUN/"replay_inputs"/f"{supplemental}.tsv"),"protein_id")
    domains=grouping(old_rows(folder/"runs/multi.tsv")+old_rows(folder/"runs/pfam_sensitivity_ga.tsv")+
                     old_rows(folder/"runs/far.tsv"),"protein_id")
    panel=indexed(tsv(HARD),"panel_id")
    review_rows=[]
    result={}
    for gid,gene in genes.items():
        isoforms=iso[gid]
        levels={}
        decisions=[]
        for r in isoforms:
            pid=r["protein_id"]
            level,hypotheses,peaks=named_family(r,"Ta",metadata,positives[pid])
            levels[pid]=level
            decisions.append(dict(species="Ta",gene_id=gid,**negative_isoform(
                r,positives[pid],negatives[pid],supplements[pid],domains[pid],panel)))
        families=admitted_families(isoforms)
        competing=len(families)>1 or any(levels[r["protein_id"]]=="competing_family_evidence"
                                        for r in isoforms if r["identity_status"] in ADMITTED)
        status=gene["identity_status"]
        audited, reason=negative_verdict(status,decisions)
        proposed=gene["family_call"]
        formal=proposed if FORMAL.fullmatch(proposed) and not competing and audited in ADMITTED else "NA"
        strong=any(r["family_call"]==formal and levels[r["protein_id"]]=="formal_supported" for r in isoforms
                   if r["identity_status"] in ADMITTED and present(formal))
        family_level=("unresolved_identity" if audited=="ambiguous" else "not_admitted" if audited=="rejected" else
                      "competing_family_evidence" if competing else "formal_supported" if strong else
                      "formal_provisional" if present(formal) else
                      "historical_reference_group" if present(proposed) and not FORMAL.fullmatch(proposed) else "unassigned")
        result[gid]=dict(species="Ta",gene_id=gid,raw_identity_status=status,audited_identity_status=audited,
                         raw_family=proposed,formal_family=formal,family_confidence=family_level,
                         competing_families=competing,admitted_isoform_families=joined(families),
                         raw_evidence_protein=gene["representative_protein"],audit_reason=reason,
                         original_direct_isoforms=gene["hit_isoforms"],original_admitted_isoforms=gene["admitted_isoforms"],
                         source_gene_replay=relative(gene_path),source_isoform_replay=relative(iso_path))
        for row in decisions:
            row.update(locus_audited_identity=audited,locus_audit_reason=reason)
        review_rows.extend(decisions)
    return result, {r["protein_id"]:r for group in iso.values() for r in group}, review_rows


def base_check(reference, archive, fields):
    """列出可复现性差异，不用补跑结果静默替换历史分类。"""
    rows=[]
    for key in sorted(reference.keys()|archive.keys()):
        x,y=reference.get(key,{}),archive.get(key,{})
        for confirmed,old in fields:
            a,b=x.get(confirmed,"NA"),y.get(old,"NA")
            if a!=b:
                rows.append(dict(record_id=key,field=confirmed,baseline=b,replayed=a))
    return rows


def compare_isoforms(old,new,relations):
    keys=("identity_status","family_call","family_confidence","direct_candidate","best_positive_query_id",
          "positive_query","best_negative_query_id","best_hard_negative_query_id","phylogeny_status",
          "phylogeny_family","phylogeny_support")
    rows=[]
    for p in sorted(relations):
        a,b=old.get(p,{}),new.get(p,{})
        changed=[k for k in keys if a.get(k,"NA")!=b.get(k,"NA")]
        rows.append(dict(species="Ta",gene_id=relations[p]["gene_id"],protein_id=p,transcript_id=relations[p]["transcript_id"],
                         changed_fields=joined(changed),any_changed=bool(changed),
                         **{f"{prefix}_{k}":r.get(k,"NA") for prefix,r in (("before",a),("after",b)) for k in keys}))
    return rows


def combine_loci(catalog,transitions,current,isoform_rows):
    iso=grouping(isoform_rows,"gene_id")
    result=[]
    for original in catalog:
        sid,gid=original["species_id"],original["gene_id"]
        reread=sid=="Ta"
        candidate=current.get(gid,{}) if reread else {}
        before_hist=original["original_identity_status"]
        before=original["audited_identity_status"]
        after=candidate.get("audited_identity_status","not_candidate") if reread else before
        after_raw=candidate.get("raw_identity_status","not_candidate") if reread else before_hist
        family_before=original["SDR_family"]
        family_after=candidate.get("formal_family","NA") if reread else family_before
        group=iso[gid] if reread else []
        changed=lambda key: any(r[f"before_{key}"]!=r[f"after_{key}"] for r in group)
        base_raw=original["original_family"]
        after_raw_family=candidate.get("raw_family","NA") if reread else base_raw
        ref_change=changed("best_positive_query_id")
        hard_change=changed("best_hard_negative_query_id")
        tracked=transitions.get(gid,{})
        result.append(dict(species=sid,gene_id=gid,stable_locus_key=original["stable_locus_key"],
            review_scope="targeted_existing_candidate_locus" if reread else "carried_forward_identical_panel_and_scope",
            original_screen_status=before_hist,unified_screen_status=after_raw,original_audited_status=before,unified_audited_status=after,
            original_raw_family=base_raw,unified_raw_family=after_raw_family,original_formal_family=family_before,
            unified_formal_family=family_after,original_family_confidence=original["family_confidence"],
            unified_family_confidence=candidate.get("family_confidence","NA") if reread else original["family_confidence"],
            original_focal_protein=original["original_evidence_protein"],
            unified_focal_protein=candidate.get("raw_evidence_protein","NA") if reread else original["original_evidence_protein"],
            screen_status_changed=before_hist!=after_raw,audited_status_changed=before!=after,
            candidate_membership_changed=after=="not_candidate",
            member_admission_changed=(before in ADMITTED)!=(after in ADMITTED),
            raw_family_changed=base_raw!=after_raw_family,formal_family_changed=family_before!=family_after,
            any_isoform_best_positive_changed=ref_change,any_isoform_best_hard_negative_changed=hard_change,
            any_isoform_v03_negative_changed=changed("best_negative_query_id"),
            any_isoform_qualified_positive_changed=changed("positive_query"),
            any_isoform_tree_evidence_changed=changed("phylogeny_status") or changed("phylogeny_family") or changed("phylogeny_support"),
            any_isoform_identity_changed=changed("identity_status"),
            affected_proteins=joined(r["protein_id"] for r in group if r["any_changed"]),
            baseline_replay_discrepancy=tracked.get("changes","NA"),
            original_source_file=original["source_file"],unified_source_file=candidate.get("source_gene_replay","NA") if reread else original["source_file"]))
    return result


def run():
    receipt=read_json(OUT/"targeted_blast_receipt.json")
    for name,digest in receipt["replay_input_sha256"].items():
        require(sha256(RUN/"replay_inputs"/name)==digest,f"补跑结果改变 {name}")
    scope=indexed(tsv(OUT/"targeted_candidate_scope.tsv"),"protein_id")
    historical_inputs=wheat.paths()
    officially_mapped,associated=wheat.proteome(historical_inputs)
    targets={p:s for p,s in officially_mapped.items() if p in scope}
    require(targets.keys()==scope.keys(),"候选范围未被官方 FASTA 覆盖")
    relations={p:associated[p] for p in targets}
    gff=wheat.gff_positions(historical_inputs["gff3"])
    for p,r in relations.items():
        require(r["gene_id"]==scope[p]["gene_id"] and r["transcript_id"]==scope[p]["transcript_id"],"原始关联不符")
    archive=list(tsv(PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv"))
    old_catalog={r["gene_id"]:r for r in archive if r["species_id"]=="Ta"}
    history=indexed(tsv(A/"Ta_SDR_member_evidence.tsv"),"protein_id")
    metadata=indexed(tsv(EXPANDED),"reference_id")
    outputs={}
    folders={}
    for label,p,s in (("historical","historical_positive","historical_supplemental"),
                      ("unified","unified_positive","unified_supplemental")):
        output=replay(label,p,s,targets,historical_inputs,relations,gff)
        folders[label]=output
        outputs[label]=snapshots(output,p,s,metadata)
    baseline,base_iso,base_review=outputs["historical"]
    revised,rev_iso,rev_review=outputs["unified"]
    positive_only,_,_=snapshots(folders["unified"],"unified_positive","historical_supplemental",metadata)
    negative_only,_,_=snapshots(folders["historical"],"historical_positive","unified_supplemental",metadata)
    effects=[]
    for gid in sorted(old_catalog):
        stages={"before":baseline.get(gid,{}),"positive_only":positive_only.get(gid,{}),
                "negative_scope_only":negative_only.get(gid,{}),"unified":revised.get(gid,{})}
        effects.append(dict(gene_id=gid,**{f"{name}_{k}":r.get(k,"NA") for name,r in stages.items() for k in
                            ("raw_identity_status","audited_identity_status","raw_family","formal_family","audit_reason")}))
    emit(COMPARISON/"ta_factorial_classification.tsv",effects)
    require(revised.keys()<=old_catalog.keys(),"候选集外座进入重放结果")
    base_diffs=base_check(baseline,old_catalog,[
        ("raw_identity_status","original_identity_status"),("audited_identity_status","audited_identity_status"),
        ("raw_family","original_family"),("formal_family","SDR_family"),("family_confidence","family_confidence"),
        ("raw_evidence_protein","original_evidence_protein")])
    base_iso_diffs=base_check(base_iso,history,[(k,k) for k in ("identity_status","family_call","family_confidence",
                   "best_positive_query_id","best_negative_query_id","best_hard_negative_query_id","direct_candidate",
                   "phylogeny_status","phylogeny_family","phylogeny_support")])
    by_gene=defaultdict(list)
    for r in base_diffs:
        by_gene[r["record_id"]].append(r["field"])
    for r in base_iso_diffs:
        by_gene[relations[r["record_id"]]["gene_id"]].append(r["field"])
    transitions={g:{"changes":joined(fields)} for g,fields in by_gene.items()}
    iso_rows=compare_isoforms(history,rev_iso,relations)
    comp=combine_loci(archive,transitions,revised,iso_rows)
    emit(OUTPUT/"ta_unified_gene_assessments.tsv",revised.values())
    emit(OUTPUT/"ta_unified_isoform_comparison.tsv",iso_rows)
    emit(OUTPUT/"ta_negative_evidence_before_after.tsv",
         [dict(panel="historical",**r) for r in base_review]+[dict(panel="unified",**r) for r in rev_review])
    emit(OUTPUT/"ta_unified_protein_evidence.tsv",rev_iso.values())
    keys=["record_id","field","baseline","replayed"]
    emit(OUTPUT/"baseline_gene_replay_discrepancies.tsv",base_diffs,keys)
    emit(OUTPUT/"baseline_isoform_replay_discrepancies.tsv",base_iso_diffs,keys)
    emit(COMPARISON/"seven_species_before_after.tsv",comp)
    fields=["screen_status_changed","audited_status_changed","candidate_membership_changed","member_admission_changed",
            "raw_family_changed","formal_family_changed","any_isoform_best_positive_changed","any_isoform_best_hard_negative_changed",
            "any_isoform_v03_negative_changed","any_isoform_qualified_positive_changed","any_isoform_tree_evidence_changed","any_isoform_identity_changed"]
    emit(COMPARISON/"changed_loci.tsv",(r for r in comp if any(r[k] for k in fields)),list(comp[0]))
    summary=[]
    for sid in SPECIES:
        rows=[r for r in comp if r["species"]==sid]
        old=Counter(r["original_audited_status"] for r in rows)
        new=Counter(r["unified_audited_status"] for r in rows)
        summary.append(dict(species=sid,catalog_loci=len(rows),reassessed_loci=len(rows) if sid=="Ta" else 0,
                            **{k:sum(r[k] for r in rows) for k in fields},
                            **{f"{prefix}_{k}":t[k] for prefix,t in (("before",old),("after",new)) for k in
                               ("high_confidence","probable","ambiguous","rejected","not_candidate")}))
    emit(COMPARISON/"species_change_summary.tsv",summary)
    dump(OUT/"reassessment_receipt.json",dict(selected_loci=len(old_catalog),selected_isoforms=len(scope),
         historical_gene_replay_discrepancies=len(base_diffs),historical_isoform_replay_discrepancies=len(base_iso_diffs),
         historical_replay_exact=not (base_diffs or base_iso_diffs),search_controls_exact=receipt["controls_all_exact"],
         original_reference_candidate_discovery_preserved_outside_targets="not_tested",
         no_new_targets_beyond_existing_candidates=True,species_summary=summary))
    print(f"重放 {len(old_catalog):,} 座，历史基因座／异构体判定差异 {len(base_diffs)}／{len(base_iso_diffs)}",flush=True)


if __name__=="__main__":
    run()
