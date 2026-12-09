"""依据冻结 v0.3 输出生成独立成员裁决叠加层。"""
from collections import Counter

from phase23_shared import (AUDIT, MANUAL, MODES, ROOT, TARGETS, artifact_manifest, checked, dump, emit,
                             grouped, read_json, relative, require, table, tsv, write, yes)

ADMITTED = {"probable", "high_confidence"}
RANK = {"not_candidate": 0, "rejected": 1, "ambiguous": 2, "probable": 3, "high_confidence": 4}


def evidence_run():
    receipt = read_json(MANUAL / "run_manifest.json")
    for path, entry in receipt["artifacts"].items():
        checked(ROOT / path, entry)
    raw = list(tsv(MANUAL / "input_manifest.tsv"))
    for entry in raw:
        checked(ROOT / entry["path"], entry)
    for entry in tsv(AUDIT / "splice/input_manifest.tsv"):
        checked(ROOT / entry["path"], entry)
    return len(receipt["artifacts"]), len(raw)


def adjudicate():
    artifacts, inputs = evidence_run()
    inventory = list(tsv(MANUAL / "isoform_inventory.tsv"))
    panels = grouped(tsv(MANUAL / "isoform_three_panel_results.tsv"), "species", "protein_id")
    locus_panels = grouped(tsv(MANUAL / "locus_three_panel_results.tsv"), "stable_locus_key")
    motifs = grouped(tsv(MANUAL / "motif_observations.tsv"), "species", "protein_or_reference")
    domains = grouped(tsv(MANUAL / "pfam_far_domain_hits.tsv"), "species", "protein_id")
    hmms = grouped(tsv(MANUAL / "family_hmm_hits.tsv"), "species", "protein_id")
    trees = grouped(tsv(MANUAL / "archived_local_tree_evidence.tsv"), "species", "protein_id")
    positive = grouped(tsv(MANUAL / "positive_blast_hsps.tsv"), "species", "protein_id")
    negatives = grouped(tsv(MANUAL / "competing_blast_hsps.tsv"), "species", "protein_id")
    projections = grouped(tsv(MANUAL / "candidate_conserved_site_projection.tsv"), "species", "protein_id")
    structures = {r["protein_id"]:r for r in tsv(AUDIT / "splice/transcript_reconstruction.tsv")}
    junctions = grouped(tsv(AUDIT / "splice/junctions.tsv"), "protein_id")
    weak = {r["protein_id"] for r in tsv(MANUAL / "three_unqualified_hits_review.tsv")}
    exact = list(tsv(MANUAL / "hv_exact_match_replay_check.tsv"))
    require(len(exact)==1 and not any(yes(exact[0][key]) for key in
        ("included_in_identity_features","counted_as_novel_discovery","counted_as_independent_validation")),
        "大麦自匹配排除回执不一致")
    iso_overlay = []
    for row in inventory:
        gene, protein, sid = (row[key] for key in ("gene_id","protein_id","species"))
        sp = sid, protein
        records = {r["panel"]:r for r in panels[sp]}
        b,p,c = (records[k] for k in MODES)
        selected = b if gene == TARGETS[2] else min((p,c), key=lambda r:RANK[r["identity_status"]])
        state = selected["identity_status"]
        if protein in weak:
            state = "ambiguous"
        support_hits = [r for r in positive[sp] if yes(r["v03_homology_gate_passed"]) and r["reference_family"]=="SDR73C"
                        and not (gene==TARGETS[2] and r["query_id"]=="Q42850")]
        clusters = sorted({r["reference_cluster"] for r in support_hits if r["reference_cluster"]!="NA"})
        core = sorted({r["model"] for r in domains[sp] if yes(r["passes_core_coverage"])})
        tree7 = any(r["candidate_family"]=="SDR7C" and yes(r["supported"]) for r in trees[sp])
        tree73 = any(r["candidate_family"]=="SDR73C" and yes(r["supported"]) for r in trees[sp])
        family, confidence = "NA", "unassigned"
        hypothesis = "SDR73C" if state in ADMITTED and (support_hits or p["family_call"]=="SDR73C" or c["family_call"]=="SDR73C") else "NA"
        if tree7:
            hypothesis,confidence = "SDR7C|SDR73C","unresolved_boundary"
        elif gene == TARGETS[2]:
            confidence = "unresolved_same_cluster_nonself_support"
        elif state in ADMITTED and p["family_call"]==c["family_call"]=="SDR73C" and support_hits:
            family,confidence = "SDR73C","provisional_reference_dependent"
        model = structures.get(protein,{})
        noncanonical = sorted({x["splice_dinucleotides"] for x in junctions[(protein,)] if not yes(x["canonical"])})
        model_status = model.get("model_consistency","not_reconstructed_this_stage")
        if noncanonical:
            model_status = "noncanonical_junction_requires_transcript_evidence"
        retained = (state in ADMITTED and not yes(selected["concordant_non_sdr"]))
        best_hmm = {name:max((r for r in hmms[sp] if r["model"]==name),key=lambda r:float(r["domain_bits"]),default={})
                    for name in ("B41","B43")}
        motif_tags = [f'{r["pattern"]}:{r["substring"]}@{r["protein_from"]}-{r["protein_to"]}:{r["inside_ga_core_profiles"]}'
                      for r in motifs[sp]]
        site_counts = Counter(r["family"] for r in projections[sp] if yes(r["match"]))
        iso_overlay.append(row | dict(isoform_identity=state,isoform_family=family,isoform_family_hypothesis=hypothesis,
            isoform_family_confidence=confidence,admitted_in_overlay=retained,protein_model_review=model_status,
            noncanonical_splice="|".join(noncanonical) or "NA",qualifying_core="|".join(core) or "NA",
            qualified_SDR73C_clusters="|".join(clusters) or "NA",qualified_SDR73C_cluster_count=len(clusters),
            qualifying_SDR73C_reference_ids="|".join(sorted({r["query_id"] for r in support_hits})) or "NA",
            B41_domain_bits=best_hmm["B41"].get("domain_bits","NA"),B41_coverage=best_hmm["B41"].get("hmm_coverage","NA"),
            B43_domain_bits=best_hmm["B43"].get("domain_bits","NA"),B43_coverage=best_hmm["B43"].get("hmm_coverage","NA"),
            HMM_family_validation="auxiliary_only",motifs="|".join(motif_tags) or "NA",
            descriptive_SDR73C_site_matches=site_counts["SDR73C"],descriptive_SDR7C_site_matches=site_counts["SDR7C"],
            archived_tree_SDR7C=tree7,archived_tree_SDR73C=tree73,
            competing_HSP_count=len(negatives[sp]),Q42850_self_excluded=gene==TARGETS[2],weak_hit_excluded=protein in weak,
            **{f"{mode}_{field}":records[mode][field] for mode in MODES for field in
               ("identity_status","family_call","qualified_positive","best_positive","best_supplemental")}))
    emit(AUDIT / "isoform_adjudication_overlay.tsv",iso_overlay)
    locus_overlay = []
    for review in tsv(MANUAL / "locus_review_recommendations.tsv"):
        stable, gene = review["stable_locus_key"],review["gene_id"]
        members = [r for r in iso_overlay if r["stable_locus_key"]==stable]
        b,p,c = ({r["panel"]:r for r in locus_panels[(stable,)]}[mode] for mode in MODES)
        eligible = [r for r in members if r["admitted_in_overlay"]]
        focal = max(eligible,key=lambda r:(RANK[r["isoform_identity"]],r["isoform_family"]=="SDR73C",
                    r["cds_integrity"]=="complete",r["model_integrity"]=="apparently_intact",
                    r["protein_model_review"]!="noncanonical_junction_requires_transcript_evidence",
                    r["qualifying_core"]!="NA",r["rule_selected_representative"]=="True",r["protein_id"]))
        if gene in TARGETS[:2]:
            hypothesis, label, confidence, disposition = "SDR73C|SDR7C","NA","unresolved_boundary","boundary_review"
        elif gene == TARGETS[2]:
            hypothesis, label, confidence, disposition = "SDR73C","NA","unresolved_same_cluster_nonself_support","possible_member"
        else:
            hypothesis,label,confidence,disposition = "SDR73C","SDR73C","provisional_reference_dependent","provisional_accepted"
        locus_overlay.append(dict(species=review["species"],gene_id=gene,stable_locus_key=stable,
             assembly_version=review["assembly_version"],annotation_version=review["annotation_version"],
             locus_identity=b["audited_identity"] if gene==TARGETS[2] else min(p["audited_identity"],c["audited_identity"],key=RANK.get),
             locus_family=label,locus_family_confidence=confidence,locus_family_hypotheses=hypothesis,
             disposition=disposition,protein_model_integrity=focal["model_integrity"],
             evidence_protein=focal["protein_id"],isoform_count=len(members),admitted_isoforms=len(eligible),
             distinct_qualified_reference_clusters=len({cluster for r in members for cluster in
                r["qualified_SDR73C_clusters"].split("|") if cluster!="NA"}),
             direct_tree_SDR73C_proteins="|".join(r["protein_id"] for r in members if r["archived_tree_SDR73C"]) or "NA",
             uncertainty=review["uncertainty"],supporting_evidence=review["supporting_evidence"],opposing_evidence=review["opposing_evidence"],
             source_review_card=review["review_card"],assessment_authority="automated_evidence_adjudication",
             **{f"{r['panel']}_{field}":r[field] for r in (b,p,c) for field in
                ("audited_identity","formal_family","evidence_protein","best_positive","best_supplemental")}))
    emit(AUDIT / "locus_adjudication_overlay.tsv",locus_overlay)
    historical = []
    for row in tsv(MANUAL / "historical_17_locus_audit.tsv"):
        require(all(yes(v) for k,v in row.items() if k.startswith("control_reproduces_prior_")),"历史回放结果不一致")
        search_space = yes(row["prior_supplemental_negative_changed"])
        historical.append(row | dict(cause="statistical_search_space" if search_space else "correlated_reference_exchange",
                                     constitutes_new_biological_evidence=False,
                                     overlay_disposition="see_locus_overlay" if yes(row["in_queue"]) else "historical_only"))
    emit(AUDIT / "historical_17_adjudication.tsv",historical)
    require(len(locus_overlay)==22 and len(iso_overlay)==58 and len(historical)==17,"裁决范围与授权不符")
    summary=dict(queue_loci=len(locus_overlay),isoforms=len(iso_overlay),historical_loci=len(historical),
                 input_files_verified=inputs,manual_artifacts_verified=artifacts,
                 disposition=dict(Counter(r["disposition"] for r in locus_overlay)),
                 identity=dict(Counter(r["locus_identity"] for r in locus_overlay)),
                 archived_tree_SDR73C_loci=sum(r["direct_tree_SDR73C_proteins"]!="NA" for r in locus_overlay),
                 splice_models=len(structures),splice_models_with_noncanonical_junctions=sum(
                     r["noncanonical_splice"]!="NA" for r in iso_overlay),assessment_authority="automated")
    dump(AUDIT / "adjudication_summary.json",summary)
    rows=table(("物种","原始基因座","身份","家族","置信度","证据蛋白"),
        [(r["species"],r["gene_id"],r["locus_identity"],r["locus_family"],r["locus_family_confidence"],r["evidence_protein"])
         for r in locus_overlay])
    write(AUDIT / "Phase03B23_Report.md", f"""
# Phase 03B-2.3 成员证据裁决

自动化证据裁决覆盖 22 座、58 条异构体。21 座保留高置信 SDR 身份，1 座保留可能成员身份。19 座暂列 SDR73C，3 座保持家族未定。证据源于冻结 v0.3 和官方模型的逐段对账。

{rows}

## AET1Gv20441900 与 TuG1812G0100001929.01

对 11 条官方转录本逐段从基因组重建外显子、cDNA 和 CDS，核对 CDS 相位和翻译。全部 cDNA 和 CDS 序列吻合。AET 的 .2 和 .7 使用相同的下游编码起点 246721090，给出同一条 284 aa 蛋白，均为 .1 长模型的连续子串。.2 的注释外显子跨过 .1 的第一个内含子，.7 使用另一个转录起始边界。Tu 的 .T02 注释外显子跨过 .T01 的 287255537–287255762 内含子，并使用下游编码起点 287255952。其蛋白为 .T01 长模型的连续子串。这些是可核对的注释结构差异。实际可变剪接、转录起始及内部翻译起始仍缺少独立读段或蛋白证据。

AET .1 出现 TC-AG，.5 出现 GC-AC，.6 出现 AT-AG。其他已观察连接为 GT-AG 或 GC-AG。十条翻译与官方蛋白一致。AET .5 的首密码子为 TTG，常规翻译首位为亮氨酸，官方蛋白标为甲硫氨酸，余位吻合。三条非典型连接及 TTG 起始均须查阅独立证据。Tu 的三条模型在本轮均未发现非典型连接。长模型支持 SDR73C 倾向，短型的历史 SDR7C 局部树支持保留。座级家族保持未定。

## 大麦、其余参考敏感成员与历史对账

大麦 HORVU.MOREX.r3.1HG0047060 的 Q42850 精确自匹配从裁决证据中排除。异种 historical:783 及其他同簇成员保留为非自身、相关证据。B41 家族模型缺少充分留出校准。Q42850 与 historical:783 按一个同源簇计数。

其余 19 座保留暂定 SDR73C。结构域支持 SDR 超家族身份，B41/B43 域分数及小参考面板的保守位点为辅助指标。{summary['archived_tree_SDR73C_loci']} 座具归档 SDR73C 局部树支持。17 个历史变化座已复现，7 座为相关阳性参考互换，10 座为困难阴性搜索空间改变，两项均单列为分析口径影响。

[基因座叠加层](locus_adjudication_overlay.tsv) · [异构体叠加层](isoform_adjudication_overlay.tsv) · [历史对账](historical_17_adjudication.tsv) · [官方序列重建](splice/transcript_reconstruction.tsv) · [剪接连接](splice/junctions.tsv) · [异构体结构对比](splice/isoform_pair_structures.tsv)
""")
    artifact_manifest(AUDIT,status="COMPLETE",scope="automated_adjudication_with_explicit_uncertainty",**summary)
    print(summary,flush=True)


if __name__ == "__main__":
    adjudicate()
