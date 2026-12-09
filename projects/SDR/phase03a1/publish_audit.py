"""交叉验证审计交付，并生成独立的分类叠加表与中文报告。"""
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
import json
import platform
import re
import subprocess

import Bio
import numpy

from audit_common import (A, ANOMALIES, FOCUS, OUT, ROOT, RUN, archive, check, collect, fasta_records,
                          joined, save, sha256, table, unique, values)
from families.run_blast_search import executable
from family_audit import BOOT, TREE_BOOT
from model_audit import PAD
from reconcile import STATUSES


def read(filename):
    return list(table(OUT / f"{filename}.tsv"))


def classification(candidates, negatives, families, neighbors, models, groups):
    out = []
    for r in candidates:
        gid = r["gene_id"]
        before = r["original_status"]
        negative = negatives.get(gid, {})
        model = models.get(gid, {})
        family = families.get(gid, {})
        after = negative.get("audited_status",before)
        evidence = ["candidate_reconciliation.tsv"]
        if gid in groups:
            evidence.append("homeolog_group_reconciliation.tsv")
        review_family = "outside_focal_family_audit"
        if family:
            review_family = family["audit_evidence"]
            evidence.append("family_review_member_evidence.tsv")
        elif gid in neighbors:
            review_family = "nearby_family_review_provisional"
            evidence.append("family_review_member_evidence.tsv")
        if model:
            evidence.append("model_anomaly_audit.tsv")
        if negative:
            evidence.append("hard_negative_audit.tsv")
        if before != after:
            reason, confidence = negative["reason"], negative["audit_confidence"]
        elif negative:
            reason, confidence = negative["reason"], "unresolved"
        elif review_family == "sdr_identity_and_family_supported":
            reason, confidence = "original_identity_with_added_family_alignment_support", "comparative_support"
        elif family:
            reason, confidence = "original_identity_family_not_resolved_by_audit", "provisional_family"
        elif gid in neighbors:
            reason, confidence = (("local_family_similarity_without_sufficient_identity_evidence", "unresolved")
                                  if before == "ambiguous" else
                                  ("alternative_isoform_has_provisional_family_similarity", "original_evidence_only"))
        elif before == "ambiguous":
            reason, confidence = "original_ambiguity_retained", "unresolved"
        else:
            reason, confidence = "original_status_reconciled", "original_evidence_only"
        out.append(dict(gene_id=gid, representative_protein=r["representative_protein"], seqid=r["seqid"],
            original_status=before, audited_status=after, status_changed=before!=after, change_or_retention_reason=reason,
            original_family=r["family"], audited_family_label=r["family"],
            family_evidence_level=review_family, audit_confidence=confidence,
            model_audit_level=model.get("evidence_level","not_in_model_audit"),
            group_id=groups.get(gid,{}).get("group_id","NA"), evidence_sources=joined(evidence)))
    save("Ta_SDR_audited_classification", out)
    return out


def table_line(entries):
    return "\n".join("| " + " | ".join(map(str,r)) + " |" for r in entries)


def main():
    candidates = read("candidate_reconciliation")
    candidate_ids = unique(candidates,"gene_id")
    accepted = {r["gene_id"] for r in candidates if r["admitted"] == "True"}
    group_rows = read("homeolog_group_reconciliation")
    group_members = unique(group_rows,"gene_id")
    check(accepted == group_members.keys(), "暂定接纳与分组的基因座集合不同")
    group_breakdown = Counter(r["audit_group"] for r in group_rows)
    groups_of = {key: len({r["group_id"] for r in rows}) for key,rows in collect(group_rows,"audit_group").items()}
    copies = read("copy_slot_reconciliation")
    unique(copies,"slot_id")
    copy_breakdown = Counter(r["original_slot_status"] for r in copies)
    n_screen = sum(r["genomic_search_status"] == "searched" for r in copies)
    check(len(copies) == groups_of["dyad"] + 2*groups_of["unlinked_singleton"], "槽位分母不一致")
    check(all(r["source_gene_id"] != "NA" and r["confirmed_gene_loss"] == "False" for r in copies), "槽位证据不完整")
    negatives = unique(read("hard_negative_audit"),"gene_id")
    check(all(r["original_status"] == candidate_ids[g]["original_status"] for g,r in negatives.items()), "阴性审计原始分类不符")
    families = read("family_review_summary")
    check({r["family"] for r in families} == set(FOCUS), "重点家族覆盖不完整")
    evidence = read("family_review_member_evidence")
    check(len(evidence) == len({(r["family"],r["protein_id"]) for r in evidence}), "家族审计异构体记录重复")
    focused = unique((r for r in evidence if r["representative"] == "True"), "gene_id")
    check(focused.keys() == {r["gene_id"] for r in candidates if r["admitted"] == "True" and r["family"] in FOCUS},
          "重点家族中暂定接纳基因座未完整覆盖")
    for family in FOCUS:
        counted = {r["protein_id"] for r in evidence if r["family"] == family}
        observed = [h[0] for h,_ in fasta_records(OUT / f"{family}_candidate_proteins.fasta")]
        check(len(observed) == len(counted) and set(observed) == counted, f"重点家族 FASTA 对账失败：{family}")
    models = unique(read("model_anomaly_audit"), "gene_id")
    original_qc = {r["gene_id"] for r in archive("quality_control") if ANOMALIES.intersection(values(r["flags"]))}
    check(models.keys() == original_qc, "模型异常基因座审计范围不符")
    transcripts = read("model_anomaly_transcripts")
    check(len(transcripts) == len({r["protein_id"] for r in transcripts}) and
          {r["gene_id"] for r in transcripts} == models.keys(), "模型异常异构体覆盖不完整")
    neighbors = {r["gene_id"] for r in evidence if r["role"] == "ambiguous_neighbor"}
    outcomes = classification(candidates, negatives, focused, neighbors, models, group_members)
    transitions = Counter((r["original_status"],r["audited_status"]) for r in outcomes if r["status_changed"])
    old_counts = Counter(r["original_status"] for r in outcomes)
    new_counts = Counter(r["audited_status"] for r in outcomes)
    stronger = {g for g,r in focused.items() if r["audit_evidence"] == "sdr_identity_and_family_supported"}
    tier_groups = defaultdict(list)
    models_pass = defaultdict(list)
    for r in families:
        n = int(r["supported_subset"])
        label = r["family"]
        balanced_tree = int(r["assessed_accepted_tree_representatives"]) > 0 and (
            r["assessed_accepted_tree_representatives"] == r["tree_anchored_accepted_representatives"])
        if n and balanced_tree and int(r["experimental_anchor_count"]):
            tier = "eligible_supported_members_for_bounded_comparison"
        elif n:
            tier = "comparative_working_set_only"
        else:
            tier = "family_attribution_unresolved"
        for g in sorted(stronger):
            if focused[g]["family"] == label and g not in models:
                models_pass[label].append(g)
        tier_groups[tier].append(label)
        r["comparison_tier"] = tier
        r["supported_without_model_alert"] = len(models_pass[label])
    save("family_review_summary", families)
    safe_set = [dict(family=label, gene_id=g, protein_id=focused[g]["protein_id"], subgenome=focused[g]["subgenome"],
                     original_identity=focused[g]["original_locus_status"], evidence="reference_panel_and_sampled_tree",
                     family_catalog_status="provisional") for label in tier_groups["eligible_supported_members_for_bounded_comparison"]
                for g in models_pass[label]]
    save("family_bounded_comparison_members", safe_set,
         "family gene_id protein_id subgenome original_identity evidence family_catalog_status".split())
    family_labels, counts = defaultdict(set), Counter()
    for r in candidates:
        family_labels[r["family_bucket"]].add(r["family"])
        counts[r["family_bucket"]] += 1
    anomalies = Counter(r["evidence_level"] for r in models.values())
    anomaly_types = Counter(k for r in models.values() for k in values(r["audit_anomaly_type"]))
    tx_same = sum(r["cds_in_annotated_cdna"] == "True" for r in transcripts)
    grass_supported = sum(r["grass_reference"] != "NA" for r in models.values())
    family_table = table_line((r["family"],r["accepted_loci"],r["supported_subset"],r["family_uncertain"],
                              f"{r['min_length']} / {r['median_length']} / {r['max_length']}",
                              f"{r['A']} / {r['B']} / {r['D']} / {r['unplaced']}",
                              r["tandem_loci"],r["collinear_loci"],
                              f"{r['tree_anchored_accepted_representatives']}/{r['assessed_accepted_tree_representatives']}")
                             for r in families)
    group_table = table_line((k,groups_of.get(k,0),group_breakdown[k]) for k in (
        "triad","dyad","unlinked_singleton","multicopy_collinear_component","incomplete_collinear_component",
        "insufficient_unassigned","unplaced"))
    copy_table = table_line((k,v) for k,v in sorted(copy_breakdown.items()))
    class_table = table_line((s,old_counts[s],new_counts[s]) for s in STATUSES)
    s108 = next(r for r in families if r["family"]=="SDR108E")
    core_families = "、".join(tier_groups["eligible_supported_members_for_bounded_comparison"])
    working_families = "、".join(tier_groups["comparative_working_set_only"])
    neg_counts = Counter(r["audited_status"] for r in negatives.values())
    text = f"""# Phase 03A.1 普通小麦 SDR 结果审计

**PARTIAL。** 对账复核、局部比对和审计叠加表均已交付，统一筛查仍使用暂定 v0.3。全部统计重新读取原始 TSV 和本轮证据表。Phase 03A 和 Phase 02C 原始文件的 SHA-256 在审计前后核对一致。

## 一、候选与分类账

联合表、分类表、异构体表和证据表中可按官方基因座 ID 对回 {len(candidates):,} 个候选。分类表主键唯一，四类状态互斥，每个基因座的异构体集合及直接命中数已核查。

| 分类 | Phase 03A | 审计叠加 |
|---|---:|---:|
{class_table}

{len(accepted)} 个暂定接纳基因座包括 {counts['formal_SDR_label']} 个正式编号成员，归于 {len(family_labels['formal_SDR_label'])} 个 SDR 家族。另有 {counts['historical_reference_label']} 个成员沿用 {len(family_labels['historical_reference_label'])} 个历史参考分组，{counts['unassigned']} 个家族未定。审计后仍保留这 {len(accepted)} 个暂定接纳位点。分类叠加表记录原始状态、审计状态、证据来源和证据强度。

## 二、A/B/D 同源账

| 分组 | 组数 | 成员数 |
|---|---:|---:|
{group_table}

三类简单分组以外的 {len(accepted)-group_breakdown['triad']-group_breakdown['dyad']-group_breakdown['unlinked_singleton']} 个成员分别位于多拷贝共线连通组、三边支持不全的复杂共线组以及未定位组。多拷贝组允许同一亚基因组多成员。证据不全组有 A/B/D 各一成员，配对边尚未全部通过。全体记录无重复基因座。槽位从二联体每组 1 个和已定位单座每组 2 个推导，共 {groups_of['dyad']}×1 + {groups_of['unlinked_singleton']}×2 = {len(copies)} 个。

## 三、拷贝槽位

| 状态 | 槽位数 |
|---|---:|
{copy_table}

已搜索 {n_screen} 个，未明确定位 {len(copies)-n_screen} 个。此前未单列的 {copy_breakdown['partial_genomic_homology_review']+copy_breakdown['assembly_gap_review']} 个已搜索槽位，分别是 {copy_breakdown['partial_genomic_homology_review']} 个低覆盖共线片段及 {copy_breakdown['assembly_gap_review']} 个 N 富集区间且无合格命中。逐槽位从归档 HSP 重放最佳共线链并交叉验证覆盖、区间和状态。hit_identity 给出该链得分最高的 HSP 身份。无合格链时保存可用的最高分原始 HSP，并标记其未达门槛。真实拷贝丢失仍待验证。

## 四、困难阴性

{len(negatives)} 个队列位点全部审计。其中 {neg_counts['rejected']} 个有符合原同源阈值且同区段的非 SDR 竞争 Pfam 支持，直接候选异构体证据一致，审计级判定为 rejected。{neg_counts['ambiguous']} 个仍保留 ambiguous。逐座和异构体证据以及保守位点适用性见 [困难阴性报告](hard_negative_review_report.md)。

## 五、重点家族

对 {len(focused)} 个暂定接纳位点及其所有官方异构体、与八家族有关的归档争议近邻作 MAFFT 局部比对。树只包括按参考近邻和争议程度选择的代表蛋白及正、近缘家族锚点，用邻接树和 {TREE_BOOT} 次列自助抽样。成员级比对对可比较列作 {BOOT} 次重采样，要求同一家族引用的锚点至少两个、同族序列相似性胜过对照面板、原 BLASTP 达到 v0.3 同源条件且无主导替代家族、存在相容的 SDR 域并通过本轮完整性字段核对。相对面板结果为追加比较证据。锚点和竞争组来自历史模型校准与存档命中，历史标签和训练参考的邻近只能提供相对支持，抽样树亦受锚点和异构体覆盖限制。保守位点表区分 Phase 02B 已有实验参考位点和本轮从锚点排列得到的参考面板保守位点。部分家族缺少可映射的实验位点。

| 家族 | 暂定接纳 | 新增比较支持 | 家族未定 | 代表长度 aa 最短 / 中位 / 最长 | A/B/D/未定位 | 串联线索基因座 | 共线伙伴基因座 | 树支持 / 入树接纳代表 |
|---|---:|---:|---:|---|---|---:|---:|---:|
{family_table}

{len(stronger)} 个基因座获得新增的家族比较支持，{len(focused)-len(stronger)} 个仍需复核家族归属。其余 {len(accepted)-len(focused)} 个暂定接纳成员完成账目对账，未做本轮重点家族比对。SDR108E 的代表蛋白最短 {s108['min_length']} aa、中位 {s108['median_length']} aa、最长 {s108['max_length']} aa，满足重叠要求的家族内代表蛋白对中位身份 {100*float(s108['within_family_median_identity']):.1f}%。优先按锚定分支审查高度分化成员及 SDR115E 近邻，暂不冻结整族。

{core_families} 的 **{len(safe_set)} 个证据支持且无本轮异常模型标记的成员**可进入限定成员的正式比较。进入集以存在实验正锚、抽样树内接纳代表均有至少 70% 的对应锚点分支支持、成员级比较支持及无模型异常标记为依据。{working_families} 可保留为带标签的比较工作集。SDR50E 的本批成员保留暂定归属。八个家族的整套名录仍为暂定。

## 六、异常模型和转录证据

审计 {len(models)} 个原报告异常基因座，涉及 {len(transcripts)} 条官方转录本。其中 {tx_same} 条可在同版 Ensembl cDNA 找到对应 CDS，{grass_supported} 个基因座有归档禾本科参照蛋白的可比命中。本轮使用受审查位点两侧各最多 {PAD:,} bp 的局部基因组，按链方向和相对于 CDS 锚定 HSP 的顺序检查额外区段，并排除与邻近基因注释重叠的候选。优先回查替代异构体、外显子、翻译和 CDS 原坐标。公开 RNA-seq 或 Iso-Seq 数据若未在目标坐标查验独立接头读段，证据表记录为待核实。注释派生 cDNA 一致性记录为内部对账。RefSeq v2.1 注释转移背景和同组装可用研究数据见原始来源。[RefSeq v2.1 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8360199/) · [同组装转录组研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC8869726/) · [wGRN 补充注释](https://wheat.cau.edu.cn/wGRN/w29/?navbar=IDconversion)

| 模型复核证据等级 | 基因座数 |
|---|---:|
{table_line(sorted(anomalies.items()))}

| 复核异常类型，可重叠 | 基因座数 |
|---|---:|
{table_line((k,anomaly_types[k]) for k in ("putative_protein_truncation","incomplete_domain","putative_fusion_or_extension","possible_missing_exon","insufficient_evidence","no_obvious_anomaly"))}

## 七、Phase 03B 入口

具备按统一规程开展 **暂定筛查** 的输入和账目条件。跨物种正式定案仍需要近缘实验对照、模型校准、证据不全家族复核及缺失槽位的独立转录或共线证据。八个重点家族及可疑模型应随队列进入下一轮，保留既有置信度。原始搜索使用的 v0.3 阈值继续沿用。

[基因座对账](candidate_reconciliation.tsv) · [同源组对账](homeolog_group_reconciliation.tsv) · [槽位对账](copy_slot_reconciliation.tsv) · [重点家族](family_review_summary.tsv) · [限定成员集](family_bounded_comparison_members.tsv) · [模型审计](model_anomaly_audit.tsv) · [分类叠加](Ta_SDR_audited_classification.tsv)
"""
    (OUT / "Phase03A1_Audit_Report.md").write_text(text, encoding="utf-8")
    audited = dict(candidates=len(candidates), accepted=len(accepted), previous_classification={s:old_counts[s] for s in STATUSES},
        audited_classification={s:new_counts[s] for s in STATUSES},
        status_transitions={f"{a}_to_{b}":n for (a,b),n in transitions.items()},
        family_labels={k:dict(labels=len(family_labels[k]-{"NA"}),members=counts[k]) for k in
                       ("formal_SDR_label","historical_reference_label","unassigned")},
        group_members=dict(group_breakdown), group_counts=groups_of, copy_slots=len(copies), searched_copy_slots=n_screen,
        copy_states=dict(copy_breakdown), hard_negative_audited=len(negatives), hard_negative_decisions=dict(neg_counts),
        focus_family_loci=len(focused), stronger_family_evidence=len(stronger), family_uncertain=len(focused)-len(stronger),
        focus_family_comparison_tiers=dict(tier_groups),
        bounded_comparison_members=Counter(r["family"] for r in safe_set),
        anomaly_loci=len(models), anomaly_evidence_levels=dict(anomalies), anomaly_types=dict(anomaly_types),
        anomaly_transcripts=len(transcripts), annotation_cdna_cds_agreement=tx_same,
        grass_reference_loci=grass_supported)
    save_manifest(audited)
    print(json.dumps(audited, ensure_ascii=False, indent=2))


def save_manifest(summary):
    input_receipt = json.loads((RUN / "input_sha256.json").read_bytes())
    for relative, expected in input_receipt.items():
        check(sha256(ROOT / relative) == expected, f"审计结束时历史文件有变：{relative}")
    records = {}
    for p in OUT.rglob("*"):
        if p.is_file() and p.name != "run_manifest.json" and "__pycache__" not in p.parts:
            records[p.relative_to(ROOT).as_posix()] = {"bytes":p.stat().st_size, "sha256":sha256(p)}
    cmd_path = ".venv/phase02/Scripts/python.exe"
    prefix = OUT.relative_to(ROOT).as_posix()
    cmds = [[cmd_path, "-B", "-X", "utf8", f"{prefix}/{p}.py"]
            for p in ("audit_common","reconcile","negative_audit","family_audit","model_audit","publish_audit")]
    tests = {}
    for name in ("regression_tests","phase02c_tests","audit_checks"):
        path = RUN / f"{name}.log"
        if path.is_file():
            raw = path.read_text(encoding="utf-8-sig")
            count = re.search(r"Ran (\d+) tests?", raw)
            if count and re.search(r"^OK\s*$", raw, flags=re.MULTILINE):
                tests[name] = {"passed": int(count[1]), "path": path.relative_to(ROOT).as_posix()}
    prior = json.loads((A / "run_manifest.json").read_bytes())
    metadata = dict(status="PARTIAL", execution_status="completed", protocol="Phase02C_v0.3_provisional",
        generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        assembly="IWGSC_RefSeq_v2.1", accession="GCA_018294505.1", ensembl_plants_release=63,
        inputs_verified_unchanged=len(input_receipt), input_sha256_receipt=f"{prefix}/runs/input_sha256.json",
        mode="targeted_archive_audit", tests=tests, summary=summary,
        tools=dict(python=platform.python_version(), biopython=Bio.__version__, numpy=numpy.__version__,
                   mafft=prior["versions"]["mafft"], tblastn=subprocess.check_output(
                       [str(executable(ROOT,"tblastn")),"-version"],text=True).splitlines()[0]),
        settings=dict(mafft=["--auto","--thread","1"], local_nj_bootstraps=TREE_BOOT, local_nj_seed=310,
                      member_alignment_resamples=BOOT, alignment_resample_seed=311,
                      model_window_padding_bp=PAD, model_local_tblastn_evalue=1e-5),
        commands=cmds, artifacts=records)
    (OUT/"run_manifest.json").write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
