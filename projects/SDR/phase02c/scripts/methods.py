"""从历史原始 TSV 重算方法成员集合和分母。"""
import math
from collections import defaultdict

from common_c import B, OUT, ROOT, SDR, flag, load, present, read_tsv, report, save
from families.benchmark_identification import UNIQUE
from families.inputs import annotation, mapping_path
from phase02b_publish import unique_family

PRIMARY = dict(method_A="legacy_multi_pfam", method_B="expanded_legacy_rule",
               method_C="improved_combined", method_D="improved_phylogeny")
LEGACY = dict(legacy_single_pfam="PF00106", legacy_multi_pfam="multi_pfam",
              legacy_combined="combined", phase02_blastp="blastp", phase02_family_hmm="family_hmm")
COMPONENT = ("expanded_blastp", "calibrated_family_hmm", "phase02_multi_pfam_component", "auxiliary_far")
METHODS = (*PRIMARY, "method_union", "method_intersection", "legacy_single_pfam", "legacy_combined",
           "phase02_blastp", "phase02_family_hmm", *COMPONENT)
FAMILY = dict(method_B="expanded_legacy_rule", method_C="improved_combined",
              method_D="improved_phylogeny", legacy_combined="legacy_combined")


def flags(values):
    return values | {
        "method_union": any(values[m] for m in PRIMARY),
        "method_intersection": all(values[m] for m in PRIMARY),
    }


def joined(values):
    return ";".join(sorted({str(x) for x in values if present(x)})) or "NA"


def one(values):
    found = set(values) - {"NA", "Unclassified", "", None}
    return next(iter(found)) if len(found) == 1 else "NA"


def wilson(success, total):
    if not total:
        return "NA"
    z = 1.959963984540054
    mid = success / total
    half = z * math.sqrt(mid * (1 - mid) / total + z**2 / (4 * total**2))
    return "{:.6f},{:.6f}".format(max(0, (mid + z*z/(2*total) - half) / (1 + z*z/total)),
                                 min(1, (mid + z*z/(2*total) + half) / (1 + z*z/total)))


def ratio(n, d):
    return n / d if d else "NA"


def evaluate(scope, loci, method):
    selected = [r for r in loci if r.get(method) is True]
    historical = [r for r in loci if r["historical_reference_status"] == "unique_mapped"]
    with_family = [r for r in loci if present(r["expected_family"])]
    tp = sum(r.get(method) is True and r["known_control_status"] == "positive" for r in loci)
    fp = sum(r.get(method) is True and r["known_control_status"] == "negative" for r in loci)
    fn = sum(r.get(method) is False and r["known_control_status"] == "positive" for r in loci)
    tn = sum(r.get(method) is False and r["known_control_status"] == "negative" for r in loci)
    h = sum(r.get(method) is True for r in historical)
    family_assigned = [r for r in with_family if r.get(method) is True and present(r.get(method + "_family"))]
    correct = sum(r["expected_family"] == r[method + "_family"] for r in family_assigned)
    den = math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
    return dict(scope=scope, method=method, admitted=len(selected), historical_hit=h,
                historical_total=len(historical), historical_recall=ratio(h, len(historical)),
                historical_95ci=wilson(h, len(historical)), TP=tp, FP=fp, TN=tn, FN=fn,
                positive_total=tp+fn, negative_total=tn+fp, precision=ratio(tp,tp+fp), recall=ratio(tp,tp+fn),
                specificity=ratio(tn,tn+fp), false_admission=ratio(fp,fp+tn), F1=ratio(2*tp,2*tp+fp+fn),
                MCC=ratio(tp*tn-fp*fn,den), precision_95ci=wilson(tp,tp+fp), recall_95ci=wilson(tp,tp+fn),
                specificity_95ci=wilson(tn,tn+fp), false_admission_95ci=wilson(fp,tn+fp),
                family_correct=correct, family_assigned=len(family_assigned), family_total=len(with_family),
                family_accuracy=ratio(correct,len(family_assigned)), family_95ci=wilson(correct,len(family_assigned)),
                family_coverage=ratio(len(family_assigned),len(with_family)),
                unresolved=sum(r.get(method) is False and r["final_evidence_level"] == "ambiguous" for r in loci))


def decisions(row, old, blast, hmm):
    result = {key: flag(row.get(field)) for key, field in (PRIMARY | {
        "legacy_single_pfam":"legacy_single_pfam", "legacy_combined":"legacy_combined"}).items()}
    return flags(result | dict(phase02_blastp=flag(old.get("blastp")),
                              phase02_family_hmm=flag(old.get("family_hmm")),
                              expanded_blastp=blast, calibrated_family_hmm=hmm,
                              phase02_multi_pfam_component=result["method_A"],
                              auxiliary_far=flag(row.get("far_architecture"))))


def member_tables():
    all_isoforms, loci = [], []
    members = read_tsv(B / "benchmark/sdr_member_evidence.tsv")
    mapping = read_tsv(SDR / "reference/metadata/sdr_reference_gene_mapping.tsv")
    history = read_tsv(B / "benchmark/phase02b_history_outcomes.tsv")
    for sid in ("At", "Os"):
        source = ROOT / load(SDR / f"benchmark/{sid}/latest.json")["path"]
        old = {(r["gene_id"], r["protein_id"]): r for r in read_tsv(source / f"sdr_benchmark_{sid}.tsv")}
        cur = {(r["gene_id"],r["protein_id"]): r for r in members if r["scope"] == sid}
        mapped = defaultdict(list)
        uncertain_mapping = defaultdict(list)
        controls = defaultdict(set)
        for row in history:
            if row["species"] != sid or not present(row["current_gene_ids"]):
                continue
            if row["mapping_status"] in UNIQUE and "," not in row["current_gene_ids"]:
                mapped[row["current_gene_ids"]].append(row)
            else:
                for gene in row["current_gene_ids"].split(","):
                    uncertain_mapping[gene].append(row)
        for row in mapping:
            if row["species"] == sid and row["cohort"] in {"positive","negative"} and row["mapping_status"] == "sequence_exact":
                controls[row["current_gene_ids"]].add(row["cohort"])
        blast = {r["protein_id"] for r in read_tsv(B / f"runs/{sid}/blast.tsv") if flag(r["passed"]) or
                 (float(r["pident"]) >= 40 and min(float(r["query_coverage"]),float(r["target_coverage"])) >= .60)}
        hmm = {r["protein_id"] for r in read_tsv(B / f"runs/{sid}/family.tsv") if flag(r["passed"])}
        genes = set(mapped) | set(uncertain_mapping) | set(controls) | {g for g, p in cur.keys() | old.keys()}
        grouped = defaultdict(list)
        for pid, annotations in annotation(mapping_path(ROOT, sid)).items():
            for ann in annotations:
                gid = ann["gene_id"]
                if gid not in genes:
                    continue
                row = cur.get((gid,pid), {})
                legacy = old.get((gid,pid), {})
                ev = decisions(row,legacy,pid in blast,pid in hmm)
                current = dict(species=sid, gene_id=gid, protein_id=pid, transcript_id=ann["transcript_id"])
                evidence_fields = ("status family family_evidence expanded_legacy_family legacy_family core_pfam broad_pfam "
                                   "competing_pfam accepted_family_hmms positive_query negative_query reasons integrity "
                                   "phylogeny_status phylogeny_family phylogeny_membership phylogeny_support").split()
                current.update({key: row.get(key, "NA") for key in evidence_fields})
                current.update(ev, original_blast_family=legacy.get("blast_family_prediction","NA"),
                               original_hmm_family=legacy.get("family_hmm_prediction","NA"))
                grouped[gid].append(current)
                all_isoforms.append(current)
        for gid, rs in sorted(grouped.items()):
            ev = flags({m: any(r[m] for r in rs) for m in METHODS})
            hist = mapped.get(gid, [])
            control = controls.get(gid, set())
            state = next((s for s in ("high_confidence","probable","ambiguous","rejected")
                          if s in {r["status"] for r in rs}), "unreported")
            if state == "ambiguous" and ev["method_D"]:
                state = "probable"
            profiles = {key + "_family": unique_family([r for r in rs if r[key]], method) for key, method in FAMILY.items()}
            profiles["phase02_blastp_family"] = one(r["original_blast_family"] for r in rs if r["phase02_blastp"])
            profiles["phase02_family_hmm_family"] = one(r["original_hmm_family"] for r in rs if r["phase02_family_hmm"])
            candidate_families = [profiles.get(m + "_family") for m in PRIMARY if ev[m]]
            profiles.update(method_union_family=one(candidate_families),
                            method_intersection_family=one(candidate_families) if ev["method_intersection"] else "NA")
            evidence = []
            for field in ("core_pfam","broad_pfam","competing_pfam","accepted_family_hmms","positive_query",
                          "negative_query","phylogeny_family","integrity","reasons"):
                value = joined(r[field] for r in rs)
                if present(value):
                    evidence.append(f"{field}={value}")
            expected = one(r["family"] for r in hist)
            chosen = ",".join(m for m in PRIMARY if ev[m]) or "NA"
            conflicts = []
            if ev["method_union"] != ev["method_intersection"]:
                conflicts.append("主方法支持=" + chosen)
            if ev["method_D"] and not ev["method_C"]:
                conflicts.append("仅局部树使改进规则接纳")
            if any(present(r["competing_pfam"]) or present(r["negative_query"]) for r in rs):
                conflicts.append("有竞争模型或负同源证据")
            if hist and not ev["method_intersection"]:
                conflicts.append("至少一种主方法未恢复历史座")
            if len(control) == 1:
                label = next(iter(control))
                misses = [m for m in PRIMARY if ev[m] != (label == "positive")]
                if misses:
                    conflicts.append("实验对照判定偏差=" + ",".join(misses))
            families = set(candidate_families) - {None,"NA"}
            if len(families) > 1 or (present(expected) and families - {expected}):
                conflicts.append("归类差异=" + ",".join(sorted(families)))
            alternative = [m for m in METHODS[6:] if ev[m] != ev["method_D"]]
            if alternative:
                conflicts.append("与D不同的旧方法或证据组件=" + ",".join(alternative))
            loci.append(dict(species=sid,gene_id=gid,transcript_id=joined(r["transcript_id"] for r in rs),
                             protein_id=joined(r["protein_id"] for r in rs), **ev, **profiles,
                             expected_family=expected,historical_reference_status="unique_mapped" if hist else
                             "uncertain_mapping" if gid in uncertain_mapping else "unlisted",
                             historical_record_ids=joined(r["record_id"] for r in hist + uncertain_mapping.get(gid,[])),
                             known_control_status=one(control),final_evidence_level=state,
                             evidence_sources=" | ".join(evidence) or "NA",conflict_reason=" | ".join(conflicts) or "NA"))
    return loci, all_isoforms


def main():
    loci, isoforms = member_tables()
    save("benchmark/method_member_matrix.tsv", list(loci[0]), loci)
    save("benchmark/method_transcript_matrix.tsv", list(isoforms[0]), isoforms)
    discordant = [r for r in loci if r["conflict_reason"] != "NA"]
    save("benchmark/method_discordant_audit.tsv", list(loci[0]), discordant)
    metrics = [evaluate(s, [r for r in loci if r["species"] == s], m) for s in ("At","Os") for m in METHODS]
    prior_external = {r["protein_id"]:r for r in read_tsv(B / "benchmark/sdr_member_evidence.tsv")
                      if r["scope"] == "external_curated"}
    for scope in ("Phase02B_external_replay","Phase02B_strict_replay"):
        rows = []
        for r in read_tsv(B / "benchmark/independent_validation.tsv"):
            if scope.endswith("strict_replay") and flag(r["near_prior_control"]):
                continue
            values = flags({m: flag(r[k]) for m,k in PRIMARY.items()} | {
                m: flag(r[m]) for m in ("legacy_single_pfam","legacy_combined")})
            row = dict(known_control_status=r["expected_label"], expected_family=r["expected_family"],
                       final_evidence_level=r["status"], historical_reference_status="unlisted", **values)
            for m,f in FAMILY.items():
                row[m+"_family"] = unique_family([prior_external.get(r["protein_id"],r)], f)
            rows.append(row)
        metrics += [evaluate(scope, rows, m) for m in values]
    save("benchmark/method_metrics.tsv", list(metrics[0]), metrics)
    reported = [r for r in metrics if r["scope"] in ("At","Os") and r["method"] in METHODS[:8]]
    table = "\n".join(f"| {r['scope']} | {r['method']} | {r['admitted']} | {r['historical_hit']}/{r['historical_total']} | "
                      f"{r['TP']}/{r['positive_total']} | {r['FP']}/{r['negative_total']} | "
                      f"{r['family_correct']}/{r['family_assigned']}/{r['family_total']} | {r['unresolved']} |" for r in reported)
    report("Phase02C_Audit_Report.md", f"""
# Phase 02C 方法审计

[初始只读审计](Phase02C_Initial_Audit.md) · [基因座矩阵](../benchmark/method_member_matrix.tsv) · [原始异构体矩阵](../benchmark/method_transcript_matrix.tsv) · [逐座差异](../benchmark/method_discordant_audit.tsv) · [完整指标](../benchmark/method_metrics.tsv)

矩阵共 {len(loci)} 个候选、对照或历史映射涉及的基因座，保留 {len(isoforms)} 条官方蛋白和转录本关联。逐座差异表含 {len(discordant)} 行。A 为原多 Pfam，B 为扩库后原联合规则，C 为改进联合规则，D 为加入局部树。并集和交集在基因座层面计算，交集允许不同方法命中同座不同异构体。组件列另显示原 BLASTP、原 HMM、扩库 BLASTP、校准 HMM及 FAR 成对架构。

| 物种 | 方法 | 接纳座 | 历史唯一映射恢复 | 开发阳性 | 开发阴性纳入 | 家族正确/已定/可评 | 未决未接纳 |
|---|---|---:|---:|---:|---:|---:|---:|
{table}

历史分母仅纳入唯一映射座并去重。多座及未映射记录保留于历史输入和复核表。家族分母要求历史家族标签在该座无冲突，正确率按有家族判定的座计算，覆盖率按可评座计算。历史一致性以既有历史分类为比较基准，属于回顾性指标。开发对照分母以原始序列完全一致的映射为准。外部旧面板单列全组与排除近邻后的重演。A/F 等宽口径结果仍需检查竞争域；单方法无命中和存在证据冲突的含义见异构体表。
""")


if __name__ == "__main__":
    main()
