"""复核困难阴性分支，并把非 SDR 结构域证据与序列命中相联。"""
from collections import Counter
import re

from audit_common import (A, B, C, OUT, RULES, archive, best_hit, check, collect, family_models,
                          joined, load_blast, model_hits, protein_sequences, qualified, save, table, unique, values)
from phase02b_benchmark import compatible


def marker(rule_name):
    description = rule_name.lower()
    if any(s in description for s in ("cinnamyl alcohol", "sinapyl alcohol", "alcohol dehydrogenase")):
        return "PF00107"
    if "malate dehydrogenase" in description or "lactate dehydrogenase" in description:
        return "PF00056"
    if "aldo-keto" in description or "chalcone reductase" in description:
        return "PF00248"
    return None


def full_domains(path):
    for r in table(path):
        for k in ("protein_from","protein_to","hmm_from","hmm_to"):
            r[k] = int(r[k])
        for k in ("hmm_coverage","sequence_bits","domain_bits"):
            r[k] = float(r[k])
        yield r


def main():
    queue = {r["gene_id"] for r in archive("review_queue") if "supplemental_hard_negative_review" in values(r["reasons"])}
    screened = archive("hard_negative_comparison")
    check(queue == {r["gene_id"] for r in screened if r["dominant_for_review"] == "True"}, "困难阴性队列与历史证据不一致")
    loci = unique(archive("final_classification"), "gene_id")
    members = collect((r for r in archive("member_evidence") if r["gene_id"] in queue),"gene_id")
    raw_positive = collect(load_blast(A / "runs/expanded_blast/blast.tsv"), "protein_id")
    raw_negative = collect(load_blast(A / "runs/hard_negative/blast.tsv"), "protein_id")
    domains = collect(full_domains(A / "runs/multi.tsv"),"protein_id")
    families = family_models()
    hmms = model_hits()
    neg_meta = unique(table(C / "benchmark/hard_negative_panel.tsv"), "panel_id")
    pos_meta = unique(table(B / "reference/sdr_reference_metadata.tsv"), "reference_id")
    legacy = collect(table(A / "runs/old_hmm.tsv"), "protein_id")
    ids = {r["protein_id"] for rows in members.values() for r in rows}
    sequences = protein_sequences(ids)
    check(ids == sequences.keys(), "困难阴性输入 FASTA 成员不完整")
    results, isoforms = [], []
    for gid in sorted(queue):
        evaluated = []
        for r in members[gid]:
            pid = r["protein_id"]
            pos_raw = best_hit(raw_positive[pid])
            pos = best_hit(h for h in raw_positive[pid] if qualified(h))
            negative_options = [h for h in raw_negative[pid] if qualified(h) and
                h["bitscore"] >= pos.get("bitscore", 0) + RULES["homology_score_margin"]]
            neg = best_hit(negative_options) or best_hit(raw_negative[pid])
            supported_markers = []
            for h in negative_options:
                label = marker(neg_meta[h["query_id"]]["protein_name"])
                for d in domains[pid]:
                    if (d["model"].split(".")[0] == label and d["passed"] == "True" and
                        d["hmm_coverage"] >= RULES["competing_hmm_coverage"] and compatible(d,h,("sstart","send"))):
                        supported_markers.append((h,d))
            region_hit, domain = max(supported_markers, key=lambda item: (item[0]["bitscore"],item[1]["domain_bits"]),
                                     default=({},{}))
            sdr_evidence = any(r[k] != "NA" for k in ("core_pfam","broad_pfam","accepted_family_hmms")) or (
                r["far_architecture"] == "True" or bool(pos))
            best_hmm = max(hmms[pid], key=lambda h: float(h["domain_bits"]), default={})
            best_old = max(legacy[pid], key=lambda h: float(h["domain_bits"]), default={})
            seq = sequences[pid]
            cofactor_positions = joined(m.start()+1 for m in re.finditer(r"TG...G.G",seq))
            catalytic_positions = joined(m.start()+1 for m in re.finditer(r"Y...K",seq))
            row = dict(gene_id=gid, protein_id=pid, transcript_id=r["transcript_id"], direct_candidate=r["direct_candidate"],
                original_isoform_status=r["identity_status"], seqid=r["seqid"], start=r["start"], end=r["end"],
                best_sdr_reference=pos_raw.get("query_id","NA"),
                best_sdr_family=pos_meta[pos_raw["query_id"]]["family"] if pos_raw else "NA",
                best_sdr_pident=pos_raw.get("pident","NA"), best_sdr_bits=pos_raw.get("bitscore","NA"),
                best_sdr_ref_coverage=pos_raw.get("query_coverage","NA"), best_sdr_target_coverage=pos_raw.get("target_coverage","NA"),
                qualified_sdr_reference=pos.get("query_id","NA"),
                best_non_sdr_reference=neg.get("query_id","NA"),
                non_sdr_name=neg_meta[neg["query_id"]]["protein_name"] if neg else "NA",
                non_sdr_pident=neg.get("pident","NA"), non_sdr_bits=neg.get("bitscore","NA"),
                non_sdr_ref_coverage=neg.get("query_coverage","NA"), non_sdr_target_coverage=neg.get("target_coverage","NA"),
                best_domain_aligned_negative=region_hit.get("query_id","NA"),
                negative_reference_source=neg_meta[region_hit["query_id"]]["source_asset"] if region_hit else "NA",
                negative_gain_bits=round(region_hit["bitscore"] - pos.get("bitscore",0),2) if region_hit else "NA",
                concordant_competing_pfam=domain.get("model","NA"), competing_domain_bits=domain.get("domain_bits","NA"),
                competing_domain_alignment=f"{domain['protein_from']}-{domain['protein_to']}" if domain else "NA",
                core_pfam=r["core_pfam"], broad_pfam=r["broad_pfam"], all_competing_pfam=r["competing_pfam"],
                observed_domains=r["observed_domains"], far_pair=r["far_architecture"],
                motif_cofactor=r["motif_cofactor"], motif_catalytic=r["motif_catalytic"],
                classical_cofactor_pattern_aa_positions=cofactor_positions,
                classical_yxxxk_pattern_aa_positions=catalytic_positions,
                motif_interpretation="sequence_pattern_only_in_unassigned_or_competing_context",
                best_family_hmm=best_hmm.get("model","NA"), family_hmm_label=families[best_hmm["model"]]["family"] if best_hmm else "NA",
                family_hmm_sequence_bits=best_hmm.get("sequence_bits","NA"), family_hmm_domain_bits=best_hmm.get("domain_bits","NA"),
                best_family_hmm_cutoff_passed=best_hmm.get("passed","NA"),
                best_legacy_hmm=best_old.get("model","NA"), best_legacy_hmm_domain_bits=best_old.get("domain_bits","NA"),
                family_hmm_admitted=r["accepted_family_hmms"], supplemental_negative_qualified=bool(negative_options),
                positive_sdr_evidence=sdr_evidence, concordant_non_sdr_evidence=bool(region_hit) and not sdr_evidence)
            evaluated.append(row)
        direct = [r for r in evaluated if r["direct_candidate"] == "True"]
        check(bool(direct), f"困难阴性座缺少直接命中：{gid}")
        check(loci[gid]["identity_status"] == "ambiguous", f"困难阴性队列基线状态与存档预期不符：{gid}")
        opposing = any(r["positive_sdr_evidence"] for r in evaluated)
        resolved = not opposing and all(r["concordant_non_sdr_evidence"] for r in direct)
        reason = ("concordant_non_sdr_homology_and_non_sdr_domain_on_all_candidate_isoforms" if resolved else
                  "sdr_evidence_conflicts_with_negative" if opposing else
                  "negative_homology_without_complete_concordant_domain_support")
        chosen = max(evaluated, key=lambda r: (r["concordant_non_sdr_evidence"], r["direct_candidate"]=="True",
                     r["supplemental_negative_qualified"], float(r["non_sdr_bits"]) if r["non_sdr_bits"] != "NA" else 0))
        results.append(chosen | dict(original_status=loci[gid]["identity_status"],
               audited_status="rejected" if resolved else "ambiguous", audit_confidence="strong" if resolved else "unresolved",
               direct_isoforms=len(direct), additional_isoforms=len(evaluated)-len(direct),
               isoforms_with_concordant_negative=sum(r["concordant_non_sdr_evidence"] for r in evaluated),
               explicit_non_sdr_evidence=resolved, reason=reason))
        isoforms.extend(evaluated)
    save("hard_negative_audit", results)
    save("hard_negative_isoform_evidence", isoforms)
    counts = Counter(r["audited_status"] for r in results)
    groups = Counter(r["concordant_competing_pfam"] for r in results if r["explicit_non_sdr_evidence"])
    table_text = "\n".join(f"| {kind} | {n} |" for kind,n in sorted(groups.items())) or "| 暂无 | 0 |"
    text = f"""# 困难阴性对照复核

归档队列和逐条 HSP 对账得到 {len(results)} 个候选基因座、{len(isoforms)} 个异构体观察。审计分类中 rejected 为 {counts['rejected']} 座，保留 ambiguous 为 {counts['ambiguous']} 座。原始 Phase 03A 分类保存在对应阶段。

审计采用原阈值核对同源身份、双向覆盖、分数差和域覆盖。只有全部直接检出异构体同时具备非 SDR 同源及同一区域的相容竞争结构域，且同座所有异构体均无通过门槛的正同源、SDR GA 域、FAR 配对或已校准家族 HMM，才登记有明确非 SDR 证据。竞争结构域调用取原 Pfam GA 结果。逐异构体表还列出经典 SDR 短序列模式的位置和弱家族 HMM 得分。模式位置仅作对照，催化位点的同源关系需要可比结构域和参考证据。

| 明确非 SDR 的同源家族对应域 | 基因座数 |
|---|---:|
{table_text}

逐座摘要给出当前最能解释结果的异构体。其余异构体、同源覆盖和域坐标可在逐异构体表中复核。已有 PDB 或 UniProt 参考的结构或酶学证据用于识别同源对照。小麦催化功能仍待实验核验。

[逐座复核](hard_negative_audit.tsv) · [逐异构体证据](hard_negative_isoform_evidence.tsv)
"""
    (OUT/"hard_negative_review_report.md").write_text(text,encoding="utf-8")
    print(f"困难阴性复核 {len(results)} 座，审计分类 {dict(counts)}", flush=True)


if __name__ == "__main__":
    main()
