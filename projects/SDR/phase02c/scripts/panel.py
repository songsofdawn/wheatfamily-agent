"""按序列连通分量隔离新实验对照，复跑既有规则。"""
from collections import defaultdict
from hashlib import sha256

from common_c import B, OUT, ROOT, SDR, present, read_tsv, report, save
from families.inputs import fasta
from families.run_blast_search import run_blast
from methods import PRIMARY, evaluate, flags
from phase02b_publish import unique_family
from screen import CFG, RULES, old_model_records, reference, screen


def related(hit):
    reciprocal = min(hit["query_coverage"],hit["target_coverage"])
    broad = hit["pident"] >= CFG["cluster_identity"] and reciprocal >= CFG["cluster_reciprocal_coverage"]
    exact_fragment = (hit["pident"] >= CFG["target_fragment_identity"] and
                      hit["length"] >= CFG["target_fragment_min_length"] and
                      max(hit["query_coverage"],hit["target_coverage"]) >= .90)
    return broad or exact_fragment


def prior_sequences():
    meta, seq = reference()
    references = {"B:" + rid: sequence for rid,sequence in seq.items()}
    for filename in ("sdr_reference_proteins.fasta", "sdr_negative_controls.fasta"):
        references.update({"A:" + rid:seq for rid,seq in fasta(SDR / "reference/proteins" / filename)})
    for path, _ in old_model_records():
        for seed in sorted(path.glob("rebuilt_*.fa")):
            references.update({f"Aseed:{seed.stem}:{rid}": s
                               for rid,s in fasta(seed) if "-" not in s})
    for scope in ("At","Os","external_curated"):
        for dirname in ("", "negative_blast", "old_blast"):
            path = B / f"runs/{scope}" / dirname / "blast_queries.fasta"
            if path.exists():
                references.update({f"Bquery:{scope}:{dirname}:{rid}":s for rid,s in fasta(path)})
    return references, meta


def partition(records, sequences, references, metadata, hits):
    parents = {k:k for k in sequences.keys() | references.keys()}

    def root(k):
        while parents[k] != k:
            parents[k] = parents[parents[k]]
            k = parents[k]
        return k

    def link(a, b):
        a, b = sorted((root(a),root(b)))
        parents[b] = a

    exact = {}
    for k,seq in (references | sequences).items():
        link(k,exact.setdefault(seq,k))
    for h in hits:
        if related(h):
            link(h["query_id"],h["protein_id"])
    prior_accessions = {r["reference_id"] for r in metadata if not r["reference_id"].startswith("historical:")}
    accessions = {}
    for r in records:
        k = r["panel_id"]
        for accession in r["accession"].split(";"):
            link(k, accessions.setdefault(accession,k))
            for prior in ("A:"+accession,"B:"+accession):
                if prior in parents:
                    link(k,prior)
    clusters = defaultdict(list)
    reference_hits = defaultdict(list)
    for r in records:
        clusters[root(r["panel_id"])].append(r)
    for k in references:
        reference_hits[root(k)].append(k)
    output = []
    for group, rs in sorted(clusters.items()):
        labels = {r["label"] for r in rs}
        cluster = sha256("|".join(sorted(r["sequence_hash"] for r in rs)).encode()).hexdigest()[:16]
        attached = reference_hits[group]
        # 每个连通分量取一个代表。优先用新存档的实验结构。
        rep = min(rs,key=lambda r:(r["source_database"] != "wwPDB / RCSB", r["panel_id"]))
        developed = any(r["source_database"] != "wwPDB / RCSB" or
                        bool(set(r["accession"].split(";")) & prior_accessions) or
                        r["species"] == "Arabidopsis thaliana" or "Oryza sativa" in r["species"] for r in rs)
        for r in rs:
            status = ("label_conflict" if len(labels)>1 else "redundant" if r is not rep else
                      "prior_reference_near" if attached else "development_or_prior_panel" if developed else
                      "strict_observed_holdout")
            output.append(r | dict(cluster=cluster,partition=status,representative=r is rep,
                                   linked_prior_count=len(attached),linked_prior_examples=";".join(sorted(attached)[:10]) or "NA"))
    return sorted(output,key=lambda r:r["panel_id"])


def main():
    recs = read_tsv(OUT / "runs/panel_source_records.tsv")
    seq = dict(fasta(OUT / "runs/panel_sequences.fasta"))
    prior, meta = prior_sequences()
    directory = OUT / "runs/panel_leakage"
    directory.mkdir(exist_ok=True)
    # 全图连通分量包含参考-参考边，避免经由训练序列的间接近邻。
    distinct = {}
    for k,s in (prior | seq).items():
        distinct.setdefault(s,k)
    collapsed = {k:s for s,k in distinct.items()}
    hit, _ = run_blast(ROOT,collapsed,collapsed,directory,RULES)
    edges = [h for h in hit if h["query_id"] != h["protein_id"] and related(h)]
    save("runs/panel_leakage_edges.tsv","query_id protein_id pident length query_coverage target_coverage",edges)
    rows = partition(recs,seq,prior,meta,hit)
    for label, name in (("positive","independent_positive_panel"),("negative","hard_negative_panel")):
        save(f"benchmark/{name}.tsv",list(rows[0]),[r for r in rows if r["label"] == label])
    targets = {r["panel_id"]:seq[r["panel_id"]] for r in rows if r["representative"] and r["partition"] != "label_conflict"}
    relation = {k:[dict(gene_id=k,transcript_id=k,translation_status="NA")] for k in targets}
    output = screen("panel_screen",targets,relation)
    results = []
    for r in rows:
        pid = r["panel_id"]
        if pid not in output:
            continue
        ev = output[pid]
        methods = flags({m:ev[k] for m,k in PRIMARY.items()} | {
            m:ev[m] for m in ("legacy_single_pfam","legacy_combined","phase02_blastp","phase02_family_hmm")})
        labels = {m+"_family":unique_family([ev], k) for m,k in PRIMARY.items()}
        labels["legacy_combined_family"] = ev["legacy_family"]
        results.append(ev | methods | labels | dict(panel_id=pid, partition=r["partition"],
                       known_control_status=r["label"], expected_family=r["SDR_family"], cluster=r["cluster"],
                       historical_reference_status="unlisted", final_evidence_level=ev["status"]))
    save("benchmark/panel_method_outcomes.tsv",list(results[0]),results)
    metrics = []
    for name, subset in (("panel_cluster_replay",results), ("panel_strict",[
        r for r in results if r["partition"] == "strict_observed_holdout"])):
        metrics.extend(evaluate(name,subset,m) for m in methods)
    save("benchmark/panel_metrics.tsv",list(metrics[0]),metrics)
    table = "\n".join(f"| {r['scope']} | {r['method']} | {r['TP']} | {r['FP']} | {r['TN']} | {r['FN']} | "
                      f"{r['recall_95ci']} | {r['specificity_95ci']} |" for r in metrics
                      if r["method"] in (*PRIMARY,"method_union","method_intersection"))
    positive = sum(r["label"] == "positive" for r in rows)
    negative = len(rows) - positive
    strict = [r for r in results if r["partition"] == "strict_observed_holdout"]
    strict_positive = sum(r["known_control_status"] == "positive" for r in strict)
    strict_negative = len(strict) - strict_positive
    misses = [r["panel_id"] for r in strict if r["known_control_status"] == "positive" and not r["method_A"]]
    report("Phase02C_Validation_Report.md", f"""
# Phase 02C 实验对照与泄漏检查

核验了 {positive} 条阳性和 {negative} 条困难阴性记录。其中包含已在 Phase 02B 见过的记录及新结构。域或机制有直接实验支持；PDB 使用存档实体的实验构建体序列，可能含实验标签、缺少天然转运肽或仅保存成熟蛋白。家族号只在有项目命名依据时填写。每个连通分量只取一条作为评估单位。

严格组剩 {strict_positive} 个阳性簇、{strict_negative} 个阴性簇。阴性包含跨物种 Rossmann 酶及其它类似氧化还原酶，用于挑战结构域和同源证据，记录的物种可逐条筛选。旧多 Pfam 漏检的严格阳性为 {', '.join(misses) or '无'}，逐项依据见结果表。仍未达到每类至少 20 个独立簇的目标。

全库 BLASTP 使用 E ≤ {RULES['blast_reporting_evalue']}。边要求氨基酸一致性 ≥ {CFG['cluster_identity']}%、双向单 HSP 覆盖 ≥ {CFG['cluster_reciprocal_coverage']:.0%}，或一致性 ≥ 95%、长度 ≥ 80、任一方向覆盖 ≥ 90% 的近全长片段。显式匹配序列哈希及 UniProt accession。与 Phase 02/02B 参考、可提取种子和实际查询相连的分量，以及包含旧实验面板或 At/Os 的分量，均排除出严格组。Pfam 原始种子全集的独立性无法证明，因此“严格”限定于本地可审计参考。旧结果与新分类分别保留。

在模型比较前用固定 Phase 02B 参数运行该面板。本阶段 HMM 比较仅以既有留出组和旧开发阴性定阈，面板结果没有参与阈值选择。此面板由人工精选且类别比例由设计决定，precision 与 F1 仅描述此面板。阴性以未获准纳入计 TN，身份状态另列；NA 表示此条件下指标不定义。区间为 Wilson 95% 区间。

| 面板 | 方法 | TP | FP | TN | FN | Recall 95% CI | Specificity 95% CI |
|---|---|---:|---:|---:|---:|---|---|
{table}

[阳性](../benchmark/independent_positive_panel.tsv) · [阴性](../benchmark/hard_negative_panel.tsv) · [逐条误判及证据](../benchmark/panel_method_outcomes.tsv) · [全指标](../benchmark/panel_metrics.tsv) · [下载记录](../runs/panel_download_manifest.tsv) · [来源排除记录](../runs/panel_source_exclusions.tsv)
""")


if __name__ == "__main__":
    main()
