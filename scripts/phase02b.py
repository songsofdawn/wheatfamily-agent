"""Phase 02B 的独立入口，复用 Phase 01 和 Phase 02 的只读输入。"""
import argparse
from collections import Counter, defaultdict
import hashlib
import io
import json
import logging
from pathlib import Path
import sys

import yaml
from pyhmmer.plan7 import HMMFile

from common import ROOT, atomic_bytes, json_bytes, read_tsv, write_tsv
from families.benchmark_identification import UNIQUE, profile
from families.inputs import fasta, phase01_inputs, sha256
from phase02b_audit import audit
from phase02b_benchmark import run_scope, METHODS
from phase02b_models import create_models
from phase02b_publish import publish
from phase02b_reference import PROJECT, PREVIOUS, assign_partitions, references
from phase02b_sources import collect
from phase02b_structure import compare_structures


def read_models(project):
    coverage = [r for r in read_tsv(project / "reference/hmm_family_coverage.tsv") if r["status"] == "calibrated"]
    models, families, thresholds = [], {}, {}
    for row in coverage:
        key = row["model"]
        path = project / "runs/models" / f"{key}.hmm"
        if sha256(path) != row["model_sha256"]:
            raise ValueError(f"家族模型校验失败 {key}")
        with HMMFile(io.BytesIO(path.read_bytes())) as handle:
            models.extend(handle)
        families[key] = row["family"]
        thresholds[key] = (float(row["sequence_cutoff"]), float(row["domain_cutoff"]))
    if not models:
        raise ValueError("没有可读的校准模型")
    return models, families, thresholds


def reconcile_audit(project):
    path = project / "benchmark/Phase02B_Missed_Member_Audit.tsv"
    results = read_tsv(path)
    if not results:
        return
    members = defaultdict(list)
    for row in read_tsv(project / "benchmark/sdr_member_evidence.tsv"):
        if row["scope"] in {"At", "Os"}:
            members[(row["scope"], row["gene_id"])].append(row)
    for row in results:
        calls = [r for gene in row["current_gene_ids"].split(",") for r in members[row["species"], gene]]
        row["phase02b_states"] = ",".join(sorted({r["status"] for r in calls})) or "NA"
        row["phase02b_supported_isoforms"] = ",".join(sorted({r["protein_id"] for r in calls
                                                              if r["improved_combined"] == "True"})) or "NA"
        row["phase02b_support"] = ",".join(sorted({r["reasons"] for r in calls})) or "NA"
    write_tsv(path, list(results[0]), results)
    history = read_tsv(project.parent / "reference/metadata/sdr_reference_gene_mapping.tsv")
    outcomes = []
    for row in history:
        if row["cohort"] != "historical":
            continue
        resolved = row["mapping_status"] in UNIQUE
        matches = members.get((row["species"], row["current_gene_ids"]), [])
        observations = {method: any(r[method] == "True" for r in matches) if resolved else "NA" for method in METHODS}
        explanation = ("mapping_unresolved" if not resolved else "included" if observations["improved_phylogeny"]
                       else ",".join(sorted({r["reasons"] for r in matches})) or "no_reported_candidate")
        outcomes.append(row | observations | {"interpretation": explanation})
    write_tsv(project / "benchmark/phase02b_history_outcomes.tsv",
              """species record_id historical_gene historical_protein current_gene_ids current_protein_ids
              mapping_status family interpretation""".split() + list(METHODS), outcomes)


def validate(root, project):
    b = project / "benchmark"
    meta = read_tsv(project / "reference/sdr_reference_metadata.tsv")
    seq = dict(fasta(project / "reference/sdr_reference_expanded.fasta"))
    coverage = read_tsv(project / "reference/hmm_family_coverage.tsv")
    audit_rows = read_tsv(b / "Phase02B_Missed_Member_Audit.tsv")
    comparisons = read_tsv(b / "phase02b_method_comparison.tsv")
    gold = read_tsv(b / "independent_validation.tsv")
    seeds = read_tsv(project / "runs/models/training_seeds.tsv")
    model_names = {r["family"] for r in coverage}
    expected = {r["family"] for r in read_tsv(root / PREVIOUS / "reference/metadata/sdr_family_classification.tsv")
                if r["angiosperm_observed"] == "True"}
    if model_names != expected:
        raise ValueError("覆盖审计与历史家族集合不一致")
    for row in meta:
        if row["reference_id"] in seq and hashlib.sha256(seq[row["reference_id"]].encode()).hexdigest() != row["sequence_sha256"]:
            raise ValueError("参考 FASTA 哈希与清单不符")
    if {r["cluster"] for r in gold} & {r["cluster"] for r in seeds}:
        raise ValueError("独立评估与 HMM 训练存在同源组重合")
    labels = {r["reference_id"]: r["partition"] for r in meta}
    run_data = project / "runs/external_curated"
    query_files = [run_data / name for name in ("blast_queries.fasta", "negative_blast/blast_queries.fasta",
                                                "old_blast/blast_queries.fasta")]
    if any(labels.get(rid) == "independent" for path in query_files if path.is_file() for rid, _ in fasta(path)):
        raise ValueError("独立评估与 BLAST 查询组重合")
    if any(labels[r["sequence_id"]] != "training" for r in seeds):
        raise ValueError("HMM 使用了非训练成员")
    if {(r["scope"], r["method"]) for r in comparisons} != {
            (scope, method) for scope in ("At", "Os", "external_curated") for method in METHODS}:
        raise ValueError("双蛋白组或独立面板的方法比较不完整")
    if Counter(row["issue"] for row in audit_rows) != {"missing_pfam": 6, "unresolved_mapping": 19, "experimental_regression": 3}:
        raise ValueError("原基准的开发案例审计缺漏")
    for row in read_tsv(project / "reference/source_manifest.tsv") + read_tsv(project / "reference/structure_sources.tsv"):
        if row["status"] in {"official_verified", "local_verified"} and sha256(root / row["path"]) != row["local_sha256"]:
            raise ValueError(f"来源归档哈希发生变化 {row['path']}")
    read_models(project)
    snapshot = json.loads((project / "run_manifest.json").read_bytes())
    for section in ("input_sha256", "output_sha256"):
        for name, digest in snapshot[section].items():
            if sha256(root / name) != digest:
                raise ValueError(f"运行快照哈希不符 {name}")
    if (project / "protocol_lock.json").exists():
        raise ValueError("当前 PARTIAL 证据条件下存在冻结文件")
    logging.info("通过数据一致性检查，独立面板 %d 条序列，覆盖审计 %d 个家族", len(gold), len(coverage))


def run_benchmark(root, project, entries, ref_rows, sequences, rules):
    models, families, thresholds = read_models(project)
    for scope in ("At", "Os", "external_curated"):
        directory = project / "runs" / scope
        directory.mkdir(parents=True, exist_ok=True)
        snapshot = directory / "evidence_snapshot.json"
        if snapshot.is_file():
            logging.info("复用搜索快照 %s", scope)
            continue
        members, _, _, blast, times = run_scope(root, project, entries, scope, ref_rows, sequences, models,
                                                 families, thresholds, rules)
        atomic_bytes(snapshot, json_bytes(dict(members=members, blast=dict(blast), timings=times)))
        logging.info("搜索完成 %s，证据蛋白 %d", scope, len(members))


def main():
    command = argparse.ArgumentParser(description=__doc__)
    command.add_argument("action", choices=("reference", "audit", "benchmark", "structures", "report", "validate"))
    command.add_argument("--root", type=Path, default=ROOT)
    args = command.parse_args()
    root = args.root.resolve(strict=True)
    project = root / PROJECT
    (root / "logs").mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(), logging.FileHandler(root / "logs/phase02b.log", encoding="utf8")])
    entries, _ = phase01_inputs(root)
    rules = yaml.safe_load((project / "config/rules.yaml").read_text(encoding="utf8"))
    if args.action == "validate":
        validate(root, project)
    elif args.action == "audit":
        audit(root, project, entries, rules)
    elif args.action == "structures":
        compare_structures(root, project)
    elif args.action == "reference":
        with profile() as observation:
            collect(root, project)
            rows, seq = references(root, project, entries)
            rows = assign_partitions(root, project, rows, seq, rules)
            create_models(root, project, rows, seq, rules)
        atomic_bytes(project / "reference/build_resources.json", json_bytes(observation))
    else:
        ref_rows = read_tsv(project / "reference/sdr_reference_metadata.tsv")
        _, sequences = references(root, project, entries)
        if args.action == "benchmark":
            run_benchmark(root, project, entries, ref_rows, sequences, rules)
        else:
            publish(root, project, entries, ref_rows, sequences, rules)
            reconcile_audit(project)
            from phase02b_summary import summarize
            summarize(root, project)


if __name__ == "__main__":
    main()
