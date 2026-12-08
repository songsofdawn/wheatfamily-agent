"""WheatFamily-Agent Phase 02 命令行入口。"""

import argparse
from contextlib import contextmanager
import importlib.metadata
import json
import logging
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

import psutil

from common import ROOT, atomic_bytes, curl, json_bytes, read_tsv, write_tsv
from families.benchmark_identification import DISCREPANCY_FIELDS, SUMMARY_FIELDS, UNIQUE, run_benchmark, version
from families.build_reference_catalog import build_reference
from families.classify_candidates import METHODS, group
from families.fetch_references import SETTINGS, config, fetch_all, timestamp
from families.inputs import BENCHMARK_SPECIES, PROJECT, fasta, phase01_inputs, sha256
from families.phase02_reports import report


@contextmanager
def phase_lock(root):
    with (root / "logs/phase02.lock").open("a+b") as handle:
        handle.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise ValueError("已有 Phase 02 命令正在使用本项目") from error
        yield


def command_output(args, decode="utf-8"):
    if not shutil.which(args[0]):
        return {"status": "missing"}
    try:
        proc = subprocess.run(args, capture_output=True, timeout=20, check=False)
    except subprocess.TimeoutExpired:
        return {"status": "timeout"}
    output = proc.stdout + proc.stderr
    if b"\x00" in output:
        decode = "utf-16-le"
    return dict(returncode=proc.returncode, output=output.decode(decode, errors="replace").strip())


def check(root, project, network):
    _, rows = phase01_inputs(root, full=True)
    write_tsv(project / "results/phase01_inputs.tsv", list(rows[0]), rows)
    memory = psutil.virtual_memory()
    result = dict(
        date=timestamp(), platform=platform.platform(), python=platform.python_version(),
        physical_cores=psutil.cpu_count(logical=False), logical_cores=os.cpu_count(),
        memory_bytes=memory.total, available_memory_bytes=memory.available,
        disk_free_bytes=shutil.disk_usage(root).free, git=command_output(["git", "--version"]),
        conda=command_output(["conda", "--version"]), wsl=command_output(["wsl", "--list", "--verbose"]),
        hmmsearch=command_output(["hmmsearch", "-h"]), packages={p: importlib.metadata.version(p)
                       for p in ("biopython", "pyhmmer", "pyyaml", "xlrd", "psutil")})
    for program in ("blastp", "mafft"):
        try:
            result[program] = version(root, program)
        except (ValueError, OSError, StopIteration, subprocess.SubprocessError):
            result[program] = "missing_or_not_executable"
    if network:
        result["network"] = {}
        for name, url in (("InterPro", "https://www.ebi.ac.uk/interpro/api/"),
                          ("UniProt", "https://rest.uniprot.org/uniprotkb/Q9C826.json"),
                          ("NCBI", "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/")):
            response = curl(SETTINGS, url, ("--output", os.devnull, "--write-out", "%{http_code}"))
            result["network"][name] = dict(returncode=response.returncode,
                                            http_status=response.stdout.decode(errors="replace"))
    atomic_bytes(project / "results/environment.json", json_bytes(result))
    logging.info("Phase 01 核对通过，9 个物种，共 %d 条本地输入记录", len(rows))


def literature(project):
    for name in ("literature_manifest.tsv", "literature_searches.tsv", "literature_europepmc.tsv"):
        rows = read_tsv(project / "reference/literature" / name)
        if not rows:
            raise ValueError(f"缺少已核对文献记录：{name}")
        logging.info("%s 包含 %d 条记录", name, len(rows))
    for name in ("SDR_Literature_Review.md", "SDR_Novelty_Assessment.md"):
        if not (project / "reports" / name).is_file():
            raise ValueError(f"缺少文献报告：{name}")


def latest_runs(root, project, verify=False):
    runs = {}
    for species in BENCHMARK_SPECIES:
        path = project / "benchmark" / species / "latest.json"
        if not path.is_file():
            continue
        record = json.loads(path.read_bytes())
        directory = root / record["path"]
        if record["species"] != species or not (directory / "completed.json").is_file():
            raise ValueError(f"{species} 运行标识无效")
        if verify:
            for name, expected in record["hashes"].items():
                if sha256(root / name) != expected:
                    raise ValueError(f"输入哈希已变化：{name}")
            for name, expected in record["output_hashes"].items():
                if sha256(directory / name) != expected:
                    raise ValueError(f"输出哈希已变化：{name}")
            candidates = read_tsv(directory / f"sdr_benchmark_{species}.tsv")
            observed = {row["gene_id"] for row in candidates if row["combined"] == "True"}
            reps = read_tsv(directory / "representatives.tsv")
            selected = [row for row in reps if row["combined"] == "True"]
            if len(observed) != len(selected) or observed != {row["gene_id"] for row in selected}:
                raise ValueError(f"{species} 基因代表记录不一致")
            if {row["protein_id"] for row in selected} != set(dict(fasta(directory / "representative_proteins.fasta"))):
                raise ValueError(f"{species} 代表 FASTA 与记录不一致")
        runs[species] = (directory, record)
    return runs


def publish(root, project, validate):
    if validate:
        literature(project)
        raw_manifest = read_tsv(project / "reference/metadata/reference_manifest.tsv")
        if not raw_manifest:
            raise ValueError("缺少参考数据清单")
        for row in raw_manifest:
            if row["status"] == "local_verified" and sha256(root / row["path"]) != row["local_sha256"]:
                raise ValueError(f"参考数据哈希已变化：{row['asset']}")
    runs = latest_runs(root, project, verify=validate)
    compare, delta, rebuilt_registry, control_results = [], [], [], []
    controls = read_tsv(project / "reference/metadata/sdr_reference_gene_mapping.tsv")
    for species, (path, run) in runs.items():
        name = f"sdr_benchmark_{species}.tsv"
        atomic_bytes(project / "benchmark" / species / name, (path / name).read_bytes())
        compare.extend(read_tsv(path / "method_comparison.tsv"))
        delta.extend(read_tsv(path / "benchmark_discrepancies.tsv"))
        rebuilt_registry.extend(row | {"run_id": run["run_id"]} for row in
                                read_tsv(path / "rebuilt/family_model_registry.tsv"))
        candidates = group(read_tsv(path / name), "gene_id")
        for control in controls:
            if control["species"] != species or control["cohort"] not in {"positive", "negative", "ambiguous"}:
                continue
            resolved = control["mapping_status"] in UNIQUE
            matches = candidates.get(control["current_gene_ids"], [])
            control_results.append(control | dict(
                run_id=run["run_id"], exact_control_denominator=control["mapping_status"] == "sequence_exact"
                and control["cohort"] in {"positive", "negative"},
                confidence=",".join(sorted({r["confidence"] for r in matches})) or "NA",
                pfam_models=",".join(sorted({model for r in matches for model in r["pfam_models"].split(",")}
                                            - {"NA"})) or "NA",
                **{method: any(r[method] == "True" for r in matches) if resolved else "NA" for method in METHODS}))
    out = project / "benchmark/comparison"
    write_tsv(out / "sdr_method_comparison.tsv", SUMMARY_FIELDS, compare)
    write_tsv(out / "sdr_benchmark_discrepancies.tsv", DISCREPANCY_FIELDS, delta)
    write_tsv(out / "sdr_control_comparison.tsv",
              """species run_id record_id cohort family mapping_status current_gene_ids
              current_protein_ids exact_control_denominator confidence pfam_models""".split() + list(METHODS),
              control_results)
    if rebuilt_registry:
        write_tsv(project / "reference/metadata/sdr_rebuilt_model_registry.tsv",
                  list(rebuilt_registry[0]), rebuilt_registry)
    report(project, runs, compare, delta)
    logging.info("完成阶段汇总，当前有 %d 个物种可复核，项目状态为 PARTIAL", len(runs))
    if validate and set(runs) != set(BENCHMARK_SPECIES):
        raise ValueError("两个正式基准尚未全部生成")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("check").add_argument("--network", action="store_true")
    for name in ("literature", "reference", "validate", "report"):
        commands.add_parser(name)
    benchmark = commands.add_parser("benchmark")
    benchmark.add_argument("--species", choices=BENCHMARK_SPECIES, required=True)
    benchmark.add_argument("--threads", type=int)
    args = parser.parse_args(argv)
    root = args.root.resolve(strict=True)
    project = root / PROJECT
    (root / "logs").mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(), logging.FileHandler(root / "logs/phase02.log", encoding="utf-8")])
    try:
        with phase_lock(root):
            if args.command == "check":
                check(root, project, args.network)
            elif args.command == "literature":
                literature(project)
            elif args.command in ("reference", "benchmark"):
                entries, _ = phase01_inputs(root)
                if args.command == "reference":
                    build_reference(root, project, entries, fetch_all(root, project))
                else:
                    rules = config(project, "sdr_identification_rules.yaml")
                    limit = os.cpu_count() or 1
                    if args.threads is not None and not 1 <= args.threads <= limit:
                        raise ValueError(f"线程数须在 1 至 {limit} 之间")
                    rules["threads"] = args.threads if args.threads is not None else min(limit, rules["threads"])
                    run_benchmark(root, project, entries, args.species, rules)
            else:
                publish(root, project, validate=args.command == "validate")
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
        logging.error("Phase 02 运行失败：%s", error)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
