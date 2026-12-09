"""只读核对上游记录并生成可复验的 Phase 03B-T 输入清单。"""
import csv
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
SDR = OUT.parent
BASE = SDR / "phase03b1"
SPECIES = ("Aet", "Tdic", "Hv")
COHORTS = ("expanded_positive", "v03_negative", "supplemental_negative")
HMM_TABLES = ("multi", "pfam_sensitivity_ga", "family", "old_hmm", "far")


def tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_json(path):
    return json.loads(path.read_bytes())


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def relative(path):
    return path.relative_to(ROOT).as_posix()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, encoding="utf-8").strip()


def sources():
    catalog = read_json(ROOT / "database/metadata/genome_catalog.json")["species"]
    return {sid: catalog[sid] for sid in SPECIES}


def verify():
    rows = list(tsv(OUT / "input_manifest.tsv"))
    for row in rows:
        if sha256(ROOT / row["path"]) != row["sha256"]:
            raise ValueError(f"上游输入文件发生变化：{row['path']}")
    return len(rows)


def audit():
    import os
    import psutil
    import yaml

    snapshot = BASE / "config/v03_execution_snapshot.yaml"
    frozen = yaml.safe_load(snapshot.read_bytes())
    historical = read_json(BASE / "run_manifest.json")
    if sha256(snapshot) != historical["frozen_snapshot_sha256"]:
        raise ValueError("Phase 03B-1 快照摘要不符")
    paths = {}

    def record(path, role, expected="", species="", source="", assembly="", release="", official_checksum=""):
        path = path if isinstance(path, str) else relative(path)
        full = ROOT / path
        actual = sha256(full)
        if expected and actual != expected:
            raise ValueError(f"与已保存的 SHA-256 不符：{path}")
        paths[path] = dict(path=path, role=role, species=species, bytes=full.stat().st_size,
                           sha256=actual, expected_sha256=expected, source=source,
                           assembly=assembly, release=release, official_checksum=official_checksum)

    for path, data in historical["artifacts"].items():
        record(path, "phase03b1_artifact", data["sha256"])
    snapshot_input_helper = relative(BASE / "inputs.py")
    for path, digest in frozen["source_sha256"].items():
        record(path, "frozen_v03", digest)
    for path, digest in frozen["script_versions"].items():
        if path == snapshot_input_helper and paths[path]["sha256"] != digest:
            paths[path]["role"] = "published_input_helper_differs_from_initial_snapshot"
        else:
            record(path, "frozen_v03", digest)
    for row in tsv(BASE / "config/hmm_model_policy.tsv"):
        if row["path"] != "NA":
            record(row["path"], "frozen_hmm", row["sha256"])
    for name in ("README.md", "AGENTS.md", "database/metadata/genome_manifest.tsv",
                 "database/metadata/genome_catalog.json", relative(BASE / "input_manifest.tsv"),
                 relative(BASE / "run_manifest.json"), "projects/SDR/phase03a/run_manifest.json",
                 "projects/SDR/phase03a/Phase03A_Report.md", "projects/SDR/phase03a/Ta_SDR_final_classification.tsv",
                 "projects/SDR/phase03a1/run_manifest.json", "projects/SDR/phase03a1/Phase03A1_Audit_Report.md",
                 "projects/SDR/phase03a1/Ta_SDR_audited_classification.tsv"):
        if name not in paths:
            record(name, "historical_context")
    official = {(r["species_id"], r["file_type"]): r for r in tsv(ROOT / "database/metadata/genome_manifest.tsv")}
    phase_inputs = {r["path"]: r["sha256"] for r in tsv(BASE / "input_manifest.tsv")}
    evidence = []
    for sid, entry in sources().items():
        if entry["status"] != "READY" or str(entry["database_release"]) != "63":
            raise ValueError(f"{sid} 未达到 Phase 01 验收条件")
        for kind in ("protein", "cds", "gff3"):
            row = official[sid, kind]
            name = entry["files"][kind]
            if (row["local_path"] != name or row["assembly_accession"] != entry["assembly_accession"]
                    or row["database_release"] != "63" or not row["validation_status"].startswith("file_verified_")
                    or phase_inputs[name] != row["local_sha256"]):
                raise ValueError(f"{sid}/{kind} 的版本或来源不符")
            record(name, kind, row["local_sha256"], sid, row["download_url"], entry["assembly_accession"],
                   row["database_release"], row["official_checksum"])
        mapping = f"database/genomes/{sid}/processed/gene_transcript_protein.tsv"
        record(mapping, "phase01_mapping", phase_inputs[mapping], sid)
        folder = BASE / "runs" / sid
        receipt = read_json(folder / "search_status.json")
        if receipt["status"] != "complete" or receipt["snapshot_sha256"] != sha256(snapshot):
            raise ValueError(f"{sid} 历史搜索回执不完整")
        names = [*(f"{label}.tsv" for label in HMM_TABLES),
                 *(f"{label}.reported.raw.tsv" for label in ("multi", "family", "old_hmm", "far")),
                 "multi.gathering.raw.tsv", "far.gathering.raw.tsv",
                 *(f"{c}/{f}" for c in COHORTS for f in ("blast.tsv", "blast.raw.tsv")),
                 "local_trees/tree_assessments.tsv"]
        for name in names:
            path = relative(folder / name)
            record(path, "historical_isoform_search", historical["artifacts"][path]["sha256"], sid)
        evidence.append(dict(species=sid, assembly=entry["assembly_accession"], release=63,
                             published_target_proteins=receipt["target_proteins"], evidence_files=len(names),
                             historical_reporting_scope="full_proteome", native_subset_reporting_recoverable=False,
                             strategy_b="representatives_only_native_search", strategy_c="historical_evidence_replay"))
    fields = list(next(iter(paths.values())))
    write_tsv(OUT / "input_manifest.tsv", fields, (paths[k] for k in sorted(paths)))
    write_tsv(OUT / "input_audit.tsv", list(evidence[0]), evidence)
    shutil.copyfile(snapshot, OUT / "config/v03_execution_snapshot.yaml")
    machine = dict(branch=git("branch", "--show-current"), commit=git("rev-parse", "HEAD"),
                   previous_commits=git("log", "-5", "--oneline").splitlines(),
                   preexisting_changes=[line for line in git("status", "--porcelain").splitlines()
                                        if "projects/SDR/phase03bt/" not in line],
                   os=platform.system(), cpu_logical=os.cpu_count(), memory_total=psutil.virtual_memory().total,
                   memory_available=psutil.virtual_memory().available, disk_free=shutil.disk_usage(OUT).free,
                   initial_input_helper_sha256=frozen["script_versions"][snapshot_input_helper],
                   published_input_helper_sha256=paths[snapshot_input_helper]["sha256"])
    dump(OUT / "audit_environment.json", machine)
    rows = "\n".join(f"| {r['species']} | {r['assembly']} | {r['published_target_proteins']:,} | {r['evidence_files']} |"
                     for r in evidence)
    (OUT / "reports").mkdir(exist_ok=True)
    (OUT / "reports/Phase03BT_Input_Audit.md").write_text(f"""# Phase 03B-T 输入审计

在 `{machine['branch']}` 的 `{machine['commit'][:12]}` 上检查 README、AGENTS、前五次提交及工作区。阶段外现有改动数为 {len(machine['preexisting_changes'])}。普通小麦 Phase 03A/03A.1 用于核对历史背景。本轮核验 {len(paths)} 个实际输入文件。运行前有 {machine['cpu_logical']} 个逻辑 CPU、{machine['memory_available']/2**30:.1f} GiB 可用内存和 {machine['disk_free']/2**30:.1f} GiB 可用磁盘。

| 材料 | 参考组装 | 历史实际搜索蛋白 | 逐异构体证据及局部树索引文件 |
|---|---|---:|---:|
{rows}

三种材料均使用已验收的 Ensembl Plants 63 蛋白、CDS、GFF3 和原始 ID。原始 BLASTP 三个参考队列、Pfam 标准及 GA、敏感 GA、两代家族 HMM 和 FAR 按目标蛋白 ID 可追溯。原始文件保存的是当时报告阈值内的阳性命中。候选座异构体表及基因座汇总各自另存。

历史命中足以在原全蛋白组报告范围内筛选代表蛋白并重放分类。缩小目标池会改变 BLASTP 与 HMM 的搜索空间及 E-value，历史表无法恢复此前未报告的边界命中。独立策略 B 只补跑代表蛋白，另保留同历史报告范围下的代表蛋白投影。策略 C 重放历史异构体的原有判定，并保留独立 B 证据。

历史 `inputs.py` 的当前 SHA-256 与 Phase 03B-1 发布清单一致，与初始快照中的脚本 SHA-256 有差异。两值均记入环境回执。搜索脚本、分类脚本、模型和生物学规则的摘要核对通过，本阶段沿用已发布实现。

[逐种审计](../input_audit.tsv) · [路径、来源与 SHA-256](../input_manifest.tsv) · [原规程执行快照](../config/v03_execution_snapshot.yaml)
""", encoding="utf-8")
    print(f"历史输入核验完成，共 {len(paths)} 个文件", flush=True)


if __name__ == "__main__":
    audit()
