"""冻结输入、运行已发布 v0.3 引擎并保留可恢复的搜索回执。"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import os
import platform
import shutil
import sys
import time
from unittest.mock import patch

import Bio
import numpy
import psutil
import pyhmmer
import yaml

OUT = Path(__file__).resolve().parent
SDR = OUT.parent
ROOT = OUT.parents[2]
A = SDR / "phase03a"
A1 = SDR / "phase03a1"
B1 = SDR / "phase03b1"
BT = SDR / "phase03bt"
RUN = OUT / "runs"
SPECIES = ("Ta", "Td", "Tdic", "Tu", "Aet", "Hv", "Sc")
NEW = ("Td", "Tu", "Sc")
OLD_B = ("Aet", "Tdic", "Hv")
HMM_TABLES = ("multi", "pfam_sensitivity_ga", "family", "old_hmm", "far")
COHORTS = ("expanded_positive", "v03_negative", "supplemental_negative")
SNAPSHOT = OUT / "config/v03_execution_snapshot.yaml"

sys.path[:0] = [str(B1), str(BT)]
from audit import dump, git, read_json, relative, sha256, tsv, write_tsv
from inputs import RULES, catalog, read_species, version
import classify_species as classifier
from screen_species import blast_search, hmm_search, timestamp
from inventory_run import run as transcript_inventory
from validate_genomes import fasta_records

csv.field_size_limit(max(csv.field_size_limit(), 8 * 1024 * 1024))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def emit(path, rows, fields=None):
    rows = list(rows)
    if not rows and fields is None:
        raise ValueError(f"缺少空表字段：{path}")
    write_tsv(path, fields or list(dict.fromkeys(k for row in rows for k in row)), rows)


def indexed(rows, key):
    result = {}
    for row in rows:
        value = row[key]
        require(value not in result, f"重复主键 {key}={value}")
        result[value] = row
    return result


def report(name, content):
    target = OUT / "reports" / f"{name}.md"
    target.parent.mkdir(exist_ok=True)
    target.write_text(content.strip() + "\n", encoding="utf-8")


def verify_inputs():
    rows = list(tsv(OUT / "input_manifest.tsv"))
    for row in rows:
        path = ROOT / row["path"]
        require(path.stat().st_size == int(row["bytes"]) and sha256(path) == row["sha256"],
                f"历史输入 SHA-256 或字节数改变：{row['path']}")
    return len(rows)


def freeze():
    records = {}
    discrepancies = []

    def lock(path, role, expected="", species="", source="", assembly="", release="", official_checksum=""):
        name = relative(path)
        previous = records.get(name)
        actual = previous["sha256"] if previous else sha256(path)
        if expected and expected != actual:
            lf = ""
            if path.suffix.lower() in {".py", ".tsv", ".md", ".json", ".yaml", ".log", ".txt", ".fasta", ".fa", ""} and path.stat().st_size < 100_000_000:
                import hashlib
                lf = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            if lf == expected:
                validation = "matches_after_lf_normalization"
            else:
                discrepancies.append(dict(path=name, source=role, expected=expected, actual=actual))
                validation = "archived_digest_differs"
        else:
            validation = "exact_match" if expected else "locally_fingerprinted"
        records[name] = dict(path=name, role=role, species=species, bytes=path.stat().st_size,
                             sha256=actual, archived_sha256=expected, validation=validation,
                             source=source, assembly=assembly, release=release, official_checksum=official_checksum)

    versions = dict(python=platform.python_version(), biopython=Bio.__version__, numpy=numpy.__version__,
                    pyhmmer=pyhmmer.__version__, pyyaml=yaml.__version__,
                    blastp=version("blastp", "-version", "blastp:"), mafft=version("mafft", "--version", "v"))
    prior = B1 / "config/v03_execution_snapshot.yaml"
    snapshot = yaml.safe_load(prior.read_bytes())
    require(RULES == snapshot["rule_values"], "冻结规则与运行规则不同")
    require(all(snapshot["versions"][k] == v for k, v in versions.items()), "软件版本与原运行不同")
    memory = psutil.virtual_memory()
    disk = shutil.disk_usage(OUT)
    environment = dict(branch=git("branch", "--show-current"), commit=git("rev-parse", "HEAD"),
                       log=git("log", "-9", "--oneline").splitlines(), os=platform.platform(),
                       cpu=os.cpu_count(), memory_total=memory.total, memory_available=memory.available,
                       disk_available=disk.free, versions=versions)
    for phase in (A, A1, B1, BT):
        manifest = phase / "run_manifest.json"
        lock(manifest, phase.name)
        for path, artifact in read_json(manifest)["artifacts"].items():
            lock(ROOT / path, phase.name, artifact["sha256"])
    for path, expected in snapshot["source_sha256"].items():
        lock(ROOT / path, "v03_frozen_asset", expected)
    for row in tsv(B1 / "config/hmm_model_policy.tsv"):
        if row["path"] != "NA":
            lock(ROOT / row["path"], "v03_model", row["sha256"])
    for path in (ROOT/"README.md", ROOT/"AGENTS.md", ROOT/"config/species.yaml",
                 ROOT/"database/metadata/genome_manifest.tsv", ROOT/"database/metadata/genome_catalog.json",
                 ROOT/"database/metadata/cross_file_consistency.tsv", ROOT/"database/metadata/annotation_statistics.tsv",
                 *(ROOT / f for f in git("ls-files", "*Handoff.md").splitlines())):
        if relative(path) not in records:
            lock(path, "provenance")
    official = {(r["species_id"], r["file_type"]): r for r in tsv(ROOT/"database/metadata/genome_manifest.tsv")}
    historical = indexed(tsv(B1/"input_manifest.tsv"), "path")
    sources = catalog()
    for sid in SPECIES:
        entry = sources[sid]
        require(entry["status"] == "READY" and str(entry["database_release"]) == "63", f"{sid} 未通过 Phase 01")
        for kind in ("genome","protein","cds","cdna","gff3"):
            name = entry["files"][kind]
            row = official[sid, kind]
            require(name == row["local_path"] and row["assembly_accession"] == entry["assembly_accession"] and
                    row["database_release"] == "63" and row["validation_status"].startswith("file_verified_") and
                    historical[name]["sha256"] == row["local_sha256"], f"{sid}/{kind} 清单不符")
            lock(ROOT / name, kind, row["local_sha256"], sid, row["download_url"], row["assembly_accession"],
                 row["database_release"], row["official_checksum"])
        name = f"database/genomes/{sid}/processed/gene_transcript_protein.tsv"
        lock(ROOT / name, "phase01_mapping", historical[name]["sha256"], sid)
    # 历史快照中的 inputs.py 初始摘要与发布版不同，实际依赖验证发布清单。
    for path, expected in snapshot["script_versions"].items():
        published = read_json(B1/"run_manifest.json")["artifacts"][path]["sha256"]
        require(records[path]["sha256"] == published, f"发布代码摘要不符：{path}")
        if expected != published:
            environment.setdefault("initial_to_published_script_differences", []).append(
                dict(path=path, initial_sha256=expected, published_sha256=published))
    emit(OUT/"input_manifest.tsv", (records[k] for k in sorted(records)))
    emit(OUT/"historical_checksum_discrepancies.tsv", discrepancies, ["path","source","expected","actual"])
    require(not discrepancies, "历史清单摘要不一致，详情见历史差异表")
    snapshot_out = dict(parent_snapshot=relative(prior), parent_snapshot_sha256=sha256(prior), **snapshot)
    snapshot_out["selected_species"] = list(NEW)
    snapshot_out["reused_phase03b1"] = list(OLD_B)
    snapshot_out["reused_phase03a"] = ["Ta"]
    snapshot_out["protein_scope"] = "all_official_isoforms"
    snapshot_out["versions_verified"] = versions
    SNAPSHOT.write_text(yaml.safe_dump(snapshot_out, allow_unicode=True, sort_keys=False), encoding="utf-8")
    for name in ("expanded_positive.fasta", "v03_negative.fasta", "supplemental_negative.fasta",
                 "query_reference_metadata.tsv", "hmm_model_policy.tsv", "pfam_versions.tsv"):
        shutil.copyfile(B1/"config"/name, OUT/"config"/name)
    dump(OUT/"environment.json", environment)
    rows = list(tsv(OUT/"config/query_reference_metadata.tsv"))
    wheat = ("triticum","aegilops","hordeum","secale","wheat","barley","rye")
    require(not [r for r in rows if any(r["species"].lower().startswith(t) for t in wheat)],
            "冻结参考发现麦族来源，需核实同物种偏倚")
    report("Protocol_Snapshot_Report", f"""# Phase 03B-2 暂定规程执行快照

在 `{environment['branch']}` 的 `{environment['commit'][:12]}` 核对九次提交、八份阶段交接、v0.3 原规程、历史搜索和转录本对照。共校验 {len(records)} 个文件。运行前有 {environment['cpu']} 个逻辑 CPU、{memory.available/2**30:.1f} GiB 可用内存和 {disk.free/2**30:.1f} GiB 可用磁盘。

Td、Tu 与 Sc 采用 Phase 03B-1 完全相同的 Pfam、FAR、家族模型、参考队列和参数。冻结查询表的物种标签没有麦族来源。普通小麦复用 Phase 03A 原始证据，保留原参考队列和 Phase 03A.1 历史叠加。其查询集合及困难阴性数据库范围的差异在整合中单列。冻结的是暂定 v0.3 的执行环境。

搜索按全部官方蛋白的覆盖政策进行。Phase 03B-T 中，代表蛋白独立搜索累计遗漏 72 个已有 v0.3 接纳证据的座。代表蛋白继续用于注释和展示。正式筛查是否启用精确去重以本阶段的等价性回执为准。

[冻结快照](../config/v03_execution_snapshot.yaml) · [输入摘要和来源](../input_manifest.tsv) · [等价性试验](Dedup_Equivalence_Report.md)
""")
    print(f"锁定 {len(records)} 个历史输入，三套参考队列 {snapshot['reference_query_counts']}", flush=True)


def run_search(proteins, folder, mode):
    """调用原搜索函数，只有搜索完整且输入指纹相同时才复用结果。"""
    import hashlib
    signature = hashlib.sha256()
    for pid, seq in proteins.items():
        signature.update(f">{pid}\n{seq}\n".encode("ascii"))
    digest = signature.hexdigest()
    path = folder / "search_status.json"
    snapshot = sha256(SNAPSHOT)
    if path.is_file():
        old = read_json(path)
        if (old.get("status"), old.get("snapshot_sha256"), old.get("target_fasta_sha256"), old.get("mode")) == (
                "complete", snapshot, digest, mode) and all((folder/p).is_file() and sha256(folder/p) == d
                for p,d in old["evidence_sha256"].items()):
            return old
    folder.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    receipt = dict(status="searching", started_at=timestamp(), mode=mode, snapshot_sha256=snapshot,
                   target_fasta_sha256=digest, target_proteins=len(proteins),
                   blast_target_residues=sum(len(s.rstrip("*")) for s in proteins.values()),
                   hmm_target_residues=sum(len(s.rstrip("*")) for s in proteins.values()), targets_failed=0,
                   threads_per_engine=RULES["threads"])
    dump(path, receipt)
    def timed(function, *args):
        tick = time.perf_counter()
        function(*args)
        return round(time.perf_counter()-tick, 3)
    with ThreadPoolExecutor(max_workers=2) as pool:
        hmm = pool.submit(timed, hmm_search, proteins, folder, list(tsv(OUT/"config/hmm_model_policy.tsv")))
        blast = pool.submit(timed, blast_search, proteins, folder)
        receipt.update(hmm_elapsed_seconds=hmm.result(), blast_elapsed_seconds=blast.result())
    evidence = [p for p in folder.rglob("*.tsv") if p.is_file()]
    for cohort in COHORTS:
        actual = {h[0] for h,_ in fasta_records(folder/cohort/"proteome.fasta")}
        require(actual == proteins.keys(), f"BLAST 目标 FASTA 集合改变：{cohort}")
    receipt.update(status="complete", finished_at=timestamp(), elapsed_seconds=round(time.perf_counter()-start, 3),
                   evidence_sha256={p.relative_to(folder).as_posix():sha256(p) for p in sorted(evidence)},
                   blast_commands=read_json(folder/"blast_commands.json"))
    dump(path, receipt)
    return receipt


def classify(sid, output_root, run_root, proteins, relations, qc, coords=None):
    source = run_root/sid/"search_status.json"
    require(read_json(source)["snapshot_sha256"] in {sha256(SNAPSHOT), sha256(B1/"config/v03_execution_snapshot.yaml")},
            f"{sid} 搜索状态与快照不符")
    saved = classifier.sha256
    def accepted_snapshot(path):
        # 旧分类器核对的是 B1 快照名。原始散列保存在新运行的回执中。
        return read_json(source)["snapshot_sha256"] if path == output_root/"config/v03_execution_snapshot.yaml" else saved(path)
    bindings = dict(OUT=output_root, RUN=run_root, read_species=lambda _: (proteins, relations, qc),
                    sha256=accepted_snapshot)
    if coords is not None:
        bindings["coord_audit"] = lambda *_: coords
    with patch.multiple(classifier, **bindings):
        classifier.classify_species(sid)
    return output_root/"results"/sid


def preflight(reuse_inventory=False):
    entries = catalog()
    # 普通小麦的代表也从注释独立选出，供整合沿用。
    if not reuse_inventory:
        transcript_inventory({sid:entries[sid]["files"] for sid in ("Ta", *NEW)}, OUT, historical=True)
    inventories = indexed(tsv(OUT/"inventory/transcript_inventory.tsv"), "species")
    dedup = indexed(tsv(OUT/"inventory/dedup_summary.tsv"), "species")
    max_loci = []
    stats = []
    for sid in ("Ta", *NEW):
        r = inventories[sid]
        entry = entries[sid]
        require(not any(int(r[k]) for k in ("orphan_proteins","cds_link_conflicts","cds_unlinked",
                    "phase01_only_protein_links","phase01_relationship_difference","duplicate_protein_ids")),
                f"{sid} FASTA 与注释的 ID 存在差异，需先审计")
        maxima = [g for g in r["max_protein_gene_ids"].split(";") if g]
        max_loci.extend(dict(species=sid,gene_id=g,protein_isoforms=r["coding_genes_proteins_max"]) for g in maxima)
        stats.append(dict(species=sid, scientific_name=entry["scientific_name"], cultivar=entry["cultivar"],
                          assembly_accession=entry["assembly_accession"], assembly_name=entry["assembly_name"],
                          annotation_version=entry["annotation_version"], release=entry["database_release"], **entry["files"],
                          **{k:v for k,v in r.items() if k not in {"species","max_protein_gene_ids"}},
                          loci_at_max_isoform_count=len(maxima),**{k:v for k,v in dedup[sid].items() if k!="species"}))
    emit(OUT/"inventory/max_isoform_loci.tsv",max_loci)
    emit(OUT/"species_inventory.tsv", stats)
    details = "\n".join(f"| {r['species']} | {r['cultivar']} | {r['assembly_accession']} | {r['annotation_version']} | "
                         f"{r['protein_ids']} | {r['coding_genes']} | {r['gff_transcripts']} | {r['unique_sequences']} |" for r in stats)
    report("Species_Input_QC_Report", f"""# 物种输入与转录本质控

沿用 Phase 01 的 Ensembl Plants 63 组装和注释。基因组、蛋白、CDS、cDNA、GFF3 和 ID 映射均与历史摘要对账。通过 Phase 03B-T 相同的 CDS、完整性和 Canonical 规则重建代表转录本。普通小麦同时补做注释层的代表选择。

| 物种 | 参考材料 | 组装 | 注释 | 官方蛋白 | 编码座 | 转录本 | 唯一蛋白 |
|---|---|---|---|---:|---:|---:|---:|
{details}

[物种与统计表](../species_inventory.tsv) · [转录本分布](../inventory/isoform_count_distribution.tsv) · [翻译记录](../inventory/translation_consistency.tsv) · [代表转录本](../representative/representative_transcripts.tsv) · [精确去重映射](../inventory/protein_sequence_dedup.tsv)
""")


def screen():
    policy = read_json(OUT/"benchmark/production_decision.json")
    require(policy["production_mode"] == "all_official_isoforms", "当前执行器只运行已决定的全异构体模式")
    inventory = indexed(tsv(OUT/"species_inventory.tsv"), "species")
    receipts = []
    for sid in NEW:
        proteins, relations, qc = read_species(sid)
        r = inventory[sid]
        require(len(proteins) == int(r["protein_ids"]), f"{sid} 预检蛋白数不符")
        receipt = run_search(proteins, RUN/sid, policy["production_mode"])
        classify(sid, OUT, RUN, proteins, relations, qc)
        receipts.append(dict(species=sid, official_proteins=len(proteins), searched_proteins=receipt["target_proteins"],
                             unique_sequences=r["unique_sequences"], dedup_mapping_proteins=len(proteins),
                             unsearched=0, unparseable=0, command_receipt=relative(RUN/sid/"search_status.json"),
                             target_fasta_sha256=receipt["target_fasta_sha256"]))
    emit(OUT/"search_coverage.tsv", receipts)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("freeze", "preflight", "screen", "verify-inputs"))
    parser.add_argument("--reuse-inventory",action="store_true")
    args = parser.parse_args()
    if args.command=="preflight":
        preflight(args.reuse_inventory)
    else:
        {"freeze":freeze,"screen":screen,"verify-inputs":verify_inputs}[args.command]()
