import logging
import os
import subprocess
import sys

from build_genome_catalog import render
from common import CORE, MANIFEST, all_species, configure, parser, read_tsv
from discover_genome_sources import discover
from download_genomes import VALIDATED, run


def usable(row):
    return row["download_url"].startswith("https://") and row["local_path"] != "NA" and row["download_status"] != "unreachable"


def stage(root, settings, selected, kinds):
    entries = {(row["species_id"], row["file_type"]): row for row in read_tsv(root / MANIFEST)}
    needed = {sid: config for sid, config in selected.items()
              if any((sid, kind) not in entries or not usable(entries[sid, kind]) for kind in kinds)}
    if needed:
        discover(root, settings, needed, kinds)
    return run(root, settings, selected, kinds)


def invoke(root, script, *options):
    executable = root / "scripts" / f"{script}.py"
    return subprocess.run([sys.executable, str(executable), "--root", str(root), *options], check=False).returncode


def ready_files(root, sid, kinds):
    return set(kinds) <= {row["file_type"] for row in read_tsv(root / MANIFEST)
                         if row["species_id"] == sid and row["validation_status"] in VALIDATED
                         and (root / row["local_path"]).is_file()}


def qc_recorded(root, table, sid, status):
    return any(row["species_id"] == sid and row["status"] == status
               for row in read_tsv(root / f"database/metadata/{table}.tsv"))


def pipeline(root, settings, selected):
    configured = all_species(root)
    settings = settings | {"wait_for_active_downloads": True}
    annotations = [kind for kind in CORE if kind != "genome"]
    try:
        if "At" in selected:
            stage(root, settings, {"At": selected["At"]}, list(CORE))
            if ready_files(root, "At", CORE) and not qc_recorded(root, "cross_file_consistency", "At", "passed"):
                invoke(root, "validate_genomes", "--species", "At")
        if "Ta" in selected:
            stage(root, settings, {"Ta": selected["Ta"]}, annotations)
            if ready_files(root, "Ta", annotations) and not qc_recorded(root, "annotation_pilot", "Ta", "annotation_checked"):
                invoke(root, "validate_genomes", "--annotation-only", "--species", "Ta")
        render(root, configured)
        remaining = {sid: value for sid, value in selected.items() if sid not in {"At", "Ta"}}
        if remaining:
            stage(root, settings, remaining, annotations)
            render(root, configured)
        large = {sid: selected[sid] for sid in selected if sid != "At"}
        if large:
            stage(root, settings, large, ["genome"])
            render(root, configured)
        untested = [sid for sid in selected if sid != "At" and not qc_recorded(root, "cross_file_consistency", sid, "passed")]
        if untested:
            invoke(root, "validate_genomes", "--species", *untested)
        stage(root, settings, selected, ["ncrna"])
    finally:
        catalog = render(root, configured)
    return int(any(catalog["species"][sid]["status"] != "READY" for sid in selected))


def main():
    command = parser("运行 Phase 01 数据发现、下载、验证与报告")
    command.add_argument("mode", choices=("discover", "dry-run", "download", "resume", "validate", "report"))
    command.add_argument("--parallel", type=int, help="仅为本次运行覆盖配置中的并行任务数")
    args = command.parse_args()
    root, settings, selected = configure(args)
    if args.parallel is not None:
        if args.parallel < 1:
            command.error("并行任务数必须为正整数")
        settings["parallel_downloads"] = args.parallel
    species = all_species(root)
    mode = args.mode
    if mode == "report":
        render(root, species)
        return 0
    with (root / "logs/phase01.lock").open("a+b") as lock:
        lock.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            logging.error("当前项目已有 Phase 01 任务在运行")
            return 1
        if mode == "discover":
            entries = discover(root, settings, selected, list(CORE))
            render(root, species)
            available = {(row["species_id"], row["file_type"]) for row in entries if usable(row)}
            return int(any((sid, kind) not in available for sid in selected for kind in CORE))
        if mode == "dry-run":
            return run(root, settings, selected, list(CORE), dry_run=True)
        if mode == "validate":
            status = invoke(root, "validate_genomes", "--species", *selected)
            render(root, species)
            return status
        return pipeline(root, settings, selected)


if __name__ == "__main__":
    raise SystemExit(main())
