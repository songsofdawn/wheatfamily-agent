"""对每个代表物种的全部官方蛋白执行同一轮原始搜索。"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import json
import time

from inputs import (OUT, ROOT, RUN, RULES, dump, fasta, need, pfam, rel, read_snapshot, read_species,
                    sha256, table)
from families.run_blast_search import run_blast
from families.run_hmm_search import digital, load_models, run_hmm
from phase02b_benchmark import sensitivity
from screen import auxiliary


def timestamp():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def hmm_search(proteins, folder, policy):
    sequences = {pid: seq.rstrip("*").replace("*","X") for pid,seq in proteins.items()}
    targets = digital(sequences)
    need(len(targets) == len(proteins), "PyHMMER 目标数量不符")
    pf = pfam()
    profiles = list(load_models(ROOT / r["path"] for r in pf.values()))
    threads, evalue = RULES["threads"], RULES["hmm_reporting_evalue"]
    run_hmm(profiles, targets, folder, "multi", threads, evalue, gathering=True)
    sensitivity([m for m in profiles if pf[m.accession.split(".")[0]]["role"]!="confounder"], targets, folder)
    run_hmm(auxiliary(), targets, folder, "far", threads, evalue, gathering=True)
    for label, stage in (("family","phase02b_rebuilt"),("old_hmm","phase02_rebuilt")):
        active = [r for r in policy if r["origin"] == stage and r["path"] != "NA"]
        limits = {r["model"]:(float(r["sequence_cutoff"]),float(r["domain_cutoff"])) for r in active
                  if r["sequence_cutoff"]!="NA" and r["domain_cutoff"]!="NA"}
        run_hmm(load_models(ROOT / r["path"] for r in active), targets, folder, label, threads, evalue, thresholds=limits)


def blast_search(proteins, folder):
    targets = {pid: seq.rstrip("*") for pid, seq in proteins.items()}
    command_log = {}
    for cohort in ("expanded_positive","v03_negative","supplemental_negative"):
        path = folder / cohort
        path.mkdir(exist_ok=True)
        queries = dict(fasta(OUT / "config" / f"{cohort}.fasta"))
        _, command_log[cohort] = run_blast(ROOT, targets, queries, path, RULES)
    dump(folder / "blast_commands.json", command_log)


def search_species(sid, snap, policy):
    folder = RUN / sid
    folder.mkdir(exist_ok=True)
    clock = time.perf_counter()
    receipt = {"species":sid,"started_at":timestamp(),"status":"reading_full_input"}
    dump(folder / "search_status.json", receipt)
    proteins, _, qc = read_species(sid)
    receipt.update(status="searching", target_proteins=len(proteins))
    dump(folder / "search_status.json", receipt)
    print(f"{sid} 开始对 {len(proteins):,} 条官方蛋白执行全量搜索", flush=True)
    def timed(runner, *args):
        started = time.perf_counter()
        runner(*args)
        return round(time.perf_counter()-started,3)
    with ThreadPoolExecutor(max_workers=2) as pool:
        hmm = pool.submit(timed,hmm_search,proteins,folder,policy)
        blast = pool.submit(timed,blast_search,proteins,folder)
        receipt["hmm_elapsed_seconds"] = hmm.result()
        receipt["blast_elapsed_seconds"] = blast.result()
    receipt.update(status="complete", finished_at=timestamp(), elapsed_seconds=round(time.perf_counter()-clock,3),
                   input_qc=qc, snapshot_sha256=sha256(OUT/"config/v03_execution_snapshot.yaml"),
                   execution_script_sha256=sha256(OUT/"screen_species.py"),
                   threads_per_engine=RULES["threads"], cohort_counts=snap["reference_query_counts"])
    dump(folder / "search_status.json", receipt)
    print(f"{sid} 全量搜索完成，用时 {receipt['elapsed_seconds']} 秒", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--species", nargs="+")
    options = parser.parse_args()
    snap = read_snapshot()
    selected = options.species or snap["selected_species"]
    need(set(selected) <= set(snap["selected_species"]), "搜索对象超出已冻结的代表物种")
    need(snap["rule_values"] == RULES, "运行规则和冻结参数不同")
    for path, expected in snap["source_sha256"].items():
        need(sha256(ROOT/path) == expected, f"冻结文件发生变化：{path}")
    policy = list(table(OUT/"config/hmm_model_policy.tsv"))
    for row in policy:
        if row["path"] != "NA":
            need(sha256(ROOT/row["path"]) == row["sha256"], f"模型 SHA-256 不符：{row['path']}")
    for sid in selected:
        search_species(sid,snap,policy)


if __name__ == "__main__":
    main()
