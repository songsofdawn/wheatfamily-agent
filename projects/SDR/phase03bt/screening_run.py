"""以原 v0.3 实现重放历史证据，并独立搜索代表蛋白。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import partial
from pathlib import Path
import shutil
import subprocess
import sys
import time
from unittest.mock import patch

import psutil

from audit import BASE, COHORTS, HMM_TABLES, OUT, ROOT, SPECIES, dump, read_json, relative, sha256, tsv, verify, write_tsv

sys.path.insert(0, str(BASE))
from inputs import RULES, need, read_snapshot, read_species, version
import classify_species as classifier
from screen_species import blast_search, hmm_search, timestamp


SCREEN = OUT / "screening"
WORK = SCREEN / "v03"
NAMES = {"Aet": "aegilops_tauschii", "Tdic": "triticum_dicoccoides", "Hv": "hordeum_vulgare"}


def rep_ids(sid):
    return {r["protein_id"] for r in tsv(OUT / "representative/representative_transcripts.tsv")
            if r["species"] == sid and r["protein_id"]}


def representatives(sid, ids):
    from validate_genomes import fasta_records

    path = OUT / "representative/representative_proteins.fasta"
    records = {name[0].split("|", 1)[1]: sequence.decode() for name, sequence in fasta_records(path)
               if name[0].startswith(sid + "|")}
    need(records.keys() == ids, f"{sid} 代表蛋白 FASTA 与选择表不一致")
    return records


def search_worker(sid, folder):
    started_at = timestamp()
    clock = time.perf_counter()
    proteins = representatives(sid, rep_ids(sid))
    folder.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        hmm = pool.submit(hmm_search, proteins, folder, list(tsv(BASE / "config/hmm_model_policy.tsv")))
        blast = pool.submit(blast_search, proteins, folder)
        hmm.result()
        blast.result()
    dump(folder / "search_status.json", dict(species=sid, status="complete", target_proteins=len(proteins),
         started_at=started_at, finished_at=timestamp(), elapsed_seconds=round(time.perf_counter()-clock, 3),
         snapshot_sha256=sha256(BASE / "config/v03_execution_snapshot.yaml")))


def measured_search(sid, folder):
    command = [sys.executable, "-B", "-X", "utf8", relative(Path(__file__)), "--search-worker", sid, relative(folder)]
    folder.mkdir(parents=True, exist_ok=True)
    peak = 0
    with (folder / "search.log").open("wb") as logs:
        process = subprocess.Popen(command, cwd=ROOT, stdout=logs, stderr=subprocess.STDOUT)
        parent = psutil.Process(process.pid)
        while process.poll() is None:
            try:
                tasks = [parent, *parent.children(recursive=True)]
            except psutil.NoSuchProcess:
                break
            rss = 0
            for task in tasks:
                try:
                    rss += task.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue
            peak = max(peak, rss)
            time.sleep(.10)
        if process.wait():
            raise RuntimeError(f"{sid} 代表蛋白搜索失败：{relative(folder / 'search.log')}")
    path = folder / "search_status.json"
    receipt = read_json(path) | dict(command=command[1:], python=Path(sys.executable).name, sampled_peak_tree_rss_bytes=peak,
                                     memory_sampling_seconds=0.1)
    dump(path, receipt)
    print(f"{sid} 代表蛋白实际搜索 {receipt['target_proteins']:,} 条，用时 {receipt['elapsed_seconds']} 秒", flush=True)


def historical_projection(sid, ids, folder):
    historical = BASE / "runs" / sid
    for name, id_field in [*((f"{x}.tsv", "protein_id") for x in HMM_TABLES),
                           *((f"{x}/blast.tsv", "protein_id") for x in COHORTS)]:
        path = historical / name
        with path.open(encoding="utf-8-sig", newline="") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            write_tsv(folder / name, rows.fieldnames, (r for r in rows if r[id_field] in ids))
    dump(folder / "search_status.json", dict(status="complete", historical_projection=True,
         target_proteins=len(ids), snapshot_sha256=sha256(BASE / "config/v03_execution_snapshot.yaml")))


def restore_tree(sid, root, project, scope, members, *args):
    """重放原 v0.3 局部树回执，保留历史评估预算及原始阈值。"""
    historical = BASE / "runs" / sid / "local_trees/tree_assessments.tsv"
    rows = []
    for row in tsv(historical):
        record = members.get(row["protein_id"])
        if record is None:
            continue
        category, support = row["candidate_family"], float(row["support"])
        agrees = (category != "NA" and support >= RULES["phylogeny_min_support"]
                  and record["family"] in ("NA", category) and record["competing_pfam"] == "NA")
        changed = agrees and not record["improved_combined"] and (record["broad_pfam"] != "NA" or record["core_pfam"] != "NA")
        need(str(agrees) == row["supported"] and str(changed) == row["membership_changed"],
             f"{sid} 历史局部树判定无法重放：{row['protein_id']}")
        record.update(phylogeny_family=category, phylogeny_support=support,
                      phylogeny_status="supported" if agrees else "unresolved_or_conflicting",
                      phylogeny_membership="probable" if changed else record["status"],
                      improved_phylogeny=record["improved_combined"] or changed)
        rows.append(row | {"membership_changed": changed})
    return rows


def compare_replay(sid, result):
    keys = ("gene_id", "identity_status", "family_call", "representative_protein", "hit_isoforms", "admitted_isoforms")
    signature = lambda path: {tuple(r[k] for k in keys) for r in tsv(path / "final_classification.tsv")}
    need(signature(result) == signature(BASE / "results" / sid), f"{sid} 策略 A 历史基因座重放不一致")
    keys = ("protein_id", "gene_id", "transcript_id", "direct_candidate", "identity_status", "family_call",
            "tree_membership_upgrade", "pfam_evidence", "hmm_evidence", "far_evidence", "best_sdr_query_id")
    signature = lambda path: {tuple(r[k] for k in keys) for r in tsv(path / "isoform_evidence.tsv")}
    need(signature(result) == signature(BASE / "results" / sid), f"{sid} 策略 A 历史异构体重放不一致")


def main():
    verify()
    snap = read_snapshot()
    need(snap["rule_values"] == RULES, "现行规则与冻结记录不一致")
    need(list(SPECIES) == snap["selected_species"], "搜索物种与冻结名单不符")
    need(snap["versions"]["blastp"] == version("blastp", "-version", "blastp:"), "BLASTP 版本与冻结记录不符")
    need(snap["versions"]["mafft"] == version("mafft", "--version", "v"), "MAFFT 版本与冻结记录不符")
    import pyhmmer
    need(snap["versions"]["pyhmmer"] == pyhmmer.__version__, "PyHMMER 版本与冻结记录不符")
    WORK.mkdir(parents=True, exist_ok=True)
    shutil.copytree(BASE / "config", WORK / "config", dirs_exist_ok=True)
    panel = SCREEN / "phase02c/benchmark/hard_negative_panel.tsv"
    panel.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(BASE.parent / "phase02c/benchmark/hard_negative_panel.tsv", panel)
    # 先完成单物种独立搜索，避免历史重放的解析和内存干扰其时间测量。
    for sid in SPECIES:
        measured_search(sid, SCREEN / NAMES[sid] / "strategy_b_search")
    for sid in SPECIES:
        species = SCREEN / NAMES[sid]
        ids = rep_ids(sid)
        proteins, relations, qc = read_species(sid)
        need(ids <= relations.keys(), f"{sid} 代表蛋白不在官方关系表")
        coords, gff_qc = classifier.coord_audit(sid, relations)
        projection_root = species / "historical_projection_search"
        historical_projection(sid, ids, projection_root / sid)
        for label, run_root in (("strategy_a_replay", BASE / "runs"),
                                ("historical_projection", projection_root),
                                ("strategy_b", WORK / "runs")):
            full = label == "strategy_a_replay"
            active_proteins = proteins if full else {p: s for p, s in proteins.items() if p in ids}
            active_relations = relations if full else {p: r for p, r in relations.items() if p in ids}
            active_qc = qc if full else dict(species=sid, official_isoforms=len(active_proteins), protein_coding_loci=len(ids))
            if label == "strategy_b":
                # 分类器用固定的 OUT/runs/<species> 接口，归档搜索结果保存在物种目录。
                target = run_root / sid
                target.mkdir(parents=True, exist_ok=True)
                for path in (species / "strategy_b_search").rglob("*"):
                    if path.name.endswith(".tsv") or path.name == "search_status.json":
                        dest = target / path.relative_to(species / "strategy_b_search")
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(path, dest)
            tree = classifier.apply_phylogeny if label == "strategy_b" else partial(restore_tree, sid)
            with patch.multiple(classifier, OUT=WORK, RUN=run_root, apply_phylogeny=tree,
                                read_species=lambda _: (active_proteins, active_relations, active_qc),
                                coord_audit=lambda *_: (coords, gff_qc | {"checked_protein_gff_mappings": len(active_relations)})):
                classifier.classify_species(sid)
            result = species / label
            shutil.copytree(WORK / "results" / sid, result, dirs_exist_ok=True)
            if full:
                compare_replay(sid, result)
        dump(species / "replay_receipt.json", dict(historical_locus_and_isoform_replay_agrees=True,
             biological_snapshot_sha256=sha256(OUT / "config/v03_execution_snapshot.yaml"), rules=RULES,
             historical_search_reused=True))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--search-worker", nargs=2)
    args = parser.parse_args()
    if args.search_worker:
        sid, folder = args.search_worker
        search_worker(sid, ROOT / folder)
    else:
        main()
