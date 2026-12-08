"""物种留出基准测试与逐基因比较。"""

from collections import Counter
from contextlib import contextmanager
import json
import logging
import os
from pathlib import Path
import subprocess
from threading import Event, Thread
import time

import psutil
import pyhmmer

from common import atomic_bytes, json_bytes, read_tsv, write_tsv
from .build_reference_catalog import sha256_bytes, write_fasta
from .classify_candidates import FIELDS, METHODS, STATUS_ORDER, classify, group, unique_family
from .fetch_references import timestamp
from .inputs import BENCHMARK_SPECIES, annotation, fasta, mapping_path, sha256
from .rebuild_models import rebuild
from .run_blast_search import executable, run_blast
from .run_hmm_search import digital, load_models, run_hmm
from .select_representatives import representatives


UNIQUE = {"sequence_exact", "protein_id_exact", "gene_cross_reference"}
SUMMARY_FIELDS = """species run_id method proteins transcripts genes high_confidence_genes probable_genes
ambiguous_genes rejected_genes historical_hits historical_mapped historical_unresolved positive_hits positive_total
positive_recall negative_hits negative_total negative_error_rate ambiguous_history_hits ambiguous_history_mapped
family_correct family_assigned family_eligible family_accuracy elapsed_seconds cpu_threads peak_rss_mib""".split()
DISCREPANCY_FIELDS = """species run_id record_id historical_gene historical_protein family current_gene_ids
current_protein_ids mapping_status evidence difference status current_states current_family methods
current_gene_isoforms""".split()


@contextmanager
def profile():
    process = psutil.Process()
    stop = Event()
    result = {}
    peak = 0

    def sample():
        nonlocal peak
        while True:
            total = 0
            for child in [process, *process.children(recursive=True)]:
                try:
                    total += child.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue
            peak = max(peak, total)
            if stop.wait(0.1):
                break

    watcher = Thread(target=sample, daemon=True)
    started = time.perf_counter()
    watcher.start()
    try:
        yield result
    finally:
        result.update(elapsed_seconds=round(time.perf_counter() - started, 4), peak_rss_mib=round(peak / 2**20, 2))
        stop.set()
        watcher.join()


def version(root, program):
    path = executable(root, program)
    flag = "--version" if program == "mafft" else "-version"
    result = subprocess.run([str(path), flag], capture_output=True, check=True, timeout=25)
    lines = (result.stdout + result.stderr).decode(errors="replace").splitlines()
    return next(line.strip() for line in lines if line.startswith(("v7.", f"{program}:")))


def comparable(rows):
    return [r for r in rows if r["mapping_status"] in UNIQUE]


def checkpoint(directory, route, outputs, task):
    path = directory / f"{route}.checkpoint.json"
    if path.is_file():
        saved = json.loads(path.read_bytes())
        if all(file.is_file() and sha256(file) == expected
               for name, expected in saved["hashes"].items() for file in [directory / name]):
            logging.info("复用基准步骤 %s", route)
            return saved["result"], saved["timing"]
    with profile() as timing:
        result = task()
    files = {file.relative_to(directory).as_posix(): sha256(file) for file in outputs() if file.is_file()}
    atomic_bytes(path, json_bytes(dict(result=result, timing=timing, hashes=files)))
    return result, timing


def method_summary(species, run_name, candidates, mapping, timings, threads):
    cohorts = group([r for r in mapping if r["species"] == species], "cohort")
    all_by_gene = group(candidates, "gene_id")
    statuses = Counter(max((r["confidence"] for r in rows), key=STATUS_ORDER.get)
                       for rows in all_by_gene.values())
    hist = comparable(cohorts["historical"])
    ambiguous = comparable(cohorts["ambiguous"])
    controls = {c: {r["current_gene_ids"] for r in cohorts[c] if r["mapping_status"] == "sequence_exact"}
                for c in ("positive", "negative")}
    for method in METHODS:
        selected = [row for row in candidates if row[method]]
        groups = group(selected, "gene_id")
        gene_ids = set(groups)
        family_field = {"family_hmm": "family_hmm_prediction", "blastp": "blast_family_prediction",
                        "combined": "family"}.get(method)
        eligible = [r for r in hist if r["family"] != "Unclassified"]
        predictions = [] if family_field is None else [(
            r["family"], unique_family(row[family_field] for row in groups.get(r["current_gene_ids"], [])))
            for r in eligible]
        positive, negative = (len(gene_ids & controls[state]) for state in ("positive", "negative"))
        assigned = sum(predicted != "NA" for _, predicted in predictions)
        correct = sum(gold == predicted for gold, predicted in predictions)
        valid = method != "family_hmm" or timings["family_hmm"]["active"]
        metrics = dict(
            species=species, run_id=run_name, method=method, proteins=len({r["protein_id"] for r in selected}),
            transcripts=len({r["transcript_id"] for r in selected} - {"NA"}), genes=len(gene_ids - {"NA"}),
            historical_hits=sum(r["current_gene_ids"] in gene_ids for r in hist), historical_mapped=len(hist),
            historical_unresolved=len(cohorts["historical"]) - len(hist), positive_hits=positive,
            positive_total=len(controls["positive"]), positive_recall=positive / len(controls["positive"])
            if controls["positive"] else "NA", negative_hits=negative, negative_total=len(controls["negative"]),
            negative_error_rate=negative / len(controls["negative"]) if controls["negative"] else "NA",
            ambiguous_history_hits=sum(r["current_gene_ids"] in gene_ids for r in ambiguous),
            ambiguous_history_mapped=len(ambiguous), family_correct=correct if family_field else "NA",
            family_assigned=assigned if family_field else "NA", family_eligible=len(eligible) if family_field else "NA",
            family_accuracy=correct / assigned if assigned else "NA", cpu_threads=threads)
        metrics.update({key: timings[method].get(key, "NA") for key in ("elapsed_seconds", "peak_rss_mib")})
        if method == "combined":
            metrics.update({state + "_genes": statuses[state] for state in STATUS_ORDER})
        if not valid:
            for key in ("proteins", "transcripts", "genes", "historical_hits", "positive_hits", "positive_recall",
                        "negative_hits", "negative_error_rate", "ambiguous_history_hits",
                        "family_correct", "family_assigned", "family_accuracy"):
                metrics[key] = "NA"
        yield metrics


def discrepancies(species, run_name, candidates, mapping, annotation_rows):
    historical = [r for r in mapping if r["species"] == species and r["cohort"] == "historical"]
    by_gene = group(candidates, "gene_id")
    known = {gene for row in historical for gene in row["current_gene_ids"].split(",") if gene != "NA"}
    isoforms = Counter(relation["gene_id"] for group_rows in annotation_rows.values() for relation in group_rows)
    for row in historical:
        identifier = row["current_gene_ids"]
        matched = by_gene.get(identifier, [])
        methods = [method for method in METHODS if any(r[method] for r in matched)]
        if row["mapping_status"] not in UNIQUE:
            difference = "mapping_unresolved"
        elif "combined" in methods:
            difference = "recovered"
        elif methods:
            difference = "method_or_threshold_difference"
        elif matched:
            difference = "below_threshold_or_conflicting"
        else:
            difference = "mapped_no_reported_evidence"
        yield row | dict(run_id=run_name, difference=difference, current_gene_isoforms=isoforms.get(identifier, "NA"),
                         current_family=unique_family(r["family"] for r in matched),
                         current_states=",".join(sorted({r["confidence"] for r in matched})) or "NA",
                         methods=",".join(methods) or "NA")
    for identifier, rows in sorted(by_gene.items()):
        if identifier not in known and any(r["combined"] for r in rows):
            yield dict(species=species, run_id=run_name, current_gene_ids=identifier,
                       current_protein_ids=",".join(sorted({r["protein_id"] for r in rows})),
                       current_gene_isoforms=isoforms[identifier], difference="no_link_to_2012_inventory",
                       current_family=unique_family(r["family"] for r in rows),
                       current_states=",".join(sorted({r["confidence"] for r in rows})), methods="combined")


def run_benchmark(root, project, entries, species, rules):
    if species not in BENCHMARK_SPECIES:
        raise ValueError("正式方法基准仅允许 At 和 Os")
    source = next(key for key in BENCHMARK_SPECIES if key != species)
    metadata = project / "reference/metadata"
    pfam_registry = metadata / "sdr_model_registry.tsv"
    mapping_file = metadata / "sdr_reference_gene_mapping.tsv"
    control_file = metadata / "sdr_reference_metadata.tsv"
    positive_file = project / "reference/proteins/sdr_reference_proteins.fasta"
    pfam_meta = {r["accession"]: r for r in read_tsv(pfam_registry) if r["role"] in {"core", "broad", "confounder"}}
    baseline = rules["pfam_baseline"]
    pfam_paths = [root / r["path"] for r in pfam_meta.values()]
    for row in pfam_meta.values():
        if sha256(root / row["path"]) != row["local_sha256"]:
            raise ValueError(f"模型与注册表哈希不符：{row['accession']}")
    target_path = root / entries[species]["files"]["protein"]
    source_path = root / entries[source]["files"]["protein"]
    target_mapping = mapping_path(root, species)
    config_paths = [pfam_registry, mapping_file, control_file, positive_file, *pfam_paths]
    hashes = {p.relative_to(root).as_posix(): sha256(p)
              for p in (target_path, source_path, target_mapping, *config_paths)}
    software = dict(pyhmmer=pyhmmer.__version__, mafft=version(root, "mafft"), blastp=version(root, "blastp"))
    code_hashes = {p.name: sha256(p) for p in sorted(Path(__file__).parent.glob("*.py"))}
    provenance = dict(species=species, training_species=source, annotation_release=63, hashes=hashes,
                      rules=rules, software=software, code_sha256=code_hashes)
    run_name = sha256_bytes(json_bytes(provenance))[:16]
    directory = project / "benchmark" / species / "runs" / run_name
    directory.mkdir(parents=True, exist_ok=True)
    pointer = project / "benchmark" / species / "latest.json"
    if (directory / "completed.json").is_file():
        completed = json.loads((directory / "completed.json").read_bytes())
        if all(sha256(directory / path) == digest for path, digest in completed["output_hashes"].items()):
            atomic_bytes(pointer, json_bytes(completed))
            logging.info("%s 复用已校验运行 %s", species, run_name)
            return
        raise ValueError(f"基准缓存哈希不符：{species} {run_name}")
    logging.info("%s 开始基准 %s，使用 %d 个线程", species, run_name, rules["threads"])
    sequences = dict(fasta(target_path))
    training = dict(fasta(source_path))
    annotations = annotation(target_mapping)
    if sequences.keys() != annotations.keys():
        raise ValueError("蛋白组与 ID 映射集合不一致")
    targets = digital(sequences)
    mapping = read_tsv(mapping_file)
    control = {r["accession"]: r for r in read_tsv(control_file)}
    target_seqs = set(sequences.values())
    queries = {qid: seq for qid, seq in fasta(positive_file)
               if control[qid]["species"] != species and seq not in target_seqs}
    timings = {}
    for route, paths in (("PF00106", [root / pfam_meta[baseline]["path"]]), ("multi_pfam", pfam_paths)):
        hits, timings[route] = checkpoint(
            directory, route, lambda: directory.glob(f"{route}*.tsv"),
            lambda: run_hmm(load_models(paths), targets, directory, route, rules["threads"],
                            rules["hmm_reporting_evalue"], gathering=True))
        if route == "PF00106":
            single = hits
        else:
            multi = hits
    def train():
        _, cutoffs, registry = rebuild(root, directory / "rebuilt", mapping, source, species,
                                       training, sequences, rules)
        return cutoffs, registry

    (thresholds, registry), timings["family_training"] = checkpoint(
        directory, "family_training", lambda: (directory / "rebuilt").glob("*"), train)
    models = load_models(root / r["path"] for r in registry if "path" in r)
    family, timings["family_hmm"] = checkpoint(
        directory, "family_hmm", lambda: directory.glob("family_hmm*.tsv"),
        lambda: run_hmm(models, targets, directory, "family_hmm", rules["threads"],
                        rules["hmm_reporting_evalue"], thresholds=thresholds))
    timings["family_hmm"]["active"] = bool(thresholds)
    (blast, commands), timings["blastp"] = checkpoint(
        directory, "blastp", lambda: (p for p in directory.iterdir()
                                      if p.stem.startswith(("blast", "protein_db", "makeblastdb", "proteome"))),
        lambda: run_blast(root, sequences, queries, directory, rules))
    with profile() as timings["combined"]:
        candidates = classify(sequences, annotations, single, multi, family, blast, pfam_meta,
                              {r["model"]: r["family"] for r in registry},
                              {qid: control[qid]["family"] for qid in queries}, rules)
        reps = representatives(candidates, rules)
        published = [r for r in reps if r["combined"]]
        write_tsv(directory / f"sdr_benchmark_{species}.tsv", FIELDS, candidates)
        write_tsv(directory / "representatives.tsv", FIELDS + ["candidate_isoforms", "selection_reason"], reps)
        write_fasta(directory / "representative_proteins.fasta", [
            (r["protein_id"], sequences[r["protein_id"]]) for r in published])
    write_tsv(directory / "method_comparison.tsv", SUMMARY_FIELDS,
              method_summary(species, run_name, candidates, mapping, timings, rules["threads"]))
    write_tsv(directory / "benchmark_discrepancies.tsv", DISCREPANCY_FIELDS,
              discrepancies(species, run_name, candidates, mapping, annotations))
    output_hashes = {p.relative_to(directory).as_posix(): sha256(p) for p in sorted(directory.rglob("*")) if p.is_file()}
    completed = provenance | dict(run_id=run_name, completed_at=timestamp(), target_proteins=len(sequences),
                                  training_queries=sorted(queries), active_family_hmms=len(thresholds),
                                  path=directory.relative_to(root).as_posix(), output_hashes=output_hashes,
                                  timings=timings, blast_commands=commands, platform=os.name)
    atomic_bytes(directory / "completed.json", json_bytes(completed))
    atomic_bytes(pointer, json_bytes(completed))
    logging.info("%s 完成基准 %s", species, run_name)
