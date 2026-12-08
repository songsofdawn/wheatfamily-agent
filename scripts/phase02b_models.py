"""用多物种种子构建 HMM，并用同源隔离的留出组校准。"""
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import io
import itertools
import subprocess

import logging
from pyhmmer.easel import Alphabet, MSAFile
from pyhmmer.plan7 import Background, Builder, HMMFile, Pipeline

from common import atomic_bytes, read_tsv, write_tsv
from families.build_reference_catalog import write_fasta
from families.inputs import fasta, sha256
from families.run_blast_search import executable
from families.run_hmm_search import digital
from phase02b_reference import PREVIOUS


COVER_FIELDS = """family historical_rows recovered_rows recovered_species training_rows training_species
seed_clusters calibration_positive_clusters calibration_negative_clusters model model_length
sequence_cutoff domain_cutoff min_positive_sequence min_positive_domain max_other_sequence max_other_domain
origin model_sha256 status""".split()
EXCLUDE_TARGETS = {"Arabidopsis", "Oryza", "At", "Os", "Arabidopsis thaliana", "Oryza sativa subsp. japonica"}


def align(root, directory, fasta_file, out_file, mode="--auto"):
    mafft = executable(root, "mafft")
    with (directory / (out_file.stem + ".log")).open("wb") as log:
        subprocess.run([str(mafft), "--quiet", mode, "--thread", "1", "--out",
                        out_file.name, fasta_file.name], cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       check=True, timeout=100)


def training_rows(rows, sequences):
    return [row for row in rows if row["reference_id"] in sequences and row["partition"] == "training"
            and row["requested_cohort"] != "development_case" and row["species"] not in EXCLUDE_TARGETS
            and "*" not in sequences[row["reference_id"]]]


def choose_seeds(rows, limit):
    seen = set()
    per_species = defaultdict(list)
    for row in sorted(rows, key=lambda row: (row["cluster"], -int(row["length"]), row["reference_id"])):
        if row["cluster"] not in seen:
            per_species[row["species"]].append(row)
            seen.add(row["cluster"])
    return list(itertools.islice((row for group in itertools.zip_longest(*per_species.values())
                                  for row in group if row is not None), limit))


def calibrate(model, rows, targets, family, min_gap):
    pipeline = Pipeline(model.alphabet, F1=1.0, F2=1.0, F3=1.0, T=0, domT=0)
    hits = pipeline.search_hmm(model, targets)
    scored = {hit.name: (hit.score, hit.best_domain.score) for hit in hits.reported if hit.best_domain.reported}
    own = [r for r in rows if r["family"] == family and r["label"] != "negative"]
    other = [r for r in rows if r["family"] != family or r["label"] == "negative"]
    metrics = dict(calibration_positive_clusters=len({r["cluster"] for r in own}),
                   calibration_negative_clusters=len({r["cluster"] for r in other}))
    if not own or not other:
        return "no_heldout_calibration", metrics
    positive = [scored.get(r["reference_id"], (0, 0)) for r in own]
    negative = [scored.get(r["reference_id"], (0, 0)) for r in other]
    seq_low, dom_low = map(min, zip(*positive, strict=True))
    seq_high, dom_high = map(max, zip(*negative, strict=True))
    metrics.update(min_positive_sequence=seq_low, min_positive_domain=dom_low,
                   max_other_sequence=seq_high, max_other_domain=dom_high)
    if min(seq_low - seq_high, dom_low - dom_high) < min_gap:
        return "heldout_score_overlap", metrics
    metrics.update(sequence_cutoff=(seq_low + seq_high) / 2, domain_cutoff=(dom_low + dom_high) / 2)
    return "calibrated", metrics


def create_models(root, project, rows, sequences, rules):
    directory = project / "runs/models"
    directory.mkdir(parents=True, exist_ok=True)
    family_names = [r["family"] for r in read_tsv(root / PREVIOUS / "reference/metadata/sdr_family_classification.tsv")
                    if r["angiosperm_observed"] == "True"]
    train = training_rows(rows, sequences)
    historical = defaultdict(list)
    for record in rows:
        if record["label"] == "historical_prediction":
            historical[record["family"]].append(record)
    calibration = [r for r in rows if r["partition"] == "calibration" and r["species"] not in EXCLUDE_TARGETS]
    alphabet = Alphabet.amino()
    targets = digital({r["reference_id"]: sequences[r["reference_id"]] for r in calibration})
    active, model_families, thresholds = [], {}, {}
    coverage, seeds_used = [], []
    for index, family in enumerate(sorted(family_names), 1):
        history = historical[family]
        recovered = [r for r in history if r["reference_id"] in sequences]
        pool = [r for r in train if r["family"] == family and r["label"] != "negative" and int(r["length"]) >= 90]
        seeds = choose_seeds(pool, rules["max_seeds"])
        species = {r["species"] for r in seeds}
        out = dict(family=family, historical_rows=len(history), recovered_rows=len(recovered),
                   recovered_species=",".join(sorted({r["species"] for r in recovered})) or "NA",
                   training_rows=len(pool), training_species=",".join(sorted(species)) or "NA",
                   seed_clusters=len(seeds), status="insufficient_multispecies_seeds")
        coverage.append(out)
        if len(species) < rules["min_seed_species"] or len(seeds) < rules["min_seed_clusters"]:
            continue
        model_id = f"B{index:02d}"
        logging.info("构建及校准 %s %s", model_id, family)
        seedfile, aligned, file = (directory / f"{model_id}.{suffix}" for suffix in ("fa", "afa", "hmm"))
        for seed in seeds:
            seeds_used.append(dict(model=model_id, family=family, sequence_id=seed["reference_id"],
                                   species=seed["species"], cluster=seed["cluster"]))
        expected = {r["reference_id"]: sequences[r["reference_id"]] for r in seeds}
        write_fasta(seedfile, expected.items())
        observed = {rid: seq.replace("-", "") for rid, seq in fasta(aligned)} if aligned.is_file() else {}
        if observed != expected:
            align(root, directory, seedfile, aligned)
        with MSAFile(io.BytesIO(aligned.read_bytes()), digital=True, alphabet=alphabet) as handle:
            msa = handle.read()
        msa.name = model_id
        model, _, _ = Builder(alphabet, seed=42).build_msa(msa, Background(alphabet))
        buffer = io.BytesIO()
        model.write(buffer)
        atomic_bytes(file, buffer.getvalue())
        status, metrics = calibrate(model, calibration, targets, family, rules["min_calibration_gap_bits"])
        out.update(metrics, model=model_id, status=status, model_length=model.M, model_sha256=sha256(file),
                   origin="multi_species_reconstruction")
        model_families[model_id] = family
        if status == "calibrated":
            active.append(model)
            thresholds[model_id] = (out["sequence_cutoff"], out["domain_cutoff"])
    write_tsv(project / "reference/hmm_family_coverage.tsv", COVER_FIELDS, coverage)
    write_tsv(directory / "training_seeds.tsv", "model family sequence_id species cluster".split(), seeds_used)
    return active, model_families, thresholds, coverage


def supplemental_models(project):
    result = []
    registry = []
    raw = project / "reference/raw"
    for accession in ("PF07993", "PF03015"):
        path = raw / f"{accession}.hmm.gz"
        if not path.is_file():
            continue
        data = gzip.decompress(path.read_bytes())
        with HMMFile(io.BytesIO(data)) as source:
            model, = list(source)
        result.append(model)
        registry.append(dict(accession=model.accession, name=model.name, length=model.M,
                             ga_sequence=model.cutoffs.gathering[0], ga_domain=model.cutoffs.gathering[1],
                             raw_sha256=sha256(path), intended_use="SDR117E_paired_architecture"))
    write_tsv(project / "reference/auxiliary_pfam.tsv",
              "accession name length ga_sequence ga_domain raw_sha256 intended_use".split(), registry)
    return result
