"""按测试物种留出重建探索性家族 HMM。"""

from collections import defaultdict
import io
import subprocess

import pyhmmer
from pyhmmer.easel import Alphabet, MSAFile
from pyhmmer.plan7 import Builder, Background

from common import atomic_bytes, write_tsv
from .build_reference_catalog import write_fasta
from .inputs import sha256
from .run_blast_search import executable
from .run_hmm_search import digital


FIELDS = """model family origin training_species test_species seed_count sequence_min domain_min
training_min_sequence training_min_domain other_max_sequence other_max_domain length sha256
status path""".split()
SEED_FIELDS = "model species gene_id protein_id historical_record".split()


def select_seeds(mapping, training_species, training_sequences, test_sequences):
    excluded_genes = {row["current_gene_ids"] for row in mapping if row["species"] == training_species
                      and row["cohort"] in {"positive", "negative", "ambiguous", "candidate_unverified"}}
    held_out = set(test_sequences.values())
    by_family = defaultdict(dict)
    for row in mapping:
        if row["species"] != training_species or row["cohort"] != "historical" or row["family"] == "Unclassified":
            continue
        gene = row["current_gene_ids"]
        if gene in excluded_genes or row["mapping_status"] not in {"protein_id_exact", "sequence_exact"}:
            continue
        # 同基因多个完全相同的版本仅取一个用于训练，映射表仍保留全部版本。
        protein = row["current_protein_ids"].split(",")[0]
        sequence = training_sequences[protein]
        if sequence not in held_out:
            by_family[row["family"]].setdefault(gene, (protein, sequence, row["record_id"]))
    seq_families = defaultdict(set)
    for family, seeds in by_family.items():
        for _, sequence, _ in seeds.values():
            seq_families[sequence].add(family)
    return {family: {sequence: (gene, protein, record) for gene, (protein, sequence, record) in items.items()
                     if len(seq_families[sequence]) == 1} for family, items in by_family.items()}


def calibrate(model, targets, own_ids, gap):
    hits = next(pyhmmer.hmmsearch([model], targets, cpus=1, F1=1.0, F2=1.0, F3=1.0, T=0, domT=0))
    scores = {hit.name: (hit.score, hit.best_domain.score) for hit in hits.reported if hit.best_domain.reported}
    if not own_ids <= scores.keys():
        return None, {}
    positives = [scores[name] for name in own_ids]
    others = [scores[name] for name in scores.keys() - own_ids] or [(0, 0)]
    min_seq, min_domain = map(min, zip(*positives, strict=True))
    max_seq, max_domain = map(max, zip(*others, strict=True))
    metrics = dict(training_min_sequence=min_seq, training_min_domain=min_domain,
                   other_max_sequence=max_seq, other_max_domain=max_domain)
    if min_seq - max_seq < gap or min_domain - max_domain < gap:
        return None, metrics
    return ((min_seq + max_seq) / 2, (min_domain + max_domain) / 2), metrics


def rebuild(root, directory, mapping, training_species, test_species, training_sequences, test_sequences, rules):
    seeds = select_seeds(mapping, training_species, training_sequences, test_sequences)
    directory.mkdir(parents=True, exist_ok=True)
    mafft = executable(root, "mafft")
    seed_rows = []
    candidates = []
    panel = {}
    models, thresholds, rows = [], {}, []
    for index, (family, members) in enumerate(sorted(seeds.items()), 1):
        name = f"rebuilt_{training_species}_{index:02d}"
        row = dict(model=name, family=family, origin="reconstructed", training_species=training_species,
                   test_species=test_species, seed_count=len(members), status="insufficient_distinct_seeds")
        rows.append(row)
        ids = {}
        for sequence, (gene, protein, record) in members.items():
            identifier = f"{name}_{len(ids) + 1}"
            ids[identifier] = sequence
            seed_rows.append(dict(model=name, species=training_species, gene_id=gene, protein_id=protein,
                                  historical_record=record))
        panel.update(ids)
        if len(ids) >= rules["family_min_seeds"]:
            candidates.append((name, row, ids))
    targets = digital(panel)
    alphabet = Alphabet.amino()
    for name, row, ids in candidates:
        seed_file, aligned_file, model_file = (directory / f"{name}.{suffix}" for suffix in ("fa", "afa", "hmm"))
        write_fasta(seed_file, ids.items())
        with (directory / f"{name}.mafft.log").open("wb") as error:
            subprocess.run([str(mafft), "--quiet", "--auto", "--thread", "1", "--out", aligned_file.name,
                            seed_file.name], cwd=directory, stdout=error, stderr=subprocess.STDOUT, check=True)
        with MSAFile(aligned_file, digital=True, alphabet=alphabet) as handle:
            alignment = handle.read()
        if alignment is None or len(alignment.sequences) != len(ids):
            raise ValueError(f"MAFFT 比对记录数不符：{name}")
        alignment.name = name
        model, _, _ = Builder(alphabet, seed=42).build_msa(alignment, Background(alphabet))
        cutoffs, metrics = calibrate(model, targets, ids.keys(), rules["family_training_separation_bits"])
        row.update(metrics)
        buffer = io.BytesIO()
        model.write(buffer)
        atomic_bytes(model_file, buffer.getvalue())
        row.update(length=model.M, sha256=sha256(model_file), path=model_file.relative_to(root).as_posix(),
                   status="experimental_calibrated" if cutoffs else "training_overlap")
        if cutoffs:
            row["sequence_min"], row["domain_min"] = cutoffs
            thresholds[name] = cutoffs
        models.append(model)
    write_tsv(directory / "family_model_registry.tsv", FIELDS, rows)
    write_tsv(directory / "family_model_seeds.tsv", SEED_FIELDS, seed_rows)
    return models, thresholds, rows
