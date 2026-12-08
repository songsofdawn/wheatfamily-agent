"""分层整合 Pfam、家族模型、正负同源证据和局部归类。"""
from collections import Counter, defaultdict
from contextlib import nullcontext
import json
import re
import time

import pyhmmer

from common import read_tsv, write_tsv
from families.benchmark_identification import UNIQUE, profile
from families.classify_candidates import classify, group, sequence_integrity
from families.inputs import annotation, fasta, mapping_path
from families.run_blast_search import run_blast
from families.run_hmm_search import digital, hit_rows, load_models, run_hmm, FIELDS as HMM_FIELDS
from phase02b_models import supplemental_models
from phase02b_reference import PREVIOUS


METHODS = ("legacy_single_pfam", "legacy_multi_pfam", "legacy_combined",
           "expanded_legacy_rule", "improved_combined", "improved_phylogeny")
ADMITTED = {"high_confidence", "probable"}
FAR = {"PF07993", "PF03015"}
MEMBER_FIELDS = """scope protein_id gene_id transcript_id status family legacy_family expanded_legacy_family sdr_type family_evidence reasons
core_pfam broad_pfam competing_pfam far_architecture accepted_family_hmms exact_positive_reference
positive_query positive_identity positive_bits positive_qcov positive_scov negative_query negative_bits
translation_status integrity protein_length motif_cofactor motif_catalytic catalytic_evidence
phylogeny_family phylogeny_support phylogeny_status phylogeny_membership representative""".split() + list(METHODS)
COMPARE_FIELDS = """scope method proteins genes historical_recovered historical_total positive_recovered positive_total
negative_admitted negative_total family_correct family_assigned family_total family_consistency family_coverage
elapsed_seconds peak_rss_mib cost_basis""".split()


def pfam_id(hit):
    return hit["model"].split(".")[0]


def compatible(first, second, coords=("protein_from", "protein_to"), min_residues=35):
    a, b = (first["protein_from"], first["protein_to"])
    c, d = (second[key] for key in coords)
    span = min(b, d) - max(a, c) + 1
    return span >= min_residues and span / min(b - a + 1, d - c + 1) >= 0.30


def classify_protein(sequence, pfam, family, blasts, pfam_meta, family_ids, reference, rules):
    ga = [row for row in pfam if row["passed"]]
    core = [row for row in ga if pfam_meta.get(pfam_id(row), {}).get("role") == "core"]
    broad = [row for row in ga if pfam_meta.get(pfam_id(row), {}).get("role") == "broad"]
    decoy = [row for row in ga if pfam_meta.get(pfam_id(row), {}).get("role") == "confounder"
             and row["hmm_coverage"] >= rules["competing_hmm_coverage"]]
    far = {pfam_id(row): row for row in ga if pfam_id(row) in FAR and row["hmm_coverage"] >= 0.50}
    far_pair = FAR <= far.keys() and not compatible(far["PF07993"], far["PF03015"])
    reliable_pf = [r for r in core if r["hmm_coverage"] >= rules["core_hmm_coverage"]]
    fam = [row for row in family if row["passed"]]
    homology = [row for row in blasts if row["pident"] >= rules["homology_identity"] and
                min(row["query_coverage"], row["target_coverage"]) >= rules["homology_reciprocal_coverage"]]
    positives = [row for row in homology if reference[row["query_id"]]["label"] in {"positive", "historical_prediction"}]
    negatives = [row for row in homology if reference[row["query_id"]]["label"] == "negative"]
    pos = max(positives, key=lambda row: row["bitscore"], default={})
    neg = max(negatives, key=lambda row: row["bitscore"], default={})
    neg_dominant = bool(neg and neg["bitscore"] >= pos.get("bitscore", 0) + rules["homology_score_margin"])
    positive_regions = core + broad + fam
    decoy_overlap = any(compatible(sdr, off) for sdr in positive_regions for off in decoy)
    family_support = bool(fam and any(compatible(a, b) for a in core + broad for b in fam))
    homology_support = bool(pos and any(compatible(dom, pos, ("sstart", "send")) for dom in core + broad + fam))
    label_set = {family_ids[r["model"]] for r in fam}
    pos_family = reference[pos["query_id"]]["family"] if pos else "NA"
    near_families = {reference[r["query_id"]]["family"] for r in positives
                     if r["bitscore"] >= pos.get("bitscore", 0) - rules["homology_score_margin"]}
    if len(near_families - {"NA", "Unclassified"}) == 1:
        label_set |= near_families - {"NA", "Unclassified"}
    if far_pair:
        label_set.add("SDR117E")
    assigned = next(iter(label_set)) if len(label_set) == 1 else "NA"
    kind = dict(C="classical", E="extended", A="atypical", D="divergent", U="unknown").get(assigned[-1], "NA") \
        if re.fullmatch(r"SDR\d+[ACEDU]", assigned) else "NA"
    if neg_dominant and decoy and not (reliable_pf or family_support or far_pair):
        status, reason = "rejected", "dominant_negative_homology_and_competing_domain"
    elif decoy_overlap or (neg_dominant and (positive_regions or far_pair)):
        status, reason = "ambiguous", "competitive_domain_or_homology"
    elif far_pair or family_support or (homology_support and (reliable_pf or fam)):
        status, reason = "high_confidence", "paired_FAR_architecture" if far_pair else "overlapping_SDR_support"
    elif reliable_pf or homology_support or (fam and pos):
        status, reason = "probable", "SDR_domain_or_homology_corroboration"
    elif core or broad or fam or pos or far:
        status, reason = "ambiguous", "limited_support"
    elif decoy and neg_dominant:
        status, reason = "rejected", "dominant_negative_homology_and_competing_domain"
    else:
        status, reason = "ambiguous", "weak_reported_evidence"
    motif_source = max(core + broad + fam, key=lambda row: row["domain_bits"], default={})
    lo, hi = motif_source.get("protein_from", 1), motif_source.get("protein_to", len(sequence))
    motif_input = sequence[max(lo - 15, 0):hi]
    return dict(status=status, family=assigned, sdr_type=kind, reasons=reason,
                family_evidence=",".join(sorted(label_set)) or "NA",
                core_pfam=",".join(sorted({r["model"] for r in core})) or "NA",
                broad_pfam=",".join(sorted({r["model"] for r in broad})) or "NA",
                competing_pfam=",".join(sorted({r["model"] for r in decoy})) or "NA",
                far_architecture=far_pair,
                accepted_family_hmms=",".join(sorted({r["model"] for r in fam})) or "NA",
                exact_positive_reference=pos.get("pident") == 100.0 and
                pos.get("query_coverage") == 1.0 and pos.get("target_coverage") == 1.0,
                positive_query=pos.get("query_id", "NA"), positive_identity=pos.get("pident", "NA"),
                positive_bits=pos.get("bitscore", "NA"), positive_qcov=pos.get("query_coverage", "NA"),
                positive_scov=pos.get("target_coverage", "NA"), negative_query=neg.get("query_id", "NA"),
                negative_bits=neg.get("bitscore", "NA"),
                motif_cofactor=bool(re.search(r"TG...G.G", motif_input)) if kind == "classical" else "NA",
                motif_catalytic=bool(re.search(r"Y...K", motif_input)) if kind == "classical" else "NA",
                catalytic_evidence="NA", protein_length=len(sequence))


def old_rows(path):
    numerical_int = {"hmm_from", "hmm_to", "protein_from", "protein_to", "env_from", "env_to", "model_length", "protein_length"}
    numerical_float = {"sequence_evalue", "domain_evalue", "conditional_domain_evalue", "sequence_bits",
                       "domain_bits", "hmm_coverage"}
    return [r | {k: int(r[k]) for k in numerical_int} | {k: float(r[k]) for k in numerical_float} |
            {"passed": r["passed"] == "True"} for r in read_tsv(path)]


def sensitivity(pfam, targets, directory):
    rows = []
    for model, hits in zip(pfam, pyhmmer.hmmsearch(pfam, targets, cpus=4, F1=0.1, F2=0.02, F3=0.001,
                                                 bit_cutoffs="gathering"), strict=True):
        rows.extend(raw | {"passed": True} for raw in hit_rows(model, hits))
    write_tsv(directory / "pfam_sensitivity_ga.tsv", HMM_FIELDS, rows)
    return rows


def query_panel(rows, sequences, scope):
    result = {}
    seen = set()
    for row in sorted(rows, key=lambda r: (r["label"] == "historical_prediction", r["reference_id"])):
        rid = row["reference_id"]
        if rid not in sequences or row["partition"] not in {"training", "development"}:
            continue
        if row["requested_cohort"] == "development_case" or row["species"] == scope:
            continue
        if row["label"] != "negative" and row["species"] in {"Arabidopsis", "Oryza", "At", "Os",
                "Arabidopsis thaliana", "Oryza sativa subsp. japonica"}:
            continue
        key = (row["cluster"], row["family"], row["label"] == "negative")
        if key not in seen:
            result[rid] = sequences[rid]
            seen.add(key)
    return result


def equivalent_legacy(sequences, relations, single, multi, family, blast, pfam_meta, old_family_names, ref, root):
    rules = dict(classical_motifs={"cofactor": "TG...G.G", "catalytic": "Y...K"})
    query_meta = {rid: row["family"] for rid, row in ref.items()}
    return classify(sequences, relations, single, multi, family, blast, pfam_meta, old_family_names, query_meta, rules)


def run_scope(root, project, entries, scope, references, ref_sequences, models, family_ids, thresholds, rules):
    phase = root / PREVIOUS
    directory = project / "runs" / scope
    directory.mkdir(parents=True, exist_ok=True)
    metadata = {r["reference_id"]: r for r in references if r["reference_id"] in ref_sequences}
    pfam_meta = {r["accession"]: r for r in read_tsv(phase / "reference/metadata/sdr_model_registry.tsv")
                 if r["role"] in {"core", "broad", "confounder"}}
    pfam = list(load_models(root / r["path"] for r in pfam_meta.values()))
    focused_pfam = [m for m in pfam if pfam_meta[m.accession.split(".")[0]]["role"] in {"core", "broad"}]
    history = scope in {"At", "Os"}
    old = {}
    times = {}
    if history:
        sequences = dict(fasta(root / entries[scope]["files"]["protein"]))
        relations = annotation(mapping_path(root, scope))
        snapshot = json.loads((phase / "benchmark" / scope / "latest.json").read_bytes())
        old_dir = root / snapshot["path"]
        single = old_rows(old_dir / "PF00106.tsv")
        multi = old_rows(old_dir / "multi_pfam.tsv")
        family_old = old_rows(old_dir / "family_hmm.tsv")
        old_family_names = {r["model"]: r["family"] for r in
                            read_tsv(old_dir / "rebuilt/family_model_registry.tsv")}
        old = group(read_tsv(old_dir / f"sdr_benchmark_{scope}.tsv"))
        times = {key: snapshot["timings"][key] for key in ("PF00106", "multi_pfam", "combined", "family_hmm", "blastp")}
    else:
        sequences = {rid: ref_sequences[rid] for rid, row in metadata.items()
                     if row["requested_cohort"] == "independent" and row["label"] in {"positive", "negative"}}
        relations = {pid: [dict(gene_id=pid, transcript_id=pid, translation_status="NA")] for pid in sequences}
    targets = digital(sequences)
    if not history:
        with profile() as times["PF00106"]:
            single = run_hmm([m for m in pfam if m.accession.startswith("PF00106.")], targets, directory, "old_single",
                             rules["threads"], rules["hmm_reporting_evalue"], gathering=True)
        with profile() as times["multi_pfam"]:
            multi = run_hmm(pfam, targets, directory, "old_multi", rules["threads"],
                            rules["hmm_reporting_evalue"], gathering=True)
        # 在独立面板上复跑原有模型，移除训练种子与隔离组相连的模型。
        isolated = {r["reference_id"] for r in references if r["partition"] == "independent"}
        model_paths, old_family_names, old_thresholds = [], {}, {}
        for sid in ("At", "Os"):
            snapshot = json.loads((phase / "benchmark" / sid / "latest.json").read_bytes())
            rebuilt = root / snapshot["path"] / "rebuilt"
            excluded = {r["model"] for r in read_tsv(rebuilt / "family_model_seeds.tsv")
                        if r["historical_record"] in isolated}
            for r in read_tsv(rebuilt / "family_model_registry.tsv"):
                if r["status"] == "experimental_calibrated" and r["model"] not in excluded:
                    model_paths.append(root / r["path"])
                    old_family_names[r["model"]] = r["family"]
                    old_thresholds[r["model"]] = (float(r["sequence_min"]), float(r["domain_min"]))
        with profile() as times["family_hmm"]:
            family_old = run_hmm(load_models(model_paths), targets, directory, "old_family", rules["threads"],
                                 rules["hmm_reporting_evalue"], thresholds=old_thresholds)
        old_ref = {rid: seq for rid, seq in fasta(phase / "reference/proteins/sdr_reference_proteins.fasta")
                   if rid not in isolated and seq not in sequences.values()}
        with profile() as times["blastp"]:
            old_blast_dir = directory / "old_blast"
            old_blast_dir.mkdir(exist_ok=True)
            old_blast, _ = run_blast(root, sequences, old_ref, old_blast_dir, rules)
        with profile() as times["combined"]:
            previous = equivalent_legacy(sequences, relations, single, multi, family_old, old_blast,
                                         pfam_meta, old_family_names, metadata, root)
        old = group(previous)
    panel = query_panel(references, ref_sequences, scope)
    with profile() as times["expanded_blast"]:
        expanded, _ = run_blast(root, sequences, {rid: seq for rid, seq in panel.items()
                                                   if metadata[rid]["label"] != "negative"}, directory, rules)
    with profile() as times["expanded_legacy"]:
        legacy_ext = group(equivalent_legacy(sequences, relations, single, multi, family_old, expanded,
                                            pfam_meta, old_family_names, metadata, root))
    with profile() as times["sensitive"]:
        high_sense = sensitivity(focused_pfam, targets, directory)
    with profile() as times["auxiliary"]:
        auxiliary = run_hmm(supplemental_models(project), targets, directory, "auxiliary_far",
                            rules["threads"], rules["hmm_reporting_evalue"], gathering=True)
    with profile() as times["new_family"]:
        new_family = run_hmm(models, targets, directory, "family", rules["threads"],
                             rules["hmm_reporting_evalue"], thresholds=thresholds)
    neg_dir = directory / "negative_blast"
    neg_dir.mkdir(exist_ok=True)
    with profile() as times["negative_blast"]:
        negative_panel = {rid: seq for rid, seq in panel.items() if metadata[rid]["label"] == "negative"
                          and seq not in sequences.values()}
        negative, _ = run_blast(root, sequences, negative_panel, neg_dir, rules) if negative_panel else ([], [])
    combined = {}
    old_ga = {tuple(r[k] for k in ("protein_id", "model", "protein_from", "protein_to"))
              for r in multi if r["passed"]}
    added = [r for r in high_sense if tuple(r[k] for k in ("protein_id", "model", "protein_from", "protein_to"))
             not in old_ga]
    write_tsv(directory / "pfam_sensitivity_delta.tsv", HMM_FIELDS, added)
    pfam_by, fam_by, blast_by = group(multi + added + auxiliary), group(new_family), group(expanded + negative)
    strong_union = {r["protein_id"] for r in multi + added + auxiliary + new_family if r["passed"]
                    and pfam_meta.get(pfam_id(r), {}).get("role") != "confounder"}
    strong_union |= {r["protein_id"] for r in expanded if r["passed"] or
                     (r["pident"] >= rules["homology_identity"] and
                      min(r["query_coverage"], r["target_coverage"]) >= rules["homology_reciprocal_coverage"])}
    if not history:
        strong_union |= set(sequences)
    with profile() as times["decision"]:
        for pid in sorted(strong_union | old.keys() | legacy_ext.keys()):
            ev = classify_protein(sequences[pid], pfam_by[pid], fam_by[pid], blast_by[pid],
                                  pfam_meta, family_ids, metadata, rules)
            ev["scope"] = scope
            for new, orig in zip(METHODS[:3], ("PF00106", "multi_pfam", "combined"), strict=True):
                ev[new] = any(r[orig] is True or r[orig] == "True" for r in old.get(pid, []))
            ev["expanded_legacy_rule"] = any(r["combined"] for r in legacy_ext.get(pid, []))
            previous_families = {r["family"] for r in old.get(pid, []) if r["combined"] in (True, "True")} - {"NA"}
            expanded_families = {r["family"] for r in legacy_ext.get(pid, []) if r["combined"]} - {"NA"}
            ev["legacy_family"] = next(iter(previous_families)) if len(previous_families) == 1 else "NA"
            ev["expanded_legacy_family"] = next(iter(expanded_families)) if len(expanded_families) == 1 else "NA"
            ev["improved_combined"] = ev["status"] in ADMITTED
            ev["improved_phylogeny"] = ev["improved_combined"]
            combined[pid] = ev
    return combined, sequences, relations, blast_by, times
