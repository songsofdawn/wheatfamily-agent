"""将历史与新增证据转为共同字段，并保留原记录出处。"""
from collections import defaultdict
from pathlib import Path
import re

from stage import A, A1, B1, BT, OUT, SPECIES, relative, require, tsv, indexed
from classify import load_blast
from phase02b_benchmark import old_rows


ADMITTED = {"high_confidence","probable"}
STATUSES = ("high_confidence","probable","ambiguous","rejected")
RANK = {status:rank for rank,status in enumerate(reversed(STATUSES),1)} | {"not_candidate":0}
FORMAL = re.compile(r"SDR[0-9]+[ACEDU]\Z")


def yes(value):
    return value is True or value == "True"


def present(value):
    return value not in (None,"","NA","Unclassified","none")


def labels(value):
    return {v for v in re.split("[;,]", value or "") if present(v)}


def joined(values):
    return ";".join(sorted({str(v) for v in values if present(v)})) or "NA"


def grouping(rows, key):
    groups = defaultdict(list)
    for row in rows:
        groups[row[key]].append(row)
    return groups


def source(sid):
    if sid == "Ta":
        return "phase03a", A/"Ta_SDR_final_classification.tsv", A/"Ta_SDR_member_evidence.tsv"
    if sid in ("Aet","Tdic","Hv"):
        folder = B1/"results"/sid
        return "phase03b1", folder/"final_classification.tsv", folder/"isoform_evidence.tsv"
    folder = OUT/"results"/sid
    return "phase03b2", folder/"final_classification.tsv", folder/"isoform_evidence.tsv"


def original(sid):
    phase, gene_path, iso_path = source(sid)
    genes = indexed(tsv(gene_path), "gene_id")
    iso = grouping(tsv(iso_path),"gene_id")
    require(genes.keys()==iso.keys(),f"{sid} 候选座与异构体证据的集合不一致")
    for gene, row in genes.items():
        group = iso[gene]
        require(row["identity_status"] in STATUSES and int(row["protein_isoforms"])==len(group) and
                len({r["protein_id"] for r in group})==len(group) and
                row["representative_protein"] in {r["protein_id"] for r in group}, f"{sid}/{gene} 原始筛查不可追溯")
    return phase, gene_path, iso_path, genes, iso


def read_domains(sid):
    if sid=="Ta":
        rows = old_rows(A/"runs/multi.tsv") + old_rows(A/"runs/pfam_sensitivity_ga.tsv") + old_rows(A/"runs/far.tsv")
    else:
        folder = source(sid)[1].parent
        rows = old_rows(folder/"pfam_hits.tsv") + old_rows(folder/"far_hits.tsv")
    return grouping(rows,"protein_id")


def read_pfam_layers(sid):
    if sid=="Ta":
        return [relative(A/f"runs/{name}.tsv") for name in ("multi","pfam_sensitivity_ga","far")]
    folder = source(sid)[1].parent
    return [relative(folder/k) for k in ("pfam_hits.tsv","far_hits.tsv")]


def read_hits(sid):
    if sid=="Ta":
        paths = [A/"runs"/name/"blast.tsv" for name in ("expanded_blast","negative_blast","hard_negative")]
        return [grouping(load_blast(path),"protein_id") for path in paths], [relative(p) for p in paths]
    path = source(sid)[1].parent/"blastp_hits.tsv"
    hits = grouping(load_blast(path),"cohort")
    return [grouping(hits[key],"protein_id") for key in ("expanded_reference","v03_negative","supplemental_negative")], [relative(path)]


def representatives(sid):
    folder = BT if sid in ("Aet","Tdic","Hv") else OUT
    rows = (r for r in tsv(folder/"representative/representative_transcripts.tsv") if r["species"]==sid)
    return indexed(rows,"gene_id")


def translations(sid, proteins):
    folder = BT if sid in ("Aet","Tdic","Hv") else OUT
    return indexed((r for r in tsv(folder/"inventory/translation_consistency.tsv") if
                    r["species"]==sid and r["protein_id"] in proteins), "protein_id")


def iso_model(row, domains, rule_values, pfam_meta):
    if "model_integrity" in row:
        return row["model_integrity"], row["model_flags"]
    tagged = [name for key,name in (("reference_truncation_flag","truncated_vs_reference"),
             ("possible_fusion_flag","disjoint_competing_domain"),("extra_region_flag","extra_region_vs_reference"),
             ("partial_domain_flag","core_domain_partial")) if yes(row.get(key))]
    if present(row["integrity"]) and row["integrity"]!="no_detected_disruption":
        tagged.append(row["integrity"])
    full = any(r["passed"] and r["hmm_coverage"]>=rule_values["core_hmm_coverage"] and
               pfam_meta.get(r["model"].split(".")[0],{}).get("role")=="core" for r in domains)
    model = ("suspected_truncated" if "truncated_vs_reference" in tagged else "possible_fusion"
             if {"disjoint_competing_domain","extra_region_vs_reference"} & set(tagged) else "annotation_uncertain"
             if row["integrity"]!="no_detected_disruption" else "incomplete_domain"
             if "core_domain_partial" in tagged and not full else "apparently_intact" if row["identity_status"] in ADMITTED
             else "insufficient_evidence")
    return model, joined(tagged)


def admitted_families(rows):
    return {r["family_call"] for r in rows if r["identity_status"] in ADMITTED and present(r["family_call"])}


def competing_families(rows):
    return any(r.get("family_confidence") == "competing_family_evidence" for r in rows if r["identity_status"] in ADMITTED)


def iso_family_level(row):
    family = row["family_call"]
    if not present(family):
        return "unassigned"
    if not FORMAL.fullmatch(family):
        return "historical_reference_group"
    return {"convergent":"formal_supported","provisional":"formal_provisional"}.get(
        row["family_confidence"], row["family_confidence"])


def hypotheses(row):
    return labels(row.get("hypothesis_family_labels")) | labels(row.get("v03_family_evidence",row.get("family_evidence"))) | (
        {row["family_call"]} if present(row["family_call"]) else set())
