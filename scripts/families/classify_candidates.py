"""按搜索证据判定候选，保留证据冲突和位点观察。"""

from collections import defaultdict
import re


METHODS = ("PF00106", "multi_pfam", "family_hmm", "blastp", "combined")
STATUS_ORDER = {"high_confidence": 3, "probable": 2, "ambiguous": 1, "rejected": 0}
FIELDS = """protein_id gene_id transcript_id gff_gene_id gff_transcript_id gff_protein_id
protein_fasta_id biotype annotation_confidence translation_status length sequence_integrity
PF00106 multi_pfam family_hmm blastp combined confidence evidence pfam_models interpro_domains
family_model_hits family_hmm_prediction blast_family_prediction family sdr_type top_hmm
sequence_evalue domain_evalue sequence_bits domain_bits hmm_coverage protein_from protein_to
top_blast_query blast_identity blast_query_coverage blast_target_coverage blast_evalue
cofactor_motif catalytic_motif""".split()


def group(rows, key="protein_id"):
    index = defaultdict(list)
    for row in rows:
        index[row[key]].append(row)
    return index


def overlapping(a, b, start="protein_from", end="protein_to"):
    return max(a["protein_from"], b[start]) <= min(a["protein_to"], b[end])


def unique_family(families):
    names = set(families) - {"NA", "Unclassified"}
    return next(iter(names)) if len(names) == 1 else "NA"


def best_hmm(rows):
    return max(rows, key=lambda r: (r["passed"], r["domain_bits"], r["hmm_coverage"]), default={})


def sequence_integrity(sequence, mapping):
    if "*" in sequence:
        return "internal_stop"
    if mapping["translation_status"] in {"partial", "terminal_incomplete_codon",
                                          "alternative_start_and_terminal_incomplete_codon"}:
        return "partial_translation"
    if set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"):
        return "ambiguous_residues"
    return "no_detected_disruption"


def motif_positions(sequence, rule, hit):
    if not hit:
        return "NA"
    offset = hit["protein_from"] - 1
    positions = [f"{match.group()}:{offset + match.start() + 1}" for match in re.finditer(
        rule, sequence[offset:hit["protein_to"]])]
    return ",".join(positions) or "absent_in_aligned_region"


def classify(sequences, mapping, baseline, pfam, family, blast, model_meta, family_meta, query_meta, rules):
    single_ids = {r["protein_id"] for r in baseline if r["passed"]}
    pfam_by, family_by, blast_by = map(group, (pfam, family, blast))
    output = []
    for identifier in sorted(pfam_by.keys() | family_by.keys() | blast_by.keys() | single_ids):
        domains = pfam_by[identifier]
        positive = [r for r in domains if r["passed"] and model_meta[r["model"].split(".")[0]]["role"] in {"core", "broad"}]
        core = [r for r in positive if model_meta[r["model"].split(".")[0]]["role"] == "core"]
        decoys = [r for r in domains if r["passed"] and model_meta[r["model"].split(".")[0]]["role"] == "confounder"]
        weak = [r for r in domains if model_meta[r["model"].split(".")[0]]["role"] in {"core", "broad"}]
        fhits = [r for r in family_by[identifier] if r["passed"]]
        bhits = [r for r in blast_by[identifier] if r["passed"]]
        if not (weak or family_by[identifier] or blast_by[identifier] or identifier in single_ids):
            continue
        family_hmm = unique_family(family_meta[r["model"]] for r in fhits)
        best_blast = max(blast_by[identifier], key=lambda r: (r["passed"], r["bitscore"]), default={})
        blast_family = unique_family(query_meta[r["query_id"]] for r in bhits if r["bitscore"] == best_blast["bitscore"])
        evidence = []
        if positive:
            evidence.append("Pfam_GA")
        if fhits:
            evidence.append("rebuilt_family_threshold")
        if bhits:
            evidence.append("cross_species_BLAST")
        family_discordance = ((family_hmm != "NA" and blast_family != "NA" and family_hmm != blast_family)
                              or bool(fhits and family_hmm == "NA"))
        decoy_conflict = any(overlapping(a, b) for a in positive for b in decoys)
        concordant = (any(overlapping(a, b, "sstart", "send") for a in positive for b in bhits)
                      or (family_hmm != "NA" and any(overlapping(a, b) for a in positive for b in fhits)))
        if family_discordance or decoy_conflict:
            status = "ambiguous"
            evidence.append("discordant_evidence")
        elif concordant:
            status = "high_confidence"
            evidence.append("overlapping_support")
        elif core or family_hmm != "NA":
            status = "probable"
        elif decoys and not (positive or fhits or bhits):
            status = "rejected"
            evidence.append("alternative_domain_GA")
        else:
            status = "ambiguous"
            evidence.append("limited_support")
        predicted_family = unique_family((family_hmm, blast_family)) if not family_discordance else "NA"
        type_names = dict(C="classical", E="extended", D="divergent", A="atypical", U="unknown")
        kind = type_names.get(predicted_family[-1], "NA") if re.fullmatch(r"SDR\d+[ACEDU]", predicted_family) else "NA"
        top = best_hmm(positive + fhits) or best_hmm(weak + family_by[identifier])
        sequence = sequences[identifier]
        for relation in mapping[identifier]:
            output.append(relation | dict(
                protein_id=identifier, annotation_confidence="NA", length=len(sequence),
                sequence_integrity=sequence_integrity(sequence, relation),
                PF00106=identifier in single_ids, multi_pfam=bool(positive), family_hmm=bool(fhits), blastp=bool(bhits),
                combined=status in {"high_confidence", "probable"}, confidence=status,
                evidence=";".join(evidence), pfam_models=",".join(sorted({r["model"] for r in positive + decoys})) or "NA",
                interpro_domains=",".join(sorted({model_meta[r["model"].split(".")[0]]["integrated"]
                                                      for r in positive + decoys})) or "NA",
                family_model_hits=",".join(sorted({r["model"] for r in fhits})) or "NA",
                family_hmm_prediction=family_hmm, blast_family_prediction=blast_family, family=predicted_family,
                sdr_type=kind, top_hmm=top.get("model", "NA"),
                **{key: top.get(key, "NA") for key in (
                    "sequence_evalue", "domain_evalue", "sequence_bits", "domain_bits",
                    "hmm_coverage", "protein_from", "protein_to")},
                top_blast_query=best_blast.get("query_id", "NA"), blast_identity=best_blast.get("pident", "NA"),
                blast_query_coverage=best_blast.get("query_coverage", "NA"),
                blast_target_coverage=best_blast.get("target_coverage", "NA"),
                blast_evalue=best_blast.get("evalue", "NA"),
                cofactor_motif=motif_positions(sequence, rules["classical_motifs"]["cofactor"], top)
                if kind == "classical" else "NA",
                catalytic_motif=motif_positions(sequence, rules["classical_motifs"]["catalytic"], top)
                if kind == "classical" else "NA"))
    return output
