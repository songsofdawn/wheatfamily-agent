"""按基因座选择代表性异构体。"""

from .classify_candidates import STATUS_ORDER, group


def representatives(rows, rules):
    output = []
    translation = {state: len(rules["representative_translation_states"]) - rank
                   for rank, state in enumerate(rules["representative_translation_states"])}

    def rank(row):
        coverage = row["hmm_coverage"]
        domain = row["domain_bits"]
        return (STATUS_ORDER[row["confidence"]], 0.0 if coverage == "NA" else float(coverage),
                row["sequence_integrity"] == "no_detected_disruption",
                translation.get(row["translation_status"], 0), row["biotype"] == "protein_coding",
                row["catalytic_motif"] not in {"NA", "absent_in_aligned_region"},
                float(domain) if domain != "NA" else 0.0, int(row["length"]))

    for gene, options in sorted(group(rows, "gene_id").items()):
        if gene == "NA":
            continue
        winner = max(sorted(options, key=lambda row: (row["protein_id"], row["transcript_id"])), key=rank)
        reason = "状态、HMM 覆盖度、序列及翻译完整性、转录本类型、位点、域分值、长度、原始 ID"
        output.append(winner | {"candidate_isoforms": len({r["protein_id"] for r in options}),
                                "selection_reason": reason})
    return output
