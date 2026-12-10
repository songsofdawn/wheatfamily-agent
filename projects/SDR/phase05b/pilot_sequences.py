"""对账原树及实际氨基酸序列，用已归档命中审计四焦点座。"""

from collections import defaultdict
import re

from Bio import Phylo
from Bio.Align import PairwiseAligner

from pilot_inputs import EVIDENCE, MAPPING, SDR, TREE, rows, selected_fasta, sha_text

MOTIFS = {"cofactor_like": r"TG...G.G", "catalytic_YxxxK_like": r"Y...K"}
SCORES = dict(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1)
ARCHIVED_SCREEN = SDR / "phase04d/06_phase05/all_strict_locus_screen.tsv"


def tree_assets(focus):
    members = {row["stable_locus_key"]: row for row in rows(TREE / "members.tsv")
               if row["stable_locus_key"] in focus and row["role"] == "member"}
    if len(members) != len(focus):
        raise ValueError("归档树的焦点座成员数不符")
    tips = {row["tip_id"] for row in members.values()}
    _, raw = selected_fasta(TREE / "input.fasta", tips)
    _, alignment = selected_fasta(TREE / "alignment.fasta", tips)
    tree = Phylo.read(TREE / "ml.treefile", "newick")
    tree_tips = {tip.name for tip in tree.get_terminals()}
    return members, raw, alignment, tree_tips


def reconcile(base, member, raw, alignment, tips, by_tid, sequence_map):
    tip = member["tip_id"]
    tree_model = by_tid[member["transcript_id"]]
    evidence_model = by_tid[base["evidence_transcript_id"]]
    representative_model = by_tid[base["representative_transcript_id"]]
    input_sequence, aligned = raw[tip], alignment[tip].replace(b"-", b"")
    result = dict(species_id=base["species_id"], stable_locus_key=base["stable_locus_key"], gene_id=base["gene_id"],
                  assembly_version=base["assembly_version"], annotation_version=base["annotation_version"],
                  tip_id=tip, original_id=member["original_id"], tree_transcript_id=member["transcript_id"],
                  gff_transcript_id=tree_model["structure"]["gff_transcript_id"],
                  evidence_protein_id=base["evidence_protein_id"],
                  representative_protein_id=base["representative_protein_id"],
                  historical_focal=member["historical_focal"], historical_selection=member["selection"],
                  tree_file_has_tip=tip in tips, input_aa=len(input_sequence), alignment_aa=len(aligned),
                  sequence_sha256=member["sequence_sha256"], input_sha256=sha_text(input_sequence),
                  alignment_ungapped_sha256=sha_text(aligned),
                  official_tree_protein_sha256=sha_text(tree_model["protein"]),
                  official_evidence_protein_sha256=sha_text(evidence_model["protein"]),
                  official_representative_protein_sha256=sha_text(representative_model["protein"]),
                  tree_member_id_matches_gff=member["original_id"] == tree_model["structure"]["protein_fasta_id"],
                  member_hash_matches=member["sequence_sha256"] == sha_text(input_sequence),
                  mapping_hash_matches=mapping_hash(sequence_map, tree_model, cds=False, required=True),
                  input_matches_official_tree=input_sequence == tree_model["protein"],
                  input_matches_official_evidence=input_sequence == evidence_model["protein"],
                  input_matches_official_representative=input_sequence == representative_model["protein"],
                  aligned_matches_input=aligned == input_sequence,
                  source_member=(TREE / "members.tsv").as_posix(), input_fasta=(TREE / "input.fasta").as_posix(),
                  alignment_fasta=(TREE / "alignment.fasta").as_posix(), tree_file=(TREE / "ml.treefile").as_posix())
    core_checks = ("tree_file_has_tip", "tree_member_id_matches_gff", "member_hash_matches",
                   "mapping_hash_matches", "input_matches_official_tree", "aligned_matches_input")
    if not all(result[key] for key in core_checks):
        result["status"] = "REVIEW"
    elif not (result["input_matches_official_evidence"]
              and member["transcript_id"] == base["evidence_transcript_id"]):
        result["status"] = "historical_tree_isoform_differs"
    else:
        result["status"] = "MATCH"
    return result


def mapping_hash(sequence_map, model, cds=False, required=False):
    structure = model["structure"]
    digest = sha_text(model["cds" if cds else "protein"])
    hits = [row for row in sequence_map.get((structure["stable_locus_key"], structure["transcript_id"]), ())
            if (row["collection"] == "evidence_CDS") == cds
            and row["protein_id"] == structure["protein_fasta_id"]
            and row["cds_id"] == structure["cds_fasta_id"]]
    return all(row["sha256"] == digest for row in hits) if hits else (False if required else "NA")


def audit_motifs(model, archived, prior_models):
    s = model["structure"]
    protein = model["protein"] or b""
    record = model["evidence"]
    digest = sha_text(model["protein"])
    valid_hash = record.get("sequence_sha256") == digest and bool(protein)
    far = record.get("far_evidence", "NA")
    spans = []
    if valid_hash and far not in {"", "NA"}:
        for entry in far.split(";"):
            version, interval, coverage, ga = entry.split(":")
            lo, hi = map(int, interval.split("-"))
            if not 1 <= lo <= hi <= len(protein):
                raise ValueError(f"归档域坐标越界 {s['protein_fasta_id']} {version} {interval}")
            spans.append(f"{version}:{interval}:{sha_text(protein[lo - 1:hi])}")
    patterns = {}
    for label, pattern in MOTIFS.items():
        hits = re.finditer(pattern, protein.decode())
        patterns[label] = ";".join(f"{m.start()+1}-{m.end()}:{m.group()}" for m in hits) or "NA"
    previous = [row for row in archived.get(s["protein_fasta_id"], []) if row["role"] == "member"]
    if previous and not all(protein[int(r["protein_from"]) - 1:int(r["protein_to"])].decode()
                            == r["residue_string"] for r in previous):
        raise ValueError(f"树上基序与官方蛋白不一致 {s['protein_fasta_id']}")
    prior = prior_models[(s["species_id"], s["gene_id"])]
    scoped = prior["protein_id"] == s["protein_fasta_id"]
    domain_match = (prior["protein_sequence_sha256"] == digest and prior["FAR_pair"] == record.get("far_pair")
                    and prior["Pfam"] == record.get("pfam_evidence"))
    if scoped and not domain_match:
        raise ValueError(f"04D 历史模型的域证据未对账 {s['protein_fasta_id']}")
    return dict(species_id=s["species_id"], stable_locus_key=s["stable_locus_key"], gene_id=s["gene_id"],
                assembly_version=s["assembly_version"], annotation_version=s["annotation_version"],
                transcript_id=s["transcript_id"], protein_id=s["protein_fasta_id"],
                protein_sha256=digest, archived_sequence_identity=valid_hash,
                far_pair=record.get("far_pair", "NA") if valid_hash else "NA",
                far_components=far if valid_hash else "NA", domain_slice_sha256=";".join(spans) or "NA",
                all_pfam_evidence=record.get("pfam_evidence", "NA") if valid_hash else "NA",
                **patterns, archived_tree_motifs=";".join(
                    f"{r['tip_id']}:{r['pattern']}:{r['protein_from']}-{r['protein_to']}:{r['alignment_from']}-{r['alignment_to']}"
                    for r in previous) or "NA",
                phase04d_screen_protein=prior["protein_id"], phase04d_same_isoform_pfam_match=domain_match if scoped else "NA",
                phase04d_screen_source=ARCHIVED_SCREEN.as_posix(),
                motif_evidence="sequence_pattern_only", direct_activity_evidence="unknown",
                domain_source=EVIDENCE.as_posix(), archived_motif_source=(TREE / "motif_occurrences.tsv").as_posix())


def alignment_stats(left, right):
    aligner = PairwiseAligner(**SCORES)
    alignment = aligner.align(left.decode(), right.decode())[0]
    counts = alignment.counts()
    total = counts.identities + counts.mismatches + counts.gaps
    return (dict(left_length=len(left), right_length=len(right), left_sha256=sha_text(left),
                 right_sha256=sha_text(right), identities=counts.identities, substitutions=counts.mismatches,
                 gap_columns=counts.gaps, global_alignment_columns=total, identity_all_columns=round(counts.identities / total, 8),
                 identity_nongap_columns=round(counts.identities / (counts.identities + counts.mismatches), 8),
                 alignment_coordinates_0based_boundaries=";".join(
                     ",".join(map(str, axis)) for axis in alignment.coordinates)), alignment)


def compare_isoforms(all_models):
    """量化 Td 7A 的差异，并对比已归档 4A/7A 相关序列。"""
    by_tid = {row["structure"]["transcript_id"]: row for values in all_models.values() for row in values}
    reference = by_tid["TRITD7Av1G026230.1"]
    alternate = by_tid["TRITD7Av1G026230.8"]
    results = []
    for left, right, unit in [(reference, alternate, unit) for unit in ("protein", "cds")] + [
        (by_tid[tid], model, "protein")
        for tid in ("TraesCS7A03G0214000.2", "TraesCS4A03G0970700.1", "TRITD4Av1G234280.5")
        for model in (reference, alternate)
    ]:
        stats, _ = alignment_stats(left[unit], right[unit])
        left_s, right_s = left["structure"], right["structure"]
        results.append(dict(left_id=left_s["transcript_id"], right_id=right_s["transcript_id"], unit=unit, **stats,
                            left_exon_count=left_s["exon_count"], right_exon_count=right_s["exon_count"],
                            left_cds_coordinates_phase=left_s["cds_coordinates_phase"],
                            right_cds_coordinates_phase=right_s["cds_coordinates_phase"],
                            left_source=left["translation"]["source_protein"] if unit == "protein" else left["translation"]["source_cds"],
                            right_source=right["translation"]["source_protein"] if unit == "protein" else right["translation"]["source_cds"]))
    return results


def archive_lookup(focus_keys, protein_ids):
    sequence_map, motifs = defaultdict(list), defaultdict(list)
    for row in rows(MAPPING):
        if row["stable_locus_key"] in focus_keys:
            sequence_map[(row["stable_locus_key"], row["transcript_id"])].append(row)
    for row in rows(TREE / "motif_occurrences.tsv"):
        if row["original_id"] in protein_ids:
            motifs[row["original_id"]].append(row)
    return sequence_map, motifs
