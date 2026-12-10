"""先导的合成边界测试和真实结果回归。"""

import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from pilot_inputs import OUT, COMPLEMENT, Feature, count_coding, rebuild_cds, rows, scan_genome, translate


def result(name):
    return list(rows(OUT / f"{name}.tsv"))


def feature(lo, hi, phase, strand):
    return Feature("test", "CDS", lo, hi, strand, phase, {})


class PilotTests(unittest.TestCase):
    def test_split_codon_on_both_strands(self):
        plus = b"ATGACCCCAATAA"
        minus = plus.translate(COMPLEMENT)[::-1]
        first, second = [feature(1, 4, "0", "+"), feature(9, 13, "2", "+")], [
            feature(1, 5, "2", "-"), feature(10, 13, "0", "-"),
        ]
        for strand, sequence, parts in (("+", plus, first), ("-", minus, second)):
            with self.subTest(strand=strand):
                cds, phase = rebuild_cds(parts, strand, sequence, 1)
                self.assertEqual(cds, b"ATGAAATAA")
                self.assertEqual(phase, ["0", "2"])
                self.assertEqual(translate(cds), b"MK*")
        wrong = [feature(1, 4, "0", "+"), feature(9, 13, "0", "+")]
        cds, expected = rebuild_cds(wrong, "+", plus, 1)
        self.assertEqual(len(cds) % 3, 0)
        self.assertNotEqual(expected, [part.phase for part in wrong])

    def test_fastas_stream_window_and_header_across_chunks(self):
        size = 4 * 1024 * 1024
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "small_fixture.fa.gz"
            with gzip.open(path, "wb") as handle:
                handle.write(b">chr1\n" + b"A" * (size - 2) + b"\n>scaffold7 note\nAC\nGTN\n")
            lengths, windows = scan_genome(path, {"chr1": [(size - 3, size - 2, "right_end")],
                                                 "scaffold7": [(2, 5, "unplaced")]})
        self.assertEqual(lengths, {"chr1": size - 2, "scaffold7": 5})
        self.assertEqual(windows, {"right_end": b"AA", "unplaced": b"CGTN"})

    def test_denominator_counts_gene_once_and_requires_official_ids(self):
        genes = {"g1": ("7A", "+"), "g2": ("7A", "+"), "g3": ("2A", "-")}
        transcripts = {f"tx:{i}": (f"t{i}", [p], seqid, strand)
                       for i, (p, seqid, strand) in enumerate([("g1", "7A", "+"), ("g1", "7A", "+"),
                                                              ("g2", "7A", "+"), ("g3", "2A", "-")], 1)}
        links = {f"tx:{i}": {(seqid, strand, f"p{i}", True)}
                 for i, (tid, parents, seqid, strand) in enumerate(transcripts.values(), 1)}
        lengths, accepted = count_coding(genes, transcripts, links, {"t1", "t2", "t3"}, {"p1", "p2", "p4"})
        self.assertEqual(lengths, {"7A": 1})
        self.assertEqual(accepted, {"g1"})

    def test_real_isoform_inventory_and_gff_model_mapping(self):
        sizes = {row["gene_id"]: int(row["observed_isoforms"]) for row in result("locus_mapping")}
        self.assertEqual(sizes, {"TraesCS4A03G0970700": 4, "TraesCS7A03G0214000": 2, "TRITD4Av1G234280": 11,
                                 "TRITD7Av1G026230": 11, "TuG1812S0002700900.01": 1})
        isoforms = result("isoform_structure")
        self.assertEqual(len(isoforms), sum(sizes.values()))
        self.assertEqual(len({r["gff_transcript_id"] for r in isoforms}), len(isoforms))
        self.assertTrue(all(r["coordinate_check"] == r["id_check"] == "True" for r in isoforms))
        self.assertTrue(all(row["mapping_pass"] == "True" for row in result("locus_mapping")))

    def test_real_phase_and_translation(self):
        rebuilt = result("cds_reconstruction_audit")
        translations = result("protein_translation_audit")
        self.assertEqual(len(rebuilt), len(translations))
        self.assertTrue(all(r["exact_cds"] == r["phase_continuous"] == "True" for r in rebuilt))
        self.assertTrue(all(r["exact_protein"] == r["official_cds_translation_match"] == "True" for r in translations))
        negative = [r for r in rebuilt if r["gene_id"] == "TRITD4Av1G234280"]
        self.assertEqual(len(negative), 11)
        self.assertTrue(all(r["strand"] == "-" and int(r["split_codon_junctions"]) > 0 for r in negative))
        for row in negative:
            starts = [int(item.split("-")[0]) for item in row["cds_coordinates_phase"].split(";")]
            self.assertEqual(starts, sorted(starts, reverse=True))

    def test_real_tree_tips_include_the_alternative_td_7a_model(self):
        tips = {r["tip_id"]: r for r in result("tree_tip_reconciliation")}
        self.assertEqual(set(tips), {"L014", "L026", "L055", "L064"})
        self.assertTrue(all(r["aligned_matches_input"] == r["tree_file_has_tip"] ==
                            r["input_matches_official_tree"] == r["member_hash_matches"] == "True" for r in tips.values()))
        self.assertEqual({k for k, row in tips.items() if row["input_matches_official_evidence"] == "False"}, {"L064"})
        self.assertEqual(tips["L064"]["original_id"], "TRITD7Av1G026230.1")
        self.assertEqual(tips["L064"]["evidence_protein_id"], "TRITD7Av1G026230.8")
        self.assertEqual(tips["L064"]["status"], "historical_tree_isoform_differs")

    def test_real_td_7a_differences_and_domain_models(self):
        compared = [r for r in result("isoform_pair_differences")
                    if r["left_id"] == "TRITD7Av1G026230.1" and r["right_id"] == "TRITD7Av1G026230.8"]
        self.assertEqual({r["unit"] for r in compared}, {"protein", "cds"})
        for row in compared:
            self.assertNotEqual(row["left_sha256"], row["right_sha256"])
            self.assertEqual(int(row["global_alignment_columns"]),
                             sum(int(row[key]) for key in ("identities", "substitutions", "gap_columns")))
        motifs = {r["protein_id"]: r for r in result("motif_domain_evidence")}
        for suffix in ("1", "8"):
            row = motifs[f"TRITD7Av1G026230.{suffix}"]
            self.assertEqual(row["archived_sequence_identity"], "True")
            self.assertEqual(row["far_pair"], "True")
            self.assertIn("PF07993.20:", row["domain_slice_sha256"])
            self.assertIn("PF03015.26:", row["domain_slice_sha256"])
        self.assertNotEqual(motifs["TRITD7Av1G026230.1"]["archived_tree_motifs"], "NA")
        self.assertEqual(motifs["TRITD7Av1G026230.8"]["archived_tree_motifs"], "NA")
        self.assertEqual(motifs["TRITD7Av1G026230.1"]["phase04d_same_isoform_pfam_match"], "True")
        self.assertEqual(motifs["TRITD7Av1G026230.8"]["phase04d_same_isoform_pfam_match"], "NA")
        self.assertEqual(sum(r["phase04d_same_isoform_pfam_match"] == "True" for r in motifs.values()), 4)

    def test_actual_chromosome_groups_and_unplaced_boundary(self):
        table = result("chromosome_denominators")
        for species, expected_count in (("Ta", 21), ("Td", 14)):
            data = {kind: [r for r in table if r["species_id"] == species and r["group_type"] == kind]
                    for kind in ("total", "chromosome", "subgenome", "unplaced", "organelle")}
            self.assertEqual(len(data["chromosome"]), expected_count)
            self.assertTrue(all(r["chromosome_length_check"] == "FASTA_and_ENA" for r in data["chromosome"]))
            for column in ("span_bp", "mapped_protein_coding_genes", "focal_loci"):
                def summed(kind):
                    return sum(int(r[column]) for r in data[kind])
                self.assertEqual(summed("chromosome"), summed("subgenome"))
                self.assertEqual(summed("total"), summed("chromosome") + summed("unplaced") + summed("organelle"))
            self.assertEqual(int(data["total"][0]["focal_loci"]), 2)
        edge = next(row for row in result("locus_mapping") if row["species_id"] == "Tu")
        self.assertEqual((edge["chromosome"], edge["subgenome"], edge["tree_tip_id"]),
                         ("TuUngrouped_contig_6377", "NA", "NA"))
        self.assertEqual(edge["role"], "unplaced_edge_control")
        self.assertNotIn("Tu", {r["species_id"] for r in table})

    def test_protected_historical_files_and_delivery_scope(self):
        allowed = {"projects/SDR/phase05a/Phase05A_Handoff.md"}
        baseline = "90df8011ac8fafd2773d911dbd69bc52beaa6f10"
        changed = subprocess.check_output(["git", "diff", "--name-only", baseline, "--"], text=True).splitlines()
        self.assertTrue(all(p in allowed or p.startswith("projects/SDR/phase05b/") for p in changed), changed)
        tracked = subprocess.check_output(["git", "ls-files", "projects/SDR/phase05/"], text=True).splitlines()
        self.assertEqual(len(tracked), 5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
