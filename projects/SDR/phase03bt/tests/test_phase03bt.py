"""代表选择、归并、策略证据和上游数据的实际交付验证。"""
from collections import Counter, defaultdict
from pathlib import Path
import inspect
import sys
from tempfile import TemporaryDirectory
import unittest

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit import BASE, OUT, ROOT, SPECIES, read_json, sha256, tsv, verify
from compare import ABSENT, ADMITTED, COMPARISON, summarize_strategy
from inventory_run import SCHEMAS, run
from near_similarity import near_pairs
from screening_run import NAMES, RULES, SCREEN
from transcripts import Protein, Transcript, choose, deduplicate, digest, header_value, one_edit, translation
from validate_genomes import fasta_records


class SelectionTests(unittest.TestCase):
    def test_fasta_header_matches_gff_aliases(self):
        header = ["p.CDS1", "pep primary_assembly:Morex:1H:1:9:1 gene:g transcript:t gene_biotype:protein_coding"]
        self.assertEqual(header_value(header, "gene"), "g")
        self.assertEqual(header_value(header, "transcript"), "t")

    def test_annotation_only_and_stable_order(self):
        row = dict(canonical=False, cds_status="complete", cds_length=123, transcript_id="t2",
                   gff_transcript_id="transcript:t2", protein_id="p2")
        official = row | dict(canonical=True, cds_length=120, protein_id="p1")
        partial = official | dict(cds_status="valid_partial", cds_length=240)
        longer_partial = partial | dict(canonical=False, cds_length=270, protein_id="p3")
        for options, expected, method in [
            ([row, official, partial], official, "official_canonical"),
            ([partial, row], row, "longest_complete_cds"),
            ([partial, longer_partial], longer_partial, "longest_valid_cds"),
            ([row | {"transcript_id": "t3"}, row], row, "longest_complete_cds"),
            ([row | {"cds_status": "invalid"}], None, "no_valid_representative"),
        ]:
            self.assertEqual(choose(options), (expected, method))
            self.assertEqual(choose(options[::-1]), (expected, method))
        annotated, _ = choose([row | {"blast_bits": 9999}, official | {"blast_bits": 0}])
        self.assertEqual(annotated["protein_id"], official["protein_id"])
        self.assertEqual(set(inspect.signature(choose).parameters), {"options"})

    def test_incomplete_and_stop_separate(self):
        config = yaml.safe_load((OUT / "config/transcript_selection.yaml").read_bytes())
        tx = Transcript("transcript:t", "t", ("gene:g",), "mRNA", "protein_coding", (), set(), "+", "fixture")
        tx.first_segment = (1, "0")
        self.assertEqual(translation(b"ATGGCATAA", b"MA", tx, config)["cds_status"], "complete")
        self.assertEqual(translation(b"ATGGCA", b"MA", tx, config)["cds_status"], "valid_partial")
        self.assertEqual(translation(b"ATGGCAT", b"MA", tx, config)["cds_status"], "valid_partial")
        self.assertEqual(translation(b"ATGTGAGCATAA", b"M*A", tx, config)["cds_status"], "invalid")
        tx.annotation_flags.add("cds_end_NF")
        self.assertEqual(translation(b"ATGGCATAA", b"MA", tx, config)["cds_status"], "valid_partial")

    def test_generic_workflow_preserves_unmapped_coding_transcript(self):
        with TemporaryDirectory() as directory:
            base = Path(directory)
            gff, cds, protein = (base / file for file in ("input.gff3", "cds.fa", "pep.fa"))
            gff.write_text("\n".join([
                "##gff-version 3",
                "1\tfixture\tgene\t1\t9\t.\t+\t.\tID=gene:g;biotype=protein_coding",
                "1\tfixture\tCDS\t1\t9\t.\t+\t0\tID=CDS:p;Parent=transcript:t",
                "1\tfixture\tmRNA\t1\t9\t.\t+\t.\tID=transcript:t;Parent=gene:g;tag=Ensembl_canonical",
                "1\tfixture\tgene\t21\t29\t.\t+\t.\tID=gene:missing;biotype=protein_coding",
                "1\tfixture\tmRNA\t21\t29\t.\t+\t.\tID=transcript:missing;Parent=gene:missing;biotype=protein_coding",
            ]) + "\n", encoding="ascii")
            cds.write_text(">t cds gene:g transcript:t\nATGGCATAA\n", encoding="ascii")
            protein.write_text(">p pep gene:g transcript:t\nMA\n", encoding="ascii")
            run({"fixture": dict(gff3=gff, cds=cds, protein=protein)}, base / "results")
            selected = list(tsv(base / "results/representative/representative_transcripts.tsv"))
            self.assertEqual([r["selection_rule"] for r in selected], ["official_canonical", "no_valid_representative"])
            relations = list(tsv(base / "results/inventory/gene_transcript_mapping.tsv"))
            self.assertEqual([r["mapping_status"] for r in relations], ["mapped", "coding_without_protein"])

    def test_exact_dedup_across_genes_and_near_reporting(self):
        sequences = {"p1": Protein(b"MA", {"t1"}, {"g1"}), "p2": Protein(b"MA", {"t2"}, {"g2"}),
                     "p3": Protein(b"MG", {"t3"}, {"g1"}), "p4": Protein(b"MA*", {"t4"}, {"g1"})}
        groups = deduplicate(sequences)
        self.assertEqual(groups[digest(b"MA")], ["p1", "p2"])
        self.assertEqual({next(iter(sequences[pid].genes)) for pid in groups[digest(b"MA")]}, {"g1", "g2"})
        self.assertEqual(len(groups), 3)
        for first, second, result in [(b"MA", b"MG", True), (b"MA", b"MA", False), (b"MA", b"MGA", True),
                                      (b"MA", b"GAH", False), (b"MA", b"MAAAA", False)]:
            self.assertEqual(one_edit(first, second), result)
        example = [(str(i), s) for i, s in enumerate((b"A", b"AG", b"AT", b"AGA", b"GAG", b"TGT", b"AGAT"))]
        from itertools import combinations
        expected = {frozenset((a, b)) for (a, x), (b, y) in combinations(example, 2) if one_edit(x, y)}
        observed = list(near_pairs(example))
        self.assertEqual(len(observed), len(expected))
        self.assertEqual({frozenset((a, b)) for a, b, _ in observed}, expected)


class DeliveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.snapshot = yaml.safe_load((OUT / "config/v03_execution_snapshot.yaml").read_bytes())
        cls.by_species = defaultdict(list)
        cls.mappings = defaultdict(dict)
        cls.no_protein = Counter()
        for row in tsv(OUT / "inventory/gene_transcript_mapping.tsv"):
            if row["mapping_status"] == "mapped":
                cls.mappings[row["species"]][row["protein_id"]] = (row["gene_id"], row["transcript_id"], row["gff_transcript_id"])
            elif row["transcript_id"] and not row["protein_id"]:
                cls.no_protein[row["species"]] += 1
        for row in tsv(OUT / "representative/representative_transcripts.tsv"):
            cls.by_species[row["species"]].append(row)

    def test_historical_hashes_and_snapshot(self):
        self.assertGreater(verify(), 300)
        self.assertEqual(sha256(OUT / "config/v03_execution_snapshot.yaml"), sha256(BASE / "config/v03_execution_snapshot.yaml"))
        self.assertEqual(self.snapshot["rule_values"], RULES)


def species_test(sid):
    def test(self):
        folder = SCREEN / NAMES[sid]
        rep = self.by_species[sid]
        loci = {r["gene_id"] for r in rep}
        self.assertEqual(len(loci), len(rep))
        proteins = {r["protein_id"] for r in rep if r["protein_id"]}
        with (OUT / "inventory/gene_transcript_mapping.tsv").open(encoding="utf-8") as handle:
            self.assertEqual(handle.readline().strip().split("\t"), SCHEMAS["inventory/gene_transcript_mapping"].split())
        inv = next(r for r in tsv(OUT / "inventory/transcript_inventory.tsv") if r["species"] == sid)
        self.assertEqual(len(self.mappings[sid]), int(inv["protein_ids"]))
        self.assertGreater(self.no_protein[sid], 0)
        for r in rep:
            if r["protein_id"]:
                self.assertEqual(self.mappings[sid][r["protein_id"]], (r["gene_id"], r["transcript_id"], r["gff_transcript_id"]))
                self.assertEqual(r["representative_status"] == "provisional", r["cds_status"] == "valid_partial")
            else:
                self.assertEqual(r["representative_status"], "no_valid_representative")
        fasta = {h[0].split("|", 1)[1]: seq for h, seq in fasta_records(OUT / "representative/representative_proteins.fasta")
                 if h[0].startswith(sid + "|")}
        self.assertEqual(fasta.keys(), proteins)
        aliases, unique_genes = set(), defaultdict(set)
        for row in tsv(OUT / "inventory/protein_sequence_dedup.tsv"):
            if row["species"] != sid:
                continue
            pid = row["protein_id"]
            self.assertNotIn(pid, aliases)
            aliases.add(pid)
            self.assertEqual(self.mappings[sid][pid], (row["gene_id"], row["transcript_id"], row["gff_transcript_id"]))
            unique_genes[row["sequence_sha256"]].add(row["gene_id"])
            if pid in fasta:
                self.assertEqual(digest(fasta[pid]), row["sequence_sha256"])
        self.assertEqual(aliases, self.mappings[sid].keys())
        dedup = next(r for r in tsv(OUT / "inventory/dedup_summary.tsv") if r["species"] == sid)
        self.assertEqual(sum(len(gids) > 1 for gids in unique_genes.values()), int(dedup["cross_gene_groups"]))
        self.assertEqual(len(unique_genes), int(dedup["unique_sequences"]))
        near = next(r for r in tsv(OUT / "inventory/near_sequence_summary.tsv") if r["species"] == sid)
        self.assertEqual(near["within_gene_pair_occurrences"], dedup["near_within_gene_distinct_pairs"])
        self.assertEqual(int(near["one_edit_pairs"]), int(near["substitution"]) + int(near["indel"]))
        b = read_json(folder / "strategy_b_search/search_status.json")
        self.assertEqual(b["snapshot_sha256"], sha256(OUT / "config/v03_execution_snapshot.yaml"))
        self.assertEqual(b["target_proteins"], len(proteins))
        self.assertEqual(read_json(folder / "replay_receipt.json")["rules"], RULES)
        for pair in read_json(folder / "strategy_b_search/blast_commands.json").values():
            args = pair[1]
            self.assertEqual(float(args[args.index("-evalue")+1]), RULES["blast_reporting_evalue"])
            self.assertEqual(int(args[args.index("-max_target_seqs")+1]), len(proteins))
        files = {"a":BASE / "results" / sid / "final_classification.tsv",
                 "b":folder / "strategy_b/final_classification.tsv", "c":folder / "strategy_c_loci.tsv"}
        saved = {}
        for label, path in files.items():
            rows = list(tsv(path))
            self.assertEqual(len(rows), len({r["gene_id"] for r in rows}))
            saved[label] = {r["gene_id"]: r for r in rows}
        table = [r for r in tsv(COMPARISON / "gene_level_strategy_comparison.tsv") if r["species"] == sid]
        self.assertEqual(loci, {r["gene_id"] for r in table})
        self.assertEqual(len(table), len(loci))
        booleans = ("a_isoform_family_conflict", "c_isoform_family_conflict", "historical_conflicting_assignment",
                    "b_conflicting_assignment", "c_conflicting_assignment", "c_rescued_admitted")
        for r in table:
            for label, indexed in saved.items():
                source = indexed.get(r["gene_id"], {})
                self.assertEqual(r[label+"_status"], source.get("identity_status", ABSENT))
                self.assertEqual(r[label+"_family"], source.get("family_call", "NA"))
            for key in booleans:
                r[key] = r[key] == "True"
        queue = [r for r in tsv(COMPARISON / "manual_review_queue.tsv") if r["species"] == sid]
        expected_queue = {r["gene_id"] for r in table if (r["a_status"] != ABSENT and r["b_status"] == ABSENT)
                          or (r["a_status"] in ADMITTED and r["b_status"] not in ADMITTED)}
        self.assertEqual(expected_queue, {r["gene_id"] for r in queue})
        for r in queue:
            r["any_alternative_full_core"] = r["any_alternative_full_core"] == "True"
            for pid in filter(None, r["direct_alternative_proteins"].split(";")):
                self.assertEqual(self.mappings[sid][pid][0], r["gene_id"])
                self.assertNotIn(pid, proteins)
        output = [r for r in tsv(COMPARISON / "strategy_summary.tsv") if r["species"] == sid]
        self.assertEqual(output, [{k: str(v) for k, v in r.items()} for r in summarize_strategy(sid, table, queue)])

    return test


for species in SPECIES:
    setattr(DeliveryTests, f"test_deliverables_{species}", species_test(species))


if __name__ == "__main__":
    unittest.main()
