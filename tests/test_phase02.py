import io
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory
import unittest

try:
    from pyhmmer.easel import Alphabet, TextSequence
    from pyhmmer.plan7 import Background, Builder
except ImportError as error:
    raise unittest.SkipTest("需要 Phase 02 独立环境") from error

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from families.build_reference_catalog import map_member
from families.classify_candidates import classify
from families.rebuild_models import select_seeds
from families.run_hmm_search import digital, run_hmm
from families.select_representatives import representatives


class Phase02Test(unittest.TestCase):
    def test_sequence_mapping_has_precedence_over_one_to_many_cross_reference(self):
        related = {"p1": [{"gene_id": "g1"}], "p2": [{"gene_id": "g2"}]}
        genes = {"g1": {"p1"}, "g2": {"p2"}}
        mapped = map_member("SEQ", "old", "legacy", genes.keys(), related, genes, {"SEQ": {"p1"}})
        self.assertEqual(mapped[:3], ({"g1"}, {"p1"}, "sequence_exact"))
        conflicting = map_member("SEQ", "old", "legacy", {"g2"}, related, genes, {"SEQ": {"p1"}})
        self.assertEqual(conflicting[2], "conflicting")
        ambiguous = map_member("SEQ", "old", "legacy", set(), related, genes, {"SEQ": {"p1", "p2"}})
        self.assertEqual(ambiguous[2], "one_to_many")

    def test_training_excludes_target_sequence_and_known_control_locus(self):
        rows = [dict(species="At", cohort="historical", current_gene_ids=f"g{i}", current_protein_ids=f"p{i}",
                     family="SDR1E", mapping_status="protein_id_exact", record_id=str(i)) for i in range(3)]
        rows.append(dict(species="At", cohort="positive", current_gene_ids="g1"))
        seeds = select_seeds(rows, "At", {"p0": "ABC", "p1": "AAA", "p2": "DDD"}, {"rice": "ABC"})
        self.assertEqual(seeds, {"SDR1E": {"DDD": ("g2", "p2", "2")}})

    def test_isoforms_rank_within_gene_and_identical_sequences_do_not_merge_genes(self):
        rules = {"representative_translation_states": ["exact"]}
        base = dict(confidence="probable", sequence_integrity="no_detected_disruption", translation_status="exact",
                    biotype="protein_coding", catalytic_motif="NA", domain_bits=50)
        rows = [base | dict(gene_id="g1", protein_id="p1", transcript_id="t1", hmm_coverage=0.8, length=600),
                base | dict(gene_id="g1", protein_id="p2", transcript_id="t2", hmm_coverage=1.0, length=300),
                base | dict(gene_id="g2", protein_id="p3", transcript_id="t3", hmm_coverage=1.0, length=300)]
        selected = representatives(rows, rules)
        self.assertEqual([r["protein_id"] for r in selected], ["p2", "p3"])
        self.assertEqual([r["candidate_isoforms"] for r in selected], [2, 1])

    def test_pyhmmer_real_search_ga_score_requirements(self):
        random_source = random.Random(42)
        sequence = "".join(random_source.choices("ACDEFGHIKLMNPQRSTVWY", k=180))
        alphabet = Alphabet.amino()
        query = TextSequence(name="model", sequence=sequence).digitize(alphabet)
        model, _, _ = Builder(alphabet).build(query, Background(alphabet))
        targets = digital({"p1": sequence})
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            # 使用真实 PyHMMER 序列与域搜索来核对 GA 两个分值。
            model.cutoffs.gathering = (1, 1)
            passed = run_hmm([model], targets, directory, "loose", 1, 10, gathering=True)
            model.cutoffs.gathering = (1, 10000)
            failed = run_hmm([model], targets, directory, "strict", 1, 10, gathering=True)
            self.assertTrue(any(row["passed"] for row in passed))
            self.assertTrue(failed)
            self.assertFalse(any(row["passed"] for row in failed))
            self.assertGreaterEqual(passed[0]["hmm_coverage"], 0.99)
            buffer = io.BytesIO()
            model.write(buffer)
            self.assertTrue(buffer.getvalue().startswith(b"HMMER3"))

    def test_high_confidence_needs_overlapping_support_and_nonclassical_motif_is_optional(self):
        sequence = "A" * 100
        mapping = {"p": [dict(gene_id="g", translation_status="exact")]}
        hit = dict(protein_id="p", model="PF01370.1", passed=True, protein_from=5, protein_to=50,
                   domain_bits=67, hmm_coverage=1.0)
        blast = dict(protein_id="p", query_id="q", passed=True, bitscore=100, sstart=20, send=60)
        rules = {"classical_motifs": {"cofactor": "TG...G.G", "catalytic": "Y...K"}}
        models = {"PF01370": {"role": "broad", "integrated": "IPR001509"}}
        rows = classify({"p": sequence}, mapping, [], [hit], [], [blast], models, {}, {"q": "SDR108E"}, rules)
        self.assertEqual((rows[0]["confidence"], rows[0]["catalytic_motif"]), ("high_confidence", "NA"))
        disjoint = blast | {"sstart": 70, "send": 100}
        rows = classify({"p": sequence}, mapping, [], [hit], [], [disjoint], models, {}, {"q": "SDR108E"}, rules)
        self.assertEqual(rows[0]["confidence"], "ambiguous")


if __name__ == "__main__":
    unittest.main()
