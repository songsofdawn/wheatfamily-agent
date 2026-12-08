import sys
import unittest
from pathlib import Path

try:
    import pyhmmer
except ImportError as error:
    raise unittest.SkipTest("需要 Phase 02B 独立环境") from error

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from phase02b_audit import covered_fraction
from phase02b_benchmark import classify_protein


class Phase02BTest(unittest.TestCase):
    def settings(self):
        return {"homology_identity": 40, "homology_reciprocal_coverage": 0.60,
                "homology_score_margin": 12, "competing_hmm_coverage": 0.55, "core_hmm_coverage": 0.60}

    def test_far_architecture_requires_both_non_overlapping_domains(self):
        first = dict(model="PF07993.1", protein_from=12, protein_to=220, hmm_coverage=0.9, passed=True)
        second = dict(model="PF03015.1", protein_from=265, protein_to=470, hmm_coverage=0.9, passed=True)
        paired = classify_protein("A" * 480, [first, second], [], [], {}, {}, {}, self.settings())
        single = classify_protein("A" * 480, [first], [], [], {}, {}, {}, self.settings())
        self.assertEqual((paired["status"], paired["family"]), ("high_confidence", "SDR117E"))
        self.assertEqual(single["status"], "ambiguous")

    def test_competing_domain_and_negative_homology_reject_wide_domain_only(self):
        domain = dict(model="PF01073.1", protein_from=12, protein_to=200, hmm_coverage=0.9,
                      passed=True, domain_bits=55)
        decoy = domain | {"model": "PF00056.1"}
        hit = dict(pident=56, query_id="mdh", query_coverage=0.92, target_coverage=0.89, bitscore=84)
        registry = {"PF01073": {"role": "broad"}, "PF00056": {"role": "confounder"}}
        result = classify_protein("A" * 300, [domain, decoy], [], [hit], registry, {},
                                  {"mdh": {"label": "negative"}}, self.settings())
        self.assertEqual(result["status"], "rejected")

    def test_genomic_hsp_union_does_not_double_count_overlap(self):
        self.assertEqual(covered_fraction([(10, 30), (20, 40), (61, 69)], 100), 0.4)


if __name__ == "__main__":
    unittest.main()

class Phase02BComparisonTest(unittest.TestCase):
    def test_history_and_control_denominators_do_not_count_unhit_genes(self):
        from phase02b_publish import comparisons
        from phase02b_benchmark import METHODS
        observed = [dict(protein_id="p1", gene_id="g1", family="test_family",
                         **{method: True for method in METHODS})]
        gold = [dict(species="At", cohort="historical", mapping_status="sequence_exact",
                     current_gene_ids=gene, family="test_family") for gene in ("g1", "g2")]
        gold.append(dict(species="At", cohort="positive", mapping_status="sequence_exact",
                         current_gene_ids="g2", family="test_family"))
        stages = ("PF00106", "multi_pfam", "family_hmm", "blastp", "combined", "expanded_blast",
                  "expanded_legacy", "sensitive", "auxiliary", "new_family", "negative_blast", "decision", "phylogeny")
        timings = {stage: dict(elapsed_seconds=0.1, peak_rss_mib=1) for stage in stages}
        row = next(r for r in comparisons("At", observed, gold, [], timings) if r["method"] == "improved_combined")
        self.assertEqual((row["historical_recovered"], row["historical_total"]), (1, 2))
        self.assertEqual((row["positive_recovered"], row["positive_total"]), (0, 1))
