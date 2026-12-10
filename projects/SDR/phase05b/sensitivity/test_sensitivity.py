"""真实数据回归与边界判定。"""

from collections import Counter
import unittest

from analyze_cohorts import aligned_delta, architecture, load
from compute_structure import EXPANSION, KEY, NA, rows


class StructureResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.members = load("cohort_membership")
        cls.new = {r[KEY] for r in cls.members if r["in_P_only"]=="True"}
        cls.strict = {r[KEY] for r in cls.members if r["in_S"]=="True"}

    def test_cohort_unique_and_nested(self):
        self.assertEqual(len(self.members),393)
        self.assertEqual(len(self.new),77)
        self.assertEqual(len(self.strict),316)
        self.assertFalse(self.new&self.strict)
        self.assertTrue(all(r["common_model_differences"]==NA for r in self.members))

    def test_strict_reuse(self):
        archived = {r[KEY]:r for r in rows(EXPANSION/"locus_features.tsv")}
        for r in load("locus_features"):
            if r[KEY] in self.strict:
                self.assertEqual({k:r[k] for k in archived[r[KEY]]},archived[r[KEY]])
                self.assertEqual(r["record_origin"],"05B-2")

    def test_incremental_models(self):
        models = [r for r in load("isoform_features") if r[KEY] in self.new]
        self.assertEqual(len(models),233)
        self.assertEqual(len({r["transcript_key"] for r in models}),233)
        self.assertTrue(all(r["cds_exact"]=="True" for r in models))
        self.assertEqual(sum(r["protein_exact"]=="True" for r in models),230)
        eligible = [r for r in load("analysis_eligibility") if r[KEY] in self.new]
        self.assertEqual({r[KEY] for r in eligible},self.new)
        self.assertTrue(all(r["chromosome_analysis_eligible"]=="True" for r in eligible))
        self.assertEqual(sum(r["codon_analysis_eligible"]=="True" for r in eligible),30)

    def test_reasons_and_subgroups(self):
        data = load("strict_exclusion_reasons")
        self.assertEqual({r[KEY] for r in data},self.new)
        self.assertTrue(all(r["frozen_gate_reproduced"]=="True" for r in data))
        special = [r for r in data if r["species_id"] in ("Tdic","Aet") and r["SDR_family"]=="SDR368C"]
        self.assertEqual(Counter(r["species_id"] for r in special),{"Tdic":4,"Aet":2})
        self.assertTrue(all("model_not_confirmed_complete" in r["reasons"] for r in special))

    def test_strict_pair_reconciliation(self):
        all_pairs = load("isoform_pair_sensitivity")
        er = [r for r in all_pairs if r["in_S"]=="True" and r["pair"]=="E-R"]
        fields = ("id_changed","protein_sequence_changed","exon_count_changed","protein_length_changed")
        self.assertEqual([sum(r[k]=="True" for r in er) for k in fields],[62,58,41,55])
        te = [r for r in all_pairs if r["pair"]=="T-E" and r["protein_sequence_changed"]=="True"]
        self.assertEqual(Counter(r["SDR_family"] for r in te),{"SDR114C":22,"SDR117E":24,"SDR119C":10})

    def test_group_membership_counts(self):
        data = load("orthogroup_structure_comparison")
        self.assertEqual(Counter(r["cohort"] for r in data),{"strict":187,"provisional":227})
        for name,n in (("strict",316),("provisional",393)):
            group = [u for r in data if r["cohort"]==name for u in r["members"].split(";")]
            self.assertEqual(len(group),n)
            self.assertEqual(len(set(group)),n)

    def test_nested_denominators(self):
        data = {(r["cohort"],r["species_id"],r["family"]):r for r in load("cohort_comparison")}
        for k,a in data.items():
            if k[0]!="S":
                continue
            b,c = (data[t,*k[1:]] for t in ("P","P-only"))
            self.assertTrue(all(a[x]==b[x]==c[x] for x in ("coding_loci","span_bp")))
            self.assertEqual(int(a["frozen_species_family_loci"])+int(c["frozen_species_family_loci"]),
                             int(b["frozen_species_family_loci"]))

    def test_alignment_and_unknown_domain(self):
        self.assertEqual(architecture({"domain_status":"evidence_unavailable"}),NA)
        self.assertEqual(architecture({"domain_status":"not_detected_in_archived_search","ga_domains":NA}),"no_GA_hit")
        r = aligned_delta("TACQ","MMTACQ")
        self.assertEqual(r["identical_residues"],4)
        self.assertTrue(r["gap_segments_0based"].startswith("N:"))


if __name__=="__main__":
    unittest.main(verbosity=2)
