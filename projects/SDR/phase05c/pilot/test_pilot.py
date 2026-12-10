"""用真实回执和独立合成输入核验边界。"""

from collections import Counter
from itertools import cycle, islice
from random import Random
import unittest

from codon_alignment import CODONS, backtranslate, compare_codons, fasta, output_fasta, validated_cds
from estimate_rates import classify, estimate_case, run_paml
from pilot_common import *


def synthetic():
    rng = Random(713)
    pool = tuple(CODONS)
    base = ["ATG",*rng.choices(pool,k=419)]
    a = "".join(base)
    picked = [i for i in range(1,len(base)) if base[i] in ("GCT","GCC","AAA","AAG","TTT","TTC")]
    synonym = {"GCT":"GCC","GCC":"GCT","AAA":"AAG","AAG":"AAA","TTT":"TTC","TTC":"TTT"}
    nonsyn = {"GCT":"GAT","GCC":"GAC","AAA":"GAA","AAG":"GAG","TTT":"TAT","TTC":"TAC"}
    assert len(picked)>12
    def changes(choices):
        edited = base[:]
        for i,m in choices:
            edited[i] = m[base[i]]
        return "".join(edited)
    high = "".join(["ATG",*rng.choices(pool,k=419)])
    sample = dict(identical=a,only_synonymous=changes((i,synonym) for i in picked[:12]),
                  only_nonsynonymous=changes((i,nonsyn) for i in picked[:12]),
                  mixed=changes([(i,synonym) for i in picked[:6]]+[(i,nonsyn) for i in picked[6:12]]),
                  very_low_synonymous=changes([(picked[0],synonym)]),saturation=high)
    path = OUT/"synthetic"
    path.mkdir(exist_ok=True)
    out = []
    for name,b in sample.items():
        q = compare_codons(list(zip([a[i:i+3] for i in range(0,len(a),3)],[b[i:i+3] for i in range(0,len(b),3)],strict=True)))
        q.update(pair_id=name,scenario="synthetic_only",identical_comparable_CDS=str(a==b))
        data = {"A":a,"B":b}
        output_fasta(path/name/"codon_alignment_filtered.fasta",data)
        r,_ = estimate_case(data,q,path/name/"estimators")
        out.extend(r)
    table("synthetic/test_method_diagnostics",out)
    return out


class TrueData(unittest.TestCase):
    def test_counts(self):
        registry = get("normalized_pair_registry")
        records = get("pair_source_evidence")
        self.assertEqual(len(records),9720)
        self.assertEqual(len({r["pair_key"] for r in records}),2690)
        self.assertEqual(len(registry),2690)
        self.assertEqual(sum(r["both_models_qc"]=="True" for r in registry),2053)
        self.assertEqual(Counter(r["layer"] for r in registry if r["strict_04D"]=="True"),{"A":521,"B":125,"C":922})

    def test_version_membership(self):
        comparison = get("version_reconciliation")
        self.assertEqual(Counter(r["status"] for r in comparison if r["cohort"]=="strict"),
                         {"shared_stable":1542,"classification_change":3,"04D_only":23})
        self.assertEqual(sum(r["relationship_04A"]!=NA and r["both_models_qc"]=="True" for r in comparison
                             if r["cohort"]=="provisional"),2025)

    def test_tree_special(self):
        a = get("tree_sensitive_pair_audit")
        self.assertEqual(len({r["pair_id"] for r in a}),27)
        self.assertEqual(Counter(r["relationship_04D"] for r in a),
                         {"collinear_multicopy_review":13,"collinear_tree_discordance_review":4,
                          "collinear_orthology_candidate":8,"homeolog_collinear_candidate":1,"proximal_paralog_candidate":1})
        self.assertTrue(all(r["E_tree_source"]!=NA for r in a))

    def test_frozen_selection(self):
        selection = get("pilot_pair_selection")
        receipt = load_json(OUT/"selection_freeze.json")
        self.assertEqual(len({r["pair_id"] for r in selection}),24)
        self.assertEqual({r["family"] for r in selection},set(FAMILIES))
        self.assertEqual({r["focal_id"] for r in selection}-{NA},set(FOCAL_PAIRS.values()))
        self.assertEqual(sha_file(OUT/"pilot_pair_selection.tsv"),receipt["selected_sha256"])
        self.assertEqual(sha_file(OUT/"pilot_selection_rules.md"),receipt["rules_sha256"])
        self.assertTrue(any(r["provisional_only_endpoint"]=="True" for r in selection))

    def test_all_fasta_alignment_receipts(self):
        qcs = get("codon_alignment_qc")
        self.assertEqual(len(qcs),36)
        for q in qcs:
            self.assertEqual(q["backtranslation_ok"],"True")
            p = ROOT/q["run_dir"]
            raw = fasta(p/"codon_alignment_raw.fasta")
            clean = fasta(p/"codon_alignment_filtered.fasta")
            processed = fasta(p/"processed_CDS.fasta")
            for label in ("A","B"):
                self.assertEqual(raw[label].replace("-",""),processed[label])
                self.assertEqual(len(clean[label]),int(q["effective_codons"])*3)
                self.assertTrue(all(clean[label][i:i+3] in CODONS for i in range(0,len(clean[label]),3)))

    def test_rates_use_qc_and_preserve_identity(self):
        q = {(r["pair_id"],r["scenario"]):r for r in get("codon_alignment_qc")}
        rates = get("pairwise_rates")
        self.assertEqual(len(rates),99)
        for r in rates:
            src = q[r["pair_id"],r["scenario"]]
            self.assertIn(src["pair_codon_qc"],{"main_grid_pass","diagnostic_grid_only"})
            if src["identical_comparable_CDS"]=="True":
                self.assertEqual(r["Ka_Ks"],NA)
            if r["estimate_extracted"]=="True":
                self.assertNotEqual(r["dN"],NA)
                self.assertNotEqual(r["dS"],NA)
            else:
                self.assertIn("estimation_or_parser_failure",r["rate_flags"])
                self.assertTrue(r["error"]!=NA)
                if r["log_file"]!=NA:
                    self.assertTrue((ROOT/r["log_file"]).exists())

    def test_no_se_boundary_confirmation(self):
        case = OUT/"runs/P2003/E/codon_alignment_filtered.fasta"
        seq = fasta(case)
        self.assertEqual(seq["A"],seq["B"])
        target = OUT/"diagnostics/codeml_boundary_replay/no_SE_confirmation"
        result = run_paml("codeml",target,seq,(2.,.4),get_se=0)
        result = classify(result,dict(identical_comparable_CDS="True",shortest_path_synonymous=0))
        dump(target/"receipt.json",result)
        self.assertTrue(result["estimate_extracted"],result)
        self.assertEqual(result["exit_code"],0)
        self.assertIsNone(result["Ka_Ks"])


class EdgeCases(unittest.TestCase):
    def test_complete_gap_backtranslation(self):
        cds = validated_cds("ATGGCCTAA","MA")
        self.assertEqual(backtranslate("M-A",cds),["ATG","---","GCC"])
        self.assertRaises(ValueError,backtranslate,"M-K",cds)

    def test_frameshift_stop_ambiguity(self):
        for bad in ("ATGGCCTTAA","ATGTAGGCCTAA","ATGNNNTAA"):
            with self.subTest(cds=bad):
                with self.assertRaises(ValueError):
                    validated_cds(bad,"MA")

    def test_boundaries(self):
        q = dict(identical_comparable_CDS="False",shortest_path_synonymous=0)
        r = classify(dict(dN=.1,dS=0.,estimate_extracted=True),q)
        self.assertIsNone(r["Ka_Ks"])
        self.assertIn("zero_dS_with_changes",r["rate_flags"])
        q["shortest_path_synonymous"] = 3
        r = classify(dict(dN=.2,dS=3.1,estimate_extracted=True),q)
        self.assertIn("high_dS",r["rate_flags"])
        r = classify(dict(dN=0.0,dS=.001,estimate_extracted=True),q)
        self.assertIn("low_dS",r["rate_flags"])

    def test_synthetic_method_diagnostics(self):
        actual = synthetic()
        counts = Counter(r["pair_id"] for r in actual)
        self.assertEqual(len(counts),6)
        self.assertTrue(all(v==3 for v in counts.values()))
        protected = [r for r in actual if r["pair_id"] in ("identical","only_nonsynonymous")]
        self.assertTrue(all(r["Ka_Ks"] is None for r in protected))
        self.assertTrue(any("high_dS" in r["rate_flags"] or "saturation" in r["rate_flags"] or
                            not r["estimate_extracted"] for r in actual if r["pair_id"]=="saturation"))


if __name__=="__main__":
    unittest.main(verbosity=2)
