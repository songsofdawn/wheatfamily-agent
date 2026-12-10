"""验证实际树、叶集合、固定参数和配对掩蔽。"""

from collections import Counter
from io import StringIO
import json
import unittest

from Bio import Phylo
from analyze_trees import cut, splits
from run_trees import FOCAL, OUT, ROOT, fasta, rows, sha_file, sha_text, ungap


class TreeResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = {(r["family"],r["scenario"]):r for r in rows(OUT/"tree_scenario_manifest.tsv")}
        cls.tips = list(rows(OUT/"tree_input_reconciliation.tsv"))

    def test_fixed_parameters_and_tree_identity(self):
        self.assertEqual(Counter(r["status"] for r in self.manifest.values()),{"COMPLETE":10,"ARCHIVE":4})
        for (family,scenario),r in self.manifest.items():
            path = ROOT/r["path"]
            ms = fasta(path/"alignment.fasta")
            seq = fasta(path/"input.fasta")
            tree = Phylo.read(path/"ml.treefile","newick")
            self.assertEqual({t.name for t in tree.get_terminals()},seq.keys())
            self.assertEqual(len(ms),int(r["tips"]))
            self.assertEqual(len(splits(tree)[0]),len(ms)-3)
            if r["mode"]!="matched_mask":
                self.assertEqual(ungap(ms),seq)
            if r["status"]=="COMPLETE":
                plan = json.loads((path/"plan.json").read_text(encoding="utf8"))
                settings = plan["iqtree"]
                for flag,value in (("-m",r["model"]),("-alrt","1000"),("-B","1000"),("-seed","31523"),("-T","2")):
                    self.assertEqual(settings[settings.index(flag)+1],value)
                self.assertEqual(sha_file(path/"alignment.fasta"),r["alignment_sha256"])
                self.assertEqual(sha_file(path/"ml.treefile"),r["tree_sha256"])
                self.assertTrue((path/"ml.log").exists())

    def test_actual_single_and_full_replacements(self):
        for (family,scenario),manifest in self.manifest.items():
            original = fasta(ROOT/self.manifest[family,"archive"]["path"]/"input.fasta")
            actual = fasta(ROOT/manifest["path"]/"input.fasta")
            self.assertEqual(original.keys(),actual.keys())
            replacements = {tip for tip in actual if original[tip]!=actual[tip]}
            self.assertEqual(len(replacements),int(manifest["replaced"]))
            if scenario in ("A3","A4_single"):
                self.assertEqual(replacements,{FOCAL})
            elif scenario=="evidence":
                eligible = {r["tip_id"]:r for r in self.tips if r["family"]==family and r["sequence_changed"]=="True"}
                self.assertEqual(replacements,set(eligible))
                for tip in eligible:
                    self.assertEqual(sha_text(actual[tip].encode()),eligible[tip]["evidence_sha256"])

    def test_mask_reconstructs_each_alignment(self):
        coords = list(rows(OUT/"alignment_mask_coordinates.tsv"))
        retained = [r for r in coords if r["reason"]=="retained"]
        self.assertEqual(len(retained),468)
        for original,masked,col in (("control","A4_control","control_column"),("A3","A4_single","single_column")):
            a = fasta(ROOT/self.manifest["SDR117E",original]["path"]/"alignment.fasta")
            b = fasta(ROOT/self.manifest["SDR117E",masked]["path"]/"alignment.fasta")
            indices = [int(r[col])-1 for r in retained]
            self.assertEqual({t:"".join(s[i] for i in indices) for t,s in a.items()},b)
            self.assertTrue(all(float(r["shared_tip_occupancy"])>=.8 for r in retained))
            self.assertNotIn("-",b[FOCAL])

    def test_focal_and_rf(self):
        focal = list(rows(OUT/"focal_split_comparison.tsv"))
        historical = {r["focus"]:(r["sh_alrt"],r["ufboot"]) for r in focal if r["scenario"]=="archive"
                      and r["historical_exact_split"]=="True"}
        self.assertEqual(historical,{"Ta_Td_4A":("99.6","100.0"),"Ta_Td_7A":("99.8","100.0")})
        cmp = list(rows(OUT/"tree_comparison.tsv"))
        for r in cmp:
            self.assertEqual(int(r["RF"]),int(r["lost_splits"])+int(r["gained_splits"]))
            self.assertAlmostEqual(float(r["RF_normalized"]),int(r["RF"])/(int(r["left_splits"])+int(r["right_splits"])))

    def test_unrooted_split_canonicalization(self):
        a = Phylo.read(StringIO("((A:1,B:1)95/99:2,C:1,D:1);"),"newick")
        b = Phylo.read(StringIO("((C:1,D:1)95/99:1,(A:1,B:1)95/99:1);"),"newick")
        self.assertEqual(splits(a),splits(b))
        self.assertEqual(cut({"C","D"},{"A","B","C","D"}),("A","B"))


if __name__=="__main__":
    unittest.main(verbosity=2)
