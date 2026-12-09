from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "scripts"))

from calibration import score
from common_c import B, OUT, ROOT, flag, read_tsv, sha256
from families.inputs import fasta
from families.run_hmm_search import load_models
from methods import METHODS, evaluate, flags
from panel import partition, related
from review import decision, summarize
from screen import reference


def benchmark(name):
    return read_tsv(OUT / f"benchmark/{name}.tsv")


class Phase02CTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.matrix = benchmark("method_member_matrix")
        cls.tx = benchmark("method_transcript_matrix")
        cls.panels = benchmark("independent_positive_panel"),benchmark("hard_negative_panel")

    def test_input_manifest_sizes_and_old_reports(self):
        rows = read_tsv(OUT / "input_manifest.tsv")
        self.assertGreater(len(rows),1000)
        self.assertEqual(len({r["path"] for r in rows}),len(rows))
        for r in rows:
            path = ROOT / r["path"]
            self.assertEqual(r["status"],"present",r["path"])
            self.assertEqual(int(r["bytes"]),path.stat().st_size,r["path"])
            if r["recorded_sha256"]!="NA":
                self.assertEqual(r["sha256"],r["recorded_sha256"],r["path"])
            if path.suffix in {".tsv",".md",".yaml"}:
                self.assertEqual(sha256(path),r["sha256"],r["path"])

    def test_locus_sets_and_isoforms(self):
        keys = {(r["species"],r["gene_id"]) for r in self.matrix}
        self.assertEqual(len(keys),len(self.matrix))
        protein_flags = {m:{(r["species"],r["gene_id"]) for r in self.tx if flag(r[m])}
                         for m in METHODS if m not in {"method_union","method_intersection"}}
        core = [protein_flags[m] for m in ("method_A","method_B","method_C","method_D")]
        protein_flags["method_union"] = set.union(*core)
        protein_flags["method_intersection"] = set.intersection(*core)
        for m in METHODS:
            self.assertEqual({(r["species"],r["gene_id"]) for r in self.matrix if flag(r[m])},protein_flags[m],m)
        self.assertFalse(flags(dict(method_A=True,method_B=True,method_C=True,method_D=False))
                         ["method_intersection"])

    def test_control_labels_hashes_and_no_strict_cluster_overlap(self):
        sequence = dict(fasta(OUT / "runs/panel_sequences.fasta"))
        ids, clusters = set(),set()
        for panel,label in zip(self.panels,("positive","negative"),strict=True):
            for row in panel:
                self.assertEqual(row["label"],label)
                self.assertEqual(len(sequence[row["panel_id"]]),int(row["sequence_length"]))
                self.assertNotIn(row["panel_id"],ids)
                ids.add(row["panel_id"])
                if row["partition"]=="strict_observed_holdout":
                    self.assertEqual(row["linked_prior_count"],"0")
                    self.assertNotIn(row["cluster"],clusters)
                    clusters.add(row["cluster"])

    def test_indirect_leakage_blocks_a_strict_control(self):
        score_hit = dict(pident=75,length=90,query_coverage=.85,target_coverage=.9)
        self.assertTrue(related(score_hit))
        self.assertFalse(related(score_hit | {"query_coverage":.7}))
        records = [dict(panel_id="experiment",sequence_hash="a",accession="X",label="positive",
                        source_database="wwPDB / RCSB",species="Test plant")]
        links = [dict(query_id=a,protein_id=b,**score_hit) for a,b in
                 (("experiment","rel1"),("rel1","rel2"))]
        output = partition(records,{"experiment":"AAAA"},{"rel1":"AAAT","rel2":"AATT"},[],links)
        self.assertEqual(output[0]["partition"],"prior_reference_near")
        self.assertEqual(output[0]["linked_prior_count"],2)

    def test_calibration_model_deterministic_and_seeds_disjoint(self):
        meta,seq = reference()
        meta = {r["reference_id"]:r for r in meta}
        rows = read_tsv(OUT / "runs/hmm_calibration_scores.tsv")
        model_name = "SDR65C_C"
        scored = [r for r in rows if r["model"]==model_name]
        seeds = [r for r in read_tsv(OUT / "runs/calibration/new_seeds.tsv") if r["model"]==model_name]
        self.assertTrue(seeds and scored)
        self.assertFalse({r["cluster"] for r in seeds} & {r["cluster"] for r in scored})
        model, = load_models([OUT / "runs/calibration/SDR65C.hmm"])
        run = score(model,[meta[r["reference_id"]] for r in scored],seq)
        self.assertEqual(run,score(model,[meta[r["reference_id"]] for r in scored],seq))
        for r in scored:
            if r["sequence_bits"] != "NA":
                self.assertAlmostEqual(run[r["reference_id"]][0],float(r["sequence_bits"]),places=5)
                self.assertAlmostEqual(run[r["reference_id"]][1],float(r["domain_bits"]),places=5)

    def test_discordant_and_historical_cases(self):
        base = read_tsv(B / "benchmark/Phase02B_Missed_Member_Audit.tsv")
        resolved = benchmark("member_case_resolution")
        key = lambda r:(r["species"],r["historical_gene"],r["historical_protein"])
        self.assertEqual(Counter(map(key,base)),Counter(map(key,resolved)))
        self.assertEqual({r["gene_id"] for r in self.matrix if r["conflict_reason"]!="NA"},
                         {r["gene_id"] for r in benchmark("method_discordant_audit")})
        ps = [r for r in benchmark("member_case_isoforms") if r["species"]=="Os" and flag(r["is_current_mapping"])]
        self.assertTrue(any(flag(r["genome_cds_translation_match"]) for r in ps))
        self.assertEqual(len(benchmark("vitis_historical_mapping")),205)

    def test_final_classification_replays_validated_admission(self):
        rows = read_tsv(B / "benchmark/sdr_member_evidence.tsv")
        for row in rows:
            self.assertEqual(decision(row)["accepted"],flag(row["improved_phylogeny"]),row["protein_id"])
        output = list(summarize(rows))
        self.assertEqual(len(output),len({(r["scope"],r["gene_id"]) for r in rows}))
        self.assertEqual(Counter(r["species"] for r in output if r["accepted"] and r["species"] in {"At","Os"}),
                         Counter(r["species"] for r in self.matrix if flag(r["method_D"])))

    def test_metrics_and_report_consistency(self):
        panel = benchmark("panel_method_outcomes")
        strict = [r | {"method_D":flag(r["method_D"])} for r in panel if r["partition"]=="strict_observed_holdout"]
        recomputed = evaluate("panel_strict",strict,"method_D")
        rows = benchmark("panel_metrics")
        metric, = [r for r in rows if (r["scope"],r["method"])==("panel_strict","method_D")]
        for field in ("TP","TN","FP","FN","positive_total","negative_total"):
            self.assertEqual(str(recomputed[field]),metric[field])
        text = (OUT / "reports/Phase02C_Validation_Report.md").read_text(encoding="utf-8")
        self.assertIn("| panel_strict | method_D | "+" | ".join(metric[f] for f in ("TP","FP","TN","FN")),text)


if __name__ == "__main__":
    unittest.main()
