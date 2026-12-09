"""Phase 04D 的结构、证据门槛和历史保护检查。"""
from collections import Counter
from pathlib import Path
import json
import sys
import unittest

from Bio import Phylo
from pypdf import PdfReader
from base import BASE, CORE, OUT, check_history, git, manifest_scopes, sha, tsv, verify_entry
from gaps import merge
from transcripts import alignment_intervals


def verify_rna_prefixes():
    for source in tsv(OUT/"rna_input_sources.tsv"):
        if int(source["downloaded_bytes"]):
            path=Path(source["path"])
            if sha(path)!=source["prefix_sha256"]:
                raise AssertionError(f"RNA 前缀 SHA-256 不匹配 {path}")


class Phase04DTests(unittest.TestCase):
    def test_baseline_files_are_preserved(self):
        check_history()
        receipt=json.loads((OUT/"baseline.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["base_commit"],BASE)
        self.assertEqual(receipt["parent"],git("rev-parse",BASE+"^").decode().strip())
        self.assertEqual(len(list(tsv(OUT/"01_methods/original_search_input_sha256.tsv"))),9)

    def test_only_capped_queries_replayed(self):
        q=Counter(r["database"] for r in tsv(OUT/"01_methods/diamond_saturated_queries.tsv"))
        all_caps=list(tsv(OUT/"01_methods/diamond_cap_by_database.tsv"))
        self.assertEqual(len(all_caps),8)
        self.assertTrue(all(q[r["database"]]==int(r["saturated"]) and r["cap"]==("100" if r["database"]=="focal" else "40")
                            for r in all_caps))
        self.assertTrue(all(int(r["original_hits"]) in (40,100) for r in tsv(OUT/"01_methods/diamond_saturated_queries.tsv")))

    def test_original_GA_process_and_base_case(self):
        rows=json.loads((OUT/"01_methods/ga_process_receipts.json").read_text(encoding="utf-8"))
        manifest={r["path"]:r for r in tsv(OUT/"sha256_manifest.tsv")}
        logs=[manifest[(OUT/"01_methods"/f'{r["name"]}.txt').as_posix()] for r in rows]
        index,scope=manifest_scopes(logs)
        for r,log in zip(rows,logs):
            self.assertEqual((r["status"],r["exit_code"]),("exited",0))
            self.assertEqual(log["sha256"],r["stdout_sha256"])
            self.assertEqual(scope[log["path"]],"tracked_delivery")
            verify_entry(log,index,scope)

    def test_merge_keeps_inclusive_boundary_and_species(self):
        rows=[dict(target_species=sp,target_chr=ch,start=a,end=b) for sp,ch,a,b in
              (("Ta","1A",5,10),("Ta","1A",10,20),("Ta","1A",21,30),("Td","1A",6,8))]
        self.assertEqual([r[:4] for r in merge(rows)],[("Ta","1A",5,20),("Ta","1A",21,30),("Td","1A",6,8)])

    def test_official_window_sha_matches_and_no_loss_called(self):
        r=list(tsv(OUT/"02_annotation/region_decisions.tsv"))
        self.assertEqual(len(r),7)
        self.assertEqual(sum(int(x["original_projection_records"]) for x in r),25)
        self.assertEqual(len({x["window_id"] for x in tsv(OUT/"02_annotation/original_projections.tsv")}),11)
        self.assertTrue(all(x["biological_loss"]=="not_established" for x in r))
        actual={x["region"]:x["sha256_1based_inclusive"] for x in tsv(OUT/"02_annotation/official_genome_window_verification.tsv")}
        expected={x["region"]:x["genome_sequence_sha256"] for x in tsv(OUT/"02_annotation/regions.tsv")}
        self.assertEqual(expected,actual)

    def test_four_loci_cross_ta_td_pairs(self):
        r=list(tsv(OUT/"03_duplication/focal_protein_and_tree_distances.tsv"))
        self.assertEqual(len(r),6)
        self.assertEqual(len(list(tsv(OUT/"03_duplication/four_locus_context.tsv"))),12)
        self.assertEqual({t.name for t in Phylo.read(OUT/"03_duplication/species_A_lineage.nwk","newick").get_terminals()},
                         {"Tu","TdicA","TaA","TdA"})

    def test_calibration_no_train_merge_or_frozen_promotion(self):
        table=list(tsv(OUT/"04_calibration/reference_and_holdout_panel.tsv"))
        independent=[r for r in table if r["independent_representative"]=="True"]
        self.assertEqual(len(independent),len({r["cluster"] for r in independent}))
        self.assertTrue(all(r["near_training_cluster"]=="False" and r["near_prior_family_reference"]=="NA" for r in independent))
        rows=list(tsv(OUT/"04_calibration/SDR460A_locus_evidence.tsv"))
        self.assertEqual(Counter(r["cohort"] for r in rows),{"evidence_rich":105,"other_17":17})
        self.assertTrue(all(r["frozen_strict"]=="False" for r in rows))

    def test_alignment_coordinates_and_missing_translation(self):
        a,s=alignment_intervals(100,"20M80N32M")
        self.assertEqual(a,[(100,119),(200,231)])
        self.assertEqual(s,[(120,199,20,32)])
        r=list(tsv(OUT/"05_transcripts/disputed_transcript_models.tsv"))
        self.assertEqual(len({x["protein_id"] for x in r}),11)
        self.assertTrue(all(x["translation"].startswith("unknown") for x in r))
        source=list(tsv(OUT/"rna_input_sources.tsv"))
        self.assertTrue(any(int(s["downloaded_bytes"]) for s in source))
        self.assertTrue(all(len(s["prefix_sha256"])==64 for s in source if int(s["downloaded_bytes"])))

    def test_phase05_is_a_strict_subset_with_distinct_sequences(self):
        strict=list(tsv(OUT/"06_phase05/all_strict_locus_screen.tsv"))
        self.assertEqual(Counter(x["family"] for x in strict),{"SDR114C":111,"SDR117E":142,"SDR119C":45,"SDR368C":18})
        r=list(tsv(OUT/"06_phase05/priority_candidates.tsv"))
        self.assertEqual(set(CORE),{x["family"] for x in r})
        self.assertEqual(len(r),len({x["protein_sequence_sha256"] for x in r}))
        self.assertTrue(all(x["full_clone_model"]=="True" for x in r))

    def test_figures(self):
        pages=PdfReader(OUT/"figures/Phase04D_evidence.pdf").pages
        self.assertEqual(len(pages),4)
        self.assertTrue(all(page.extract_text().strip() for page in pages))


if __name__=="__main__":
    if "--local-evidence" in sys.argv:
        sys.argv.remove("--local-evidence")
        verify_rna_prefixes()
    unittest.main(verbosity=2)
