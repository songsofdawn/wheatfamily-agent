"""验证统一面板、实际目标边界和可复算的重放结果。"""
from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from audit_inputs import A, OUT, PANEL, PREVIOUS, ROOT, RULES, SPECIES, indexed, read_json, sequences, signature, sha256, tsv, verify
from targeted_blast import RUN, check_hits, order_by_queries
from reassess import COMPARISON, OUTPUT
from evidence import ADMITTED, yes


class ReferenceAuditTests(unittest.TestCase):
    def test_manifest_matches_sequences_and_source_versions(self):
        manifest=indexed(tsv(PANEL/"reference_metadata.tsv"),"query_id")
        observed={}
        for cohort,n in (("expanded_positive",292),("v03_negative",1),("supplemental_negative",19)):
            rows=signature(sequences(PANEL/f"{cohort}.fasta"))
            self.assertEqual(len(rows),n)
            self.assertEqual(rows,{k:r["sequence_sha256"] for k,r in manifest.items() if r["cohort"]==cohort})
            observed.update(rows)
        self.assertEqual(observed.keys(),manifest.keys())
        self.assertEqual(manifest["historical:783"]["family"],"SDR73C")
        self.assertEqual(manifest["1CIV_1"]["source_database"],"wwPDB / RCSB")
        self.assertNotEqual(manifest["1CIV_1"]["source_version"],"NA")
        self.assertNotIn("Q42850",manifest)
        self.assertEqual({r["query_id"] for r in tsv(OUT/"reference_sequence_differences.tsv")},{"Q42850","historical:783"})
        snapshot=read_json(OUT/"execution_snapshot.json")
        self.assertEqual(snapshot["rules"],RULES)
        self.assertEqual(sha256(ROOT/snapshot["source_snapshot"]),snapshot["source_snapshot_sha256"])

    def test_targets_and_reported_effective_search_space(self):
        scope=indexed(tsv(OUT/"targeted_candidate_scope.tsv"),"protein_id")
        targets=sequences(RUN/"candidate_targets.fasta")
        self.assertEqual(scope.keys(),targets.keys())
        official=indexed((r for r in tsv(PREVIOUS/"integration/Triticeae_SDR_isoform_evidence.tsv") if r["species_id"]=="Ta"),"protein_id")
        self.assertEqual(targets.keys(),official.keys())
        self.assertEqual({r["gene_id"] for r in scope.values()},{r["gene_id"] for r in official.values()})
        sizes={(r["species"],r["cohort"]):int(r["target_sequences"]) for r in tsv(OUT/"reference_scope_audit.tsv")}
        receipt=read_json(OUT/"targeted_blast_receipt.json")
        self.assertEqual(receipt["target_species"],["Ta"])
        originals={(r["species"],r["cohort"]):r for r in tsv(OUT/"reference_scope_audit.tsv")}
        expected=Counter()
        for r in tsv(OUT/"effective_search_space.tsv"):
            kind=r["run"]
            expected[kind]+=1
            self.assertEqual(int(r["physical_target_count"]),len(targets))
            native=kind=="supplemental_native_control"
            original=originals["Ta","supplemental_negative" if native else "expanded_positive"]
            self.assertEqual(r["db_len"],original["target_residues"])
            self.assertEqual(r["db_num"],original["target_sequences"])
            self.assertGreater(int(r["eff_space"]),0)
        for name,r in receipt["runs"].items():
            self.assertEqual(expected[name],r["query_count"])
            self.assertEqual(r["physical_targets"],len(targets))
            command=r["command"]
            self.assertEqual(float(command[command.index("-evalue")+1]),RULES["blast_reporting_evalue"])
            self.assertLess(len(targets),sizes["Ta","expanded_positive"])

    def test_historical_control_replays_archived_hits(self):
        controls=indexed(tsv(OUT/"search_statistical_scope_comparison.tsv"),"comparison")
        for name in ("old_positive_archived_vs_full_stats","old_v03_negative_archived_vs_full_stats","old_supplemental_archived_vs_native_control"):
            r=controls[name]
            self.assertEqual(r["a_hits"],r["b_hits"])
            self.assertEqual(r["missing_hits"],"0")
            self.assertTrue(yes(r["exact"]))
        r=controls["supplemental_old_native_vs_full_stats"]
        self.assertGreater(int(r["evalue_different"]),0)
        self.assertGreater(int(r["missing_hits"]),0)
        self.assertEqual(r["score_or_threshold_different"],"0")
        replay=read_json(OUT/"reassessment_receipt.json")
        self.assertTrue(replay["historical_replay_exact"])
        self.assertTrue(replay["search_controls_exact"])

    def test_shared_positive_hits_are_preserved(self):
        new=list(tsv(RUN/"replay_inputs/unified_positive.tsv"))
        old=list(tsv(RUN/"replay_inputs/historical_positive.tsv"))
        self.assertNotIn("Q42850",{r["query_id"] for r in new})
        self.assertIn("historical:783",{r["query_id"] for r in new})
        same={r["query_id"] for r in old}&{r["query_id"] for r in new}
        result,_=check_hits("shared",order_by_queries(old,sorted(same)),order_by_queries(new,sorted(same)))
        self.assertTrue(result["exact"])

    def test_counts_recalculate_and_six_species_reuse(self):
        archive=indexed(tsv(PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv"),"stable_locus_key")
        current=indexed(tsv(COMPARISON/"seven_species_before_after.tsv"),"stable_locus_key")
        self.assertEqual(archive.keys(),current.keys())
        agg=Counter()
        best=Counter()
        iso=list(tsv(OUTPUT/"ta_unified_isoform_comparison.tsv"))
        for key,r in current.items():
            old=archive[key]
            self.assertEqual(r["original_audited_status"],old["audited_identity_status"])
            self.assertEqual(r["original_formal_family"],old["SDR_family"])
            if r["species"]!="Ta":
                self.assertEqual(r["review_scope"],"carried_forward_identical_panel_and_scope")
                self.assertEqual(r["unified_audited_status"],old["audited_identity_status"])
                self.assertEqual(r["unified_formal_family"],old["SDR_family"])
            for field in ("screen_status_changed","audited_status_changed","raw_family_changed","formal_family_changed",
                          "any_isoform_best_positive_changed","any_isoform_best_hard_negative_changed","member_admission_changed"):
                agg[r["species"],field]+=yes(r[field])
            self.assertEqual(yes(r["member_admission_changed"]),
                            (r["original_audited_status"] in ADMITTED)!=(r["unified_audited_status"] in ADMITTED))
        for r in iso:
            for k in ("best_positive_query_id","best_hard_negative_query_id"):
                if r["before_"+k]!=r["after_"+k]:
                    best[k,r["gene_id"]]+=1
        self.assertEqual(agg["Ta","any_isoform_best_positive_changed"],sum(k=="best_positive_query_id" for k,_ in best))
        self.assertEqual(agg["Ta","any_isoform_best_hard_negative_changed"],sum(k=="best_hard_negative_query_id" for k,_ in best))
        summary=indexed(tsv(COMPARISON/"species_change_summary.tsv"),"species")
        self.assertEqual(summary.keys(),set(SPECIES))
        for (sid,k),n in agg.items():
            self.assertEqual(int(summary[sid][k]),n)

    def test_factorial_endpoints_and_provenance(self):
        contrasts=indexed(tsv(COMPARISON/"ta_factorial_classification.tsv"),"gene_id")
        comparison=indexed((r for r in tsv(COMPARISON/"seven_species_before_after.tsv") if r["species"]=="Ta"),"gene_id")
        self.assertEqual(contrasts.keys(),comparison.keys())
        for g,r in contrasts.items():
            self.assertEqual(r["before_audited_identity_status"],comparison[g]["original_audited_status"])
            self.assertEqual(r["unified_audited_identity_status"],comparison[g]["unified_audited_status"])
            self.assertEqual(r["before_formal_family"],comparison[g]["original_formal_family"])
            self.assertEqual(r["unified_formal_family"],comparison[g]["unified_formal_family"])
            self.assertEqual(r["negative_scope_only_raw_identity_status"],r["before_raw_identity_status"])

    def test_history_and_panel_hashes(self):
        self.assertGreater(verify(),280)


if __name__=="__main__":
    unittest.main()
