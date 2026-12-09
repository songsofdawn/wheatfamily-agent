"""审计范围、配对结果、门槛和版本以阶段实物验证。"""
from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from compare_panels import COMPARISON, MODES, PAIRS, nested
from replay_panels import OUT, PANELS, PRIOR, REPLAY, ROOT, RULES, WORK, scope_rows
from search_missing import CONTROL, EXACT_HV, MAIN, fasta_records, read_json, sha256, tsv
from evidence import ADMITTED, yes


class PanelReplayTests(unittest.TestCase):
    def test_scope_and_three_complete_views(self):
        expected=scope_rows()
        scope={(r["species"],r["gene_id"]):r for r in tsv(REPLAY/"review_scope.tsv")}
        self.assertEqual(expected.keys(),scope.keys())
        self.assertEqual(len(scope),216)
        self.assertEqual(sum(yes(r["new_query_hit"]) for r in scope.values()),206)
        self.assertEqual(sum(yes(r["historical_03b21_change"]) for r in scope.values()),17)
        self.assertEqual(sum(yes(r["historical_03b21_change"]) and yes(r["new_query_hit"]) for r in scope.values()),7)
        genes=nested(tsv(REPLAY/"locus_panel_evidence.tsv"),("species","gene_id"))
        iso=nested(tsv(REPLAY/"isoform_panel_evidence.tsv"),("species","gene_id","protein_id"))
        self.assertEqual(scope.keys(),genes.keys())
        self.assertEqual(set(scope),{(s,g) for s,g,_ in iso})
        all_iso=Counter((s,g) for s,g,_ in iso)
        for key,views in genes.items():
            self.assertEqual(set(views),set(MODES))
            self.assertEqual(set(int(r["isoforms"]) for r in views.values()),{all_iso[key]})

    def test_only_approved_positive_panels_and_provenance(self):
        common=None
        observed={}
        for mode,name in MODES.items():
            panel={h[0]:s for h,s in fasta_records(PANELS/f"{name}.fasta")}
            observed[mode]=panel
            if mode=="baseline":
                common=panel
                self.assertEqual(len(panel),291)
                self.assertFalse(set(panel)&{MAIN,CONTROL})
            else:
                extra=MAIN if mode=="primary" else CONTROL
                self.assertEqual(set(panel)-common.keys(),{extra})
                self.assertEqual({p:s for p,s in panel.items() if p!=extra},common)
        paired = list(tsv(OUT/"paired_reference_hits.tsv"))
        for row in tsv(OUT/"seven_species_reference_coverage.tsv"):
            source=ROOT/row["source"]
            self.assertEqual(sha256(source),row["sha256"])
            archived=[r for r in tsv(source) if r["query_id"]==row["query_id"]]
            observed=[{k:v for k,v in r.items() if k not in {"species","source_scope"}} for r in paired
                      if r["species"]==row["species"] and r["query_id"]==row["query_id"]]
            self.assertEqual(observed,archived)

    def test_comparison_counts_recompute_from_each_panel(self):
        genes=nested(tsv(REPLAY/"locus_panel_evidence.tsv"),("species","gene_id"))
        details={(r["species"],r["gene_id"],r["reference"],r["test"]):r for r in
                 tsv(COMPARISON/"three_panel_locus_comparison.tsv")}
        aggregate={(r["species"],r["reference"],r["test"]):r for r in tsv(COMPARISON/"panel_change_summary.tsv")}
        self.assertEqual(len(details),len(genes)*len(PAIRS))
        totals=Counter()
        compared={"raw_identity_changed":"raw_identity","audited_identity_changed":"audited_identity",
                  "raw_family_changed":"raw_family","formal_family_changed":"formal_family",
                  "isoform_family_conflict_changed":"isoform_family_conflict","candidate_changed":"candidate"}
        for (sid,gid),panel in genes.items():
            for a,b in PAIRS:
                r=details[sid,gid,a,b]
                for flag,k in compared.items():
                    changed=panel[a][k]!=panel[b][k]
                    self.assertEqual(yes(r[flag]),changed)
                    totals[sid,a,b,flag]+=changed
                    totals["all",a,b,flag]+=changed
                for flag, condition in (("admission_gain",panel[a]["audited_identity"] not in ADMITTED and panel[b]["audited_identity"] in ADMITTED),
                                        ("admission_loss",panel[a]["audited_identity"] in ADMITTED and panel[b]["audited_identity"] not in ADMITTED)):
                    self.assertEqual(yes(r[flag]),condition)
                    totals[sid,a,b,flag]+=condition
                    totals["all",a,b,flag]+=condition
        for (sid,a,b,flag),count in totals.items():
            self.assertEqual(int(aggregate[sid,a,b][flag]),count)

    def test_exact_match_removed_and_weak_hits_remain_unadmitted(self):
        weak=list(tsv(COMPARISON/"three_unqualified_hits_review.tsv"))
        self.assertEqual(len(weak),3)
        for r in weak:
            self.assertLess(min(float(r["query_coverage"]),float(r["target_coverage"])),RULES["homology_reciprocal_coverage"])
            self.assertEqual(r["primary_qualified_positive"],"NA")
            self.assertNotIn(r["primary_identity_status"],ADMITTED)
        exact=list(tsv(COMPARISON/"hv_exact_match_replay_check.tsv"))
        self.assertEqual([r["protein_id"] for r in exact],[EXACT_HV])
        self.assertFalse(yes(exact[0]["included_in_identity_features"]))
        self.assertFalse(yes(exact[0]["counted_as_novel_discovery"]))
        self.assertFalse(yes(exact[0]["counted_as_independent_validation"]))
        self.assertNotEqual(exact[0]["primary_best_positive"],MAIN)
        self.assertNotEqual(exact[0]["primary_qualified_positive"],MAIN)
        main_hsp=WORK/"primary/Hv/runs/Hv/expanded_positive/blast.tsv"
        self.assertFalse(any(r["protein_id"]==EXACT_HV and r["query_id"]==MAIN for r in tsv(main_hsp)))

    def test_historical_active_controls_and_17_loci(self):
        old={(r["species"],r["gene_id"]) for r in tsv(PRIOR/"comparison/changed_loci.tsv")}
        reviewed=list(tsv(COMPARISON/"historical_17_locus_review.tsv"))
        self.assertEqual({(r["species"],r["gene_id"]) for r in reviewed},old)
        for r in reviewed:
            flags=[v for k,v in r.items() if k.startswith("control_reproduces_prior_")]
            self.assertEqual(len(flags),5)
            self.assertTrue(all(yes(f) for f in flags))
        self.assertEqual(list(tsv(REPLAY/"historical_native_control_discrepancies.tsv")),[])
        for r in tsv(REPLAY/"tree_scope_receipt.tsv"):
            self.assertLessEqual(int(r["reserved_background_slots"])+int(r["scoped_tree_assessments"]),12)

    def test_sha256_and_frozen_parameters(self):
        run=read_json(REPLAY/"replay_receipt.json")
        self.assertEqual(run["rules"],RULES)
        self.assertEqual(run["next_action"],"awaiting_user_review")
        for r in tsv(REPLAY/"input_manifest.tsv"):
            path=ROOT/r["path"]
            self.assertEqual(path.stat().st_size,int(r["bytes"]))
            self.assertEqual(sha256(path),r["sha256"])


if __name__=="__main__":
    unittest.main()
