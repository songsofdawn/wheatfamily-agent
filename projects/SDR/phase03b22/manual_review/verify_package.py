"""复核证据包交付、证据边界与可回溯性并记录校验摘要。"""
from collections import Counter
from datetime import datetime, timedelta, timezone
from hashlib import sha256 as digest
import io
import re
import unittest

from build_evidence import ALIGN, FOCUS, HERE, QUEUE, ROOT, dump, fasta_records, read_json, relative, sha256, tsv
from evidence import yes


def reads(path):
    return list(tsv(path))


class EvidenceTests(unittest.TestCase):
    def test_all_cards_scope_and_three_panel_isoforms(self):
        queue={r["stable_locus_key"] for r in tsv(QUEUE)}
        locus=Counter(r["stable_locus_key"] for r in tsv(HERE/"locus_three_panel_results.tsv"))
        recommendations=reads(HERE/"locus_review_recommendations.tsv")
        self.assertEqual(len(queue),22)
        self.assertEqual({r["stable_locus_key"] for r in recommendations},queue)
        self.assertEqual(locus,Counter({k:3 for k in queue}))
        self.assertEqual(len(set(r["review_card"] for r in recommendations)),22)
        for r in recommendations:
            self.assertTrue((ROOT/r["review_card"]).is_file())
            self.assertEqual(r["human_review"],"pending")
            for k in ("recommended_identity","recommended_family","supporting_evidence","opposing_evidence","uncertainty"):
                self.assertTrue(r[k].strip())
        official={(r["species"],r["gene_id"],r["protein_id"]) for r in tsv(HERE/"isoform_inventory.tsv")}
        panels=Counter((r["species"],r["gene_id"],r["protein_id"]) for r in tsv(HERE/"isoform_three_panel_results.tsv"))
        self.assertEqual(panels,Counter({k:3 for k in official}))
        self.assertEqual(len(official),58)

    def test_archive_protein_alignment_and_self_match_separation(self):
        isoforms=reads(HERE/"isoform_inventory.tsv")
        unaligned={h[0]:seq for h,seq in fasta_records(ALIGN/"review_proteins_official.fasta")}
        ali={h[0]:s for h,s in fasta_records(ALIGN/"bounded_alignment.fasta")}
        treerefs={h[0]:s for h,s in fasta_records(ALIGN/"phylogeny_sequences.fasta")}
        refs=reads(ALIGN/"reference_anchor_manifest.tsv")
        target=next(r for r in isoforms if yes(r["known_Hv_self_exact_match"]))
        q=next(r for r in refs if r["reference_id"]=="Q42850")
        self.assertEqual(q["sequence_sha256"],target["sequence_sha256"])
        self.assertNotIn(q["alignment_id"],ali)
        self.assertNotIn(q["alignment_id"],treerefs)
        self.assertIn(target["alignment_id"],treerefs)
        for r in isoforms:
            source=unaligned[r["protein_id"]]
            self.assertEqual(digest(source).hexdigest(),r["sequence_sha256"])
            self.assertEqual(source.removesuffix(b"*").replace(b"*",b"X"),ali[r["alignment_id"]].replace(b"-",b""))
        for r in refs:
            if yes(r["included_in_alignment"]):
                self.assertEqual(digest(ali[r["alignment_id"]].replace(b"-",b"")).hexdigest(),r["sequence_sha256"])
        self.assertEqual(set(treerefs),{r["alignment_id"] for r in tsv(ALIGN/"phylogeny_input_manifest.tsv")})

    def test_actual_motif_and_reference_projection_coordinates(self):
        ali={h[0]:s.decode() for h,s in fasta_records(ALIGN/"bounded_alignment.fasta")}
        for r in tsv(HERE/"motif_observations.tsv"):
            sequence=ali[r["alignment_id"]]
            lo,hi=int(r["msa_from"]),int(r["msa_to"])
            self.assertEqual(sequence[lo-1:hi].replace("-",""),r["substring"])
            self.assertEqual(len(sequence[:lo].replace("-","")),int(r["protein_from"]))
        ids={(r["species"],r["protein_id"]):r["alignment_id"] for r in tsv(HERE/"isoform_inventory.tsv")}
        for r in tsv(HERE/"candidate_conserved_site_projection.tsv"):
            k=r["species"],r["protein_id"]
            pos=int(r["alignment_column"])
            self.assertEqual(ali[ids[k]][pos-1],r["candidate_residue"])
            self.assertGreaterEqual(int(r["own_clusters"]),2)

    def test_historical_cases_reconciled_and_calibration_preserved(self):
        r=reads(HERE/"historical_17_locus_audit.tsv")
        self.assertEqual(len(r),17)
        self.assertEqual(sum(yes(x["prior_positive_reference_changed"]) for x in r),7)
        self.assertEqual(sum(yes(x["prior_supplemental_negative_changed"]) for x in r),10)
        self.assertEqual(sum(yes(x["in_queue"]) for x in r),6)
        self.assertTrue(all(yes(v) for x in r for k,v in x.items() if k.startswith("control_reproduces_prior_")))
        detail=Counter(x["comparison_type"] for x in tsv(HERE/"historical_17_isoform_causes.tsv"))
        self.assertEqual(detail,{"positive_query_exchange":10,"supplemental_search_space_reporting":11})
        by_model={x["model"]:x for x in tsv(HERE/"SDR73C_SDR7C_model_calibration.tsv")}
        self.assertEqual(by_model["B41"]["phase02b_status"],"no_heldout_calibration")
        self.assertEqual(by_model["B43"]["phase02b_status"],"heldout_score_overlap")

    def test_input_integrity_and_links(self):
        records=reads(HERE/"input_manifest.tsv")
        self.assertGreaterEqual(len(records),120)
        for r in records:
            p=ROOT/r["path"]
            self.assertEqual(p.stat().st_size,int(r["bytes"]))
            self.assertEqual(sha256(p),r["sha256"])
        for path in HERE.rglob("*.md"):
            for link in re.findall(r"\]\(([^)]+)\)",path.read_text(encoding="utf-8")):
                if not link.startswith(("https://","http://","#")) and link!="run_manifest.json":
                    self.assertTrue((path.parent/link).is_file(), f"{path.name} 缺少目标 {link}")


def main():
    output=io.StringIO()
    result=unittest.TextTestRunner(stream=output,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(EvidenceTests))
    log=HERE/"verification.log"
    log.write_text(output.getvalue(),encoding="utf-8")
    print(output.getvalue(),end="")
    if not result.wasSuccessful():
        raise SystemExit(1)
    files={relative(p):dict(bytes=p.stat().st_size,sha256=sha256(p)) for p in sorted(HERE.rglob("*"))
           if p.is_file() and p.name!="run_manifest.json" and "__pycache__" not in p.parts}
    data=read_json(HERE/"evidence_receipt.json")
    dump(HERE/"run_manifest.json",dict(status="COMPLETE",scope="evidence_package_for_manual_review",next_action="awaiting_confirmation",
         generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),evidence=data,
         tests_passed=result.testsRun,tests_failed=0,test_log=relative(log),
         input_manifest_sha256=sha256(HERE/"input_manifest.tsv"),artifacts=files))
    print(f"{len(files)} 个输出文件已记录 SHA-256")


if __name__=="__main__":
    main()
