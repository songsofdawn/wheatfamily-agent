"""对账归档、叠加层、树末端、支持度和科研图件。"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256 as digest
from pathlib import Path
import re
import subprocess
import sys
import unittest

from Bio import Phylo, SeqIO
from pypdf import PdfReader

from run_phylogeny import BOUNDARY, FAMILIES, OUT, SHARED, iq_binary
from phase23_shared import AUDIT, ROOT, SPECIES, artifact_manifest, checked, dump, read_json, require, sha256, tsv, yes
from analyze_trees import branches, pair_dist


def summary():
    return read_json(OUT/"analysis_summary.json")


def scenarios():
    return ((family,name,data) for family,d in summary().items() for name,data in d.items() if data.get("status")=="estimated")


class PhaseTests(unittest.TestCase):
    def test_adjudication_is_overlay(self):
        loci=list(tsv(AUDIT/"locus_adjudication_overlay.tsv"))
        iso=list(tsv(AUDIT/"isoform_adjudication_overlay.tsv"))
        self.assertEqual(len({r["stable_locus_key"] for r in loci}),22)
        self.assertEqual(len(iso),58)
        self.assertEqual(Counter(r["locus_family"] for r in loci),{"NA":3,"SDR73C":19})
        key={r["protein_id"]:r for r in iso}
        weak=[r for r in iso if yes(r["weak_hit_excluded"])]
        self.assertEqual(len(weak),3)
        self.assertTrue(all(r["isoform_identity"]=="ambiguous" and not yes(r["admitted_in_overlay"]) for r in weak))
        hv=key["HORVU.MOREX.r3.1HG0047060.1"]
        self.assertTrue(yes(hv["Q42850_self_excluded"]))
        self.assertNotIn("Q42850",hv["qualifying_SDR73C_reference_ids"])
        self.assertEqual(hv["isoform_identity"],"probable")
        self.assertEqual(hv["qualified_SDR73C_cluster_count"],"1")
        self.assertEqual(hv["isoform_family"],"NA")

    def test_two_gene_splice_models(self):
        models=list(tsv(AUDIT/"splice/transcript_reconstruction.tsv"))
        self.assertEqual(len(models),11)
        for r in models:
            self.assertTrue(all(yes(r[k]) for k in ("genome_exons_match_cdna","genome_cds_exact",
                            "phase_continuity")))
            self.assertEqual(r["experimental_transcript_support"],"not_assessed")
        mismatches=[r for r in models if not yes(r["genome_cds_translation_matches"])]
        self.assertEqual([(r["protein_id"],r["starting_codon"],r["reconstruction_translation_status"])
                          for r in mismatches],[("AET1Gv20441900.5","TTG","alternative_start")])
        j=[r for r in tsv(AUDIT/"splice/junctions.tsv") if not yes(r["canonical"])]
        self.assertEqual({r["splice_dinucleotides"] for r in j},{"TC-AG","GC-AC","AT-AG"})
        p=list(tsv(AUDIT/"splice/isoform_pair_structures.tsv"))
        pair=next(r for r in p if (r["protein_1"],r["protein_2"])==("AET1Gv20441900.2","AET1Gv20441900.7"))
        self.assertTrue(yes(pair["identical_protein"]))
        self.assertFalse(yes(pair["identical_exon_intervals"]))

    def test_historical_search_space_attribution(self):
        loci=list(tsv(AUDIT/"historical_17_adjudication.tsv"))
        self.assertEqual(Counter(r["cause"] for r in loci),{"correlated_reference_exchange":7,"statistical_search_space":10})
        self.assertFalse(any(yes(r["constitutes_new_biological_evidence"]) for r in loci))

    def test_original_membership_and_species_totals(self):
        strict_min={"SDR114C":111,"SDR117E":142,"SDR119C":45,"SDR368C":18,"SDR460A":0}
        provisional={"SDR114C":145,"SDR117E":171,"SDR119C":51,"SDR368C":26,"SDR460A":122}
        for fam in FAMILIES:
            for scenario,expected in (("strict",strict_min[fam]),("provisional",provisional[fam])):
                keys=[r["stable_locus_key"] for r in tsv(OUT/fam/scenario/"members.tsv") if r["role"]=="member"]
                self.assertEqual(len(keys),expected)
                self.assertEqual(len(set(keys)),expected)
        self.assertTrue((OUT/"SDR460A/strict/status.json").is_file())
        self.assertFalse((OUT/"SDR460A/strict/ml.treefile").exists())
        for fam,scenario,data in scenarios():
            self.assertEqual(set(data["species_counts"]),set(SPECIES))
            self.assertEqual(sum(data["species_counts"].values()),data["loci"])

    def test_full_alignment_tree_and_support_roundtrip(self):
        for fam,scenario,data in scenarios():
            d=OUT/fam/scenario
            taxa={r["tip_id"]:r for r in tsv(d/"members.tsv")}
            tree=Phylo.read(d/"ml.treefile","newick")
            with (d/"alignment.fasta").open(encoding="utf-8") as file:
                aligns={r.id:str(r.seq) for r in SeqIO.parse(file,"fasta")}
            self.assertEqual(set(taxa),{x.name for x in tree.get_terminals()})
            self.assertEqual(set(taxa),set(aligns))
            self.assertEqual({len(s) for s in aligns.values()},{data["columns"]})
            cuts,tips=branches(tree)
            stats=list(tsv(d/"branch_support.tsv"))
            self.assertEqual(len(stats),len(cuts))
            self.assertEqual(sum(yes(r["joint_support_80_95"]) for r in stats),data["joint_supported"])
            for r in stats:
                a=set(r["side_a"].split("|"))
                b=set(r["side_b"].split("|"))
                self.assertEqual(a|b,tips)
                self.assertFalse(a&b)
                self.assertTrue(all(0<=float(r[k])<=100 for k in ("sh_alrt","ufboot") if r[k]!="NA"))
            receipt=read_json(d/"iqtree_receipt.json")
            self.assertEqual(receipt["alignment_sha256"],sha256(d/"alignment.fasta"))
            self.assertEqual(receipt["executable_sha256"],sha256(iq_binary()))
            self.assertIn("version 2.4.0",receipt["version"])

    def test_boundary_no_double_evidence_and_keeps_alternatives(self):
        d=OUT/BOUNDARY
        full=list(tsv(d/"full/members.tsv"))
        omit=list(tsv(d/"omit_shared_cluster/members.tsv"))
        bal=[r for r in tsv(d/"cluster_balanced/members.tsv") if r["role"]=="reference"]
        self.assertEqual(len({(r["family"],r["cluster"]) for r in bal}),len(bal))
        self.assertFalse(any(r["original_id"]=="Q42850" for r in full))
        self.assertEqual(len({r["cluster"] for r in omit if r["role"]=="reference" and r["family"]=="SDR73C"}),1)
        self.assertFalse(any(r["cluster"]==SHARED for r in omit))
        for pid in ("AET1Gv20441900.1","AET1Gv20441900.2","TuG1812G0100001929.01.T01","TuG1812G0100001929.01.T02"):
            self.assertIn(pid,{r["original_id"] for r in full})
        excluded={r["original_id"]:r for r in tsv(d/"excluded_isoforms.tsv")}
        self.assertEqual(excluded["AET1Gv20441900.3"]["excluded_reason"],"below_v03_gate")
        self.assertEqual(excluded["AET1Gv20441900.7"]["excluded_reason"],"exact_isoform_duplicate")

    def test_motif_positions_and_mask_mapping(self):
        self.assertEqual(pair_dist("VA-X","AACT"),(.5,2))
        for fam,scenario,_ in scenarios():
            d=OUT/fam/scenario
            prior="strict" if scenario=="strict_core" else "full"
            full=d.parent/prior/"alignment.fasta" if (d/"column_map.tsv").exists() else d/"alignment.fasta"
            with full.open(encoding="utf-8") as file:
                align={r.id:str(r.seq).replace("-","") for r in SeqIO.parse(file,"fasta")}
            for r in tsv(d/"motif_occurrences.tsv"):
                self.assertEqual(align[r["tip_id"]][int(r["protein_from"])-1:int(r["protein_to"])],r["residue_string"])
            self.assertTrue((d/"overview.pdf").read_bytes().startswith(b"%PDF-"))
            self.assertIn("<svg",(d/"overview.svg").read_text(encoding="utf-8"))
            for name in ("overview.png","pdf_preview.png"):
                self.assertEqual((d/name).read_bytes()[:8],b"\x89PNG\r\n\x1a\n")
            pages=PdfReader(d/"overview.pdf").pages
            self.assertEqual(len(pages),1)
            pdftxt=pages[0].extract_text()
            missing={r["original_id"] for r in tsv(d/"members.tsv") if r["original_id"] not in pdftxt}
            self.assertFalse(missing,f"{d} PDF 缺少标签 {missing}")

    def test_SDR114C_core_mask_retains_all_strict_loci(self):
        d=OUT/"SDR114C"
        full={r["stable_locus_key"] for r in tsv(d/"strict/members.tsv") if r["role"]=="member"}
        core=list(tsv(d/"strict_core/members.tsv"))
        self.assertEqual({r["stable_locus_key"] for r in core if r["role"]=="member"},full)
        self.assertNotIn("historical:1544",{r["original_id"] for r in core})
        occupancy={int(r["alignment_column"]):float(r["occupancy"]) for r in tsv(d/"strict/alignment_columns.tsv")}
        self.assertTrue(all(occupancy[int(r["full_alignment_col"])]>=0.8
                            for r in tsv(d/"strict_core/column_map.tsv")))


def runner(name,cmd):
    captured=subprocess.run([sys.executable,"-B","-X","utf8",*cmd],cwd=ROOT,stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT,text=True,encoding="utf-8",errors="replace")
    logfile=OUT/"tests"/(name+".log")
    logfile.parent.mkdir(exist_ok=True)
    logfile.write_text(captured.stdout,encoding="utf-8")
    counts=re.findall(r"Ran (\d+) tests?",captured.stdout)
    ran=int(counts[-1]) if counts else 0
    skipped=len(re.findall(r"\.\.\. skipped ",captured.stdout))
    failures=len(re.findall(r"(?m)^(?:FAIL|ERROR): ",captured.stdout))
    result=dict(name=name,tests=ran,skipped=skipped,passed=ran-skipped-failures,
                failed=failures if captured.returncode==0 else max(1,failures),returncode=captured.returncode)
    print(result,flush=True)
    return result


def legacy():
    suites={"base":"tests",**{s:f"projects/SDR/{s}/tests" for s in
            ("phase02c","phase03b1","phase03bt","phase03b2","phase03b21","phase03b22")}}
    results=[runner(name,["-m","unittest","discover","-s",path,"-v"]) for name,path in suites.items()]
    manual=OUT.parent/"phase03b22/manual_review/verify_package.py"
    results.append(runner("phase03b22_manual",["-m","unittest","discover","-s",str(manual.parent),"-p",manual.name,"-v"]))
    dump(OUT/"legacy_test_results.json",results)


def finalize_tests():
    results=read_json(OUT/"legacy_test_results.json")
    results.append(runner("phase03b23_03c",["-m","unittest","discover","-s",str(OUT),"-p","verify_phase.py","-v"]))
    output=dict(suites=results,passed=sum(r["passed"] for r in results),failed=sum(r["failed"] for r in results),
                skipped=sum(r["skipped"] for r in results))
    dump(OUT/"test_results.json",output)
    record=read_json(AUDIT/"adjudication_summary.json")
    artifact_manifest(AUDIT,status="COMPLETE" if not results[-1]["failed"] else "PARTIAL",
                      scope="automated_adjudication_with_explicit_uncertainty",**record)
    require(not output["failed"],"存在测试失败，以日志为准")


def hash_only():
    for base in (AUDIT,OUT):
        records=read_json(base/"run_manifest.json")["artifacts"]
        for path, entry in records.items():
            checked(ROOT/path,entry)
        print(f"{base.name}: {len(records)} 个输出 SHA-256 核验通过",flush=True)
    for path in (AUDIT/"splice/input_manifest.tsv",OUT/"input_manifest.tsv"):
        for row in tsv(path):
            checked(ROOT/row["path"],row)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--legacy",action="store_true")
    mode.add_argument("--hash-only",action="store_true")
    args=p.parse_args()
    if args.hash_only:
        hash_only()
    elif args.legacy:
        legacy()
    else:
        if not (OUT/"legacy_test_results.json").exists():
            legacy()
        finalize_tests()
