"""校验 Phase 04E 的参考窗口、候选剪接、全量数据和独立组装证据。"""
from collections import Counter
from hashlib import sha256
from io import StringIO
import subprocess
from time import perf_counter
import unittest

from genome_evidence import OUT, emit, fasta, tsv
from rna_align import WORK, alignment_intervals, summarize


def rows(name):
    return list(tsv(OUT/(name+".tsv")))


class Validation(unittest.TestCase):
    def test_genome_windows_match_archived_hash(self):
        actual=dict(fasta(OUT/"official_candidate_windows.fasta"))
        expected={r["region"]:r for r in rows("official_region_sha256")}
        self.assertEqual(set(actual),{"G05","G07","G04"})
        for key,sequence in actual.items():
            r=expected[key]
            self.assertEqual(sha256(sequence).hexdigest(),r["sliced_sha256"])
            self.assertEqual(r["matches_phase04d"],"True")
            self.assertEqual(len(sequence),int(r["window_end_1based"])-int(r["window_start_1based"])+1)

    def test_genome_cds_and_isoform_differences(self):
        models={r["model_id"]:r for r in rows("candidate_transcript_evidence")}
        self.assertEqual(len(models),7)
        self.assertTrue(all(r["phases_consistent"]=="True" for r in models.values()))
        self.assertTrue(all(r["full_length_transcript"]=="unknown" and r["translation"]=="unknown" for r in models.values()))
        self.assertEqual(models["G05_M01"]["amino_acids"],"504")
        self.assertEqual(models["G05_REL2_HC"]["amino_acids"],"521")
        self.assertEqual(models["G04_REL2_HC"]["amino_acids"],"389")
        self.assertEqual(models["G07_M02"]["junction_count"],"2")
        self.assertEqual(models["G04_M01"]["canonical_CDS_ORF"],"False")
        rr=rows("splice_junction_evidence")
        self.assertEqual(len(rr),29)
        self.assertTrue(any(r["model_id"]=="G04_M02" and r["donor_acceptor"]=="AT-AG" and
                            r["intron_length"]=="57" for r in rr))
        self.assertTrue(any(r["model_id"]=="G07_M01" and r["donor_acceptor"]=="GC-AT" for r in rr))
        g05=[{(r["intron_start_1based"],r["intron_end_1based"]) for r in rr if r["model_id"]==model}
             for model in ("G05_M01","G05_REL2_HC")]
        self.assertEqual([len(s) for s in g05],[7,7])
        self.assertEqual(len(g05[0]&g05[1]),6)

    def test_genome_synthetic_splice_counters(self):
        self.assertEqual(alignment_intervals(100,"20M80N20M"), ([(100,119),(200,219)],[(120,199,20,20)]))
        model=[dict(model_id="syn",region="R",chromosome="1",CDS_exon_coordinates_and_phase="100-119:0;200-219:1;300-319:2")]
        j=[dict(model_id="syn",region="R",chromosome="1",junction_number=i,intron_start_1based=a,intron_end_1based=b)
           for i,a,b in ((1,120,199),(2,220,299))]
        # 两个读段来自同一配对分子，低 MAPQ 禁止进入统计。
        sam=StringIO("x\t99\t1\t100\t60\t20M80N20M\t=\t200\t200\t*\t*\n"
                     "x\t147\t1\t200\t60\t20M80N20M\t=\t100\t-200\t*\t*\n"
                     "y\t0\t1\t100\t2\t20M80N20M\t*\t0\t0\t*\t*\n")
        summarize("synthetic",sam,model,j)
        self.assertEqual([(r["unique_fragments"],r["median_MAPQ"],r["read_phasing"]) for r in j],
                         [(1,60,"1,2"),(1,60,"1,2")])

    def test_genome_complete_rna_libraries(self):
        a={r["run"]:r for r in rows("sra_fastq_conversion")}
        b={r["run"]:r for r in rows("full_rna_alignment_receipts")}
        expected={"SRR15048201":18673406,"SRR11514769":24965932,"SRR37105041":4190725}
        self.assertEqual({run:int(row["bio_pairs"]) for run,row in a.items()},expected)
        self.assertEqual({run:int(row["full_FASTQ_pairs"]) for run,row in b.items()},expected)
        self.assertTrue(all(row["source"]=="NCBI_SRA_full_VDB_verified" for row in b.values()))
        self.assertTrue(all(int(row["selected_pairs"])<int(row["full_FASTQ_pairs"]) for row in b.values()))
        self.assertTrue(all((WORK/f"{run}.sam").stat().st_size>0 for run in b))
        self.assertEqual(Counter(r["full_FASTQ_run"] for r in rows("rna_model_by_run")),
                         {"SRR15048201":5,"SRR11514769":2,"SRR37105041":5})

    def test_genome_orthology_and_bracket_outputs(self):
        loci=rows("SDR117E_Locus_Coordinates")
        self.assertEqual(len(set(r["locus"] for r in loci)),12)
        self.assertTrue(any(r["locus"]=="Tdic|TRIDC4AG058480" and r["coordinates_source"]=="official_GFF3" for r in loci))
        self.assertEqual(len(rows("breakpoint_comparison")),270)
        boundaries=rows("SDR117E_Breakpoint_Evidence")
        self.assertEqual(len(boundaries),14)
        self.assertEqual(sum(r["independent_resolution"]=="both_endpoints_lifted_separately" for r in boundaries),11)
        self.assertTrue(all(r["exact_rearrangement_breakpoint"]=="unknown" for r in boundaries))
        six = rows("SDR117E_Independent_Flank_Summary")
        self.assertEqual(len(six),6)
        self.assertTrue(all(int(r["left"])>0 and int(r["right"])>0 for r in six))
        self.assertEqual([r["reference_locus"] for r in six if r["orientation"]=="inverted"],["Ta|TraesCS4A03G0970700"])

    def test_genome_contiguous_rna_distinct_from_splice(self):
        by_model={r["model_interval"]:r for r in rows("model_specific_contiguous_evidence")
                  if r["run"]=="SRR11514769"}
        m02=by_model["G07_M02_stop_through_shared_exon"]
        self.assertGreaterEqual(int(m02["exact_contiguous_fragments"]),2)
        self.assertEqual(m02["also_supporting_shared_splice_fragments"],"0")
        self.assertEqual({r["model_id"] for r in rows("splice_model_specific_exact_probes")
                          if int(r["exact_Q20_fragments"])>0},set())

    def test_genome_protected_history_scope(self):
        def git(*args):
            return subprocess.check_output(["git","--no-optional-locks",*args],timeout=20).decode().strip()
        self.assertEqual(git("rev-parse","HEAD"),"59cfe281b61d4123e600e577981d92ff711a4f7a")
        differences=git("diff","--name-only","HEAD","--","projects/SDR/phase04","projects/SDR/phase04d/")
        names={name for name in differences.splitlines() if name}
        self.assertTrue(names<={"projects/SDR/phase04d/"+name for name in (
            "base.py","verify.py","test_phase04d.py","transcripts.py","sha256_manifest.tsv")})


def main():
    accumulated=[r for r in rows("test_results") if not r["test"].startswith("test_genome_")]
    failures=0
    tests=unittest.defaultTestLoader.loadTestsFromTestCase(Validation)
    for test in tests:
        start=perf_counter()
        checked=unittest.TextTestRunner(verbosity=2).run(test)
        code=int(not checked.wasSuccessful())
        failures+=code
        accumulated.append(dict(test=str(test).split()[0],expected_exit=0,observed_exit=code,
                                status="PASS" if not code else "FAIL",seconds=round(perf_counter()-start,3),
                                observed="通过" if not code else str(checked.failures+checked.errors)))
    emit(OUT/"test_results.tsv",accumulated)
    return int(bool(failures))


if __name__=="__main__":
    raise SystemExit(main())
