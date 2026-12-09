"""检验 Phase 04 批次的关系、读段和上下游产物。"""
from collections import Counter
import hashlib
import unittest

from Bio import Phylo
from pypdf import PdfReader

from common import AUDIT, C, CORE, OUT, RUN, SPECIES, fasta, key, members, sha, tsv
from collinearity import chains
from copy_slots import chain_coverage

A=OUT/"04A"
B=OUT/"04B"
D=OUT/"04C"


class Phase04Tests(unittest.TestCase):
    def test_forward_and_reverse_bilateral_chains(self):
        for direction in (-1,1):
            data=[(p,100+direction*p,str(p),str(direction*p)) for p in (-3,-2,1,3)]
            orient,left,right=chains(data,100)
            self.assertEqual((orient,len(left),len(right)),(direction,2,2))

    def test_hsp_union_does_not_count_overlap_twice(self):
        self.assertEqual(chain_coverage([(1,50,100,249,20),(41,90,220,369,35)]),90)
        self.assertEqual(chain_coverage([(1,50,400,251,20),(41,90,280,131,35)]),90)
        self.assertEqual(chain_coverage([(1,50,100,249,20),(41,90,309,160,35)]),50)

    def test_local_blocks_have_independent_anchors_and_cover_seven_species(self):
        focal={key(r) for f in (*CORE,AUDIT) for r in members(f,"provisional")}
        blocks=list(tsv(A/"seven_species_collinearity.tsv"))
        self.assertEqual(set(SPECIES),{r[c] for r in blocks for c in ("species_a","species_b")})
        for r in blocks:
            self.assertTrue({r["gene_a"],r["gene_b"]}<=focal)
            for side in ("left","right"):
                anchors=r[f"{side}_anchors"].split(";")
                self.assertEqual(len(anchors),int(r[f"{side}_count"]))
                self.assertGreaterEqual(len(anchors),2)
                self.assertFalse({g for pair in anchors for g in pair.split("=")} & focal)

    def test_group_members_conserve_freeze_and_separate_relationships(self):
        table=list(tsv(A/"orthology_group_members.tsv"))
        pairwise=list(tsv(A/"pairwise_evolutionary_evidence.tsv"))
        for family in CORE:
            for cohort in ("strict","provisional"):
                expected={key(r):r["original_id"] for r in members(family,cohort)}
                rows=[r for r in table if (r["family"],r["cohort"])==(family,cohort)]
                self.assertEqual(len(rows),len(expected))
                self.assertEqual({key(r):r["protein_id"] for r in rows},expected)
        for row in pairwise:
            s=row["relationship"]
            if s=="collinear_orthology_candidate":
                self.assertNotEqual(row["species_a"],row["species_b"])
                self.assertEqual(row["bilateral_support"],"True")
                self.assertNotEqual(row["cohort_protein_hit"],"NA")
            if s.endswith("paralog_candidate"):
                self.assertEqual(row["lineage_a"],row["lineage_b"])
        for r in tsv(A/"ABD_homeolog_groups.tsv"):
            if r["group_status"]=="triad":
                self.assertEqual(r["edges"],"3")
                self.assertTrue(all(r[s]!="NA" and ";" not in r[s] for s in "ABD"))

    def test_genomic_windows_accounted_for(self):
        for r in tsv(A/"copy_slot_audit.tsv"):
            if r["projection_status"]=="search_interval":
                self.assertNotIn(r["genomic_status"],("","NA"))
                self.assertLessEqual(int(r["end"])-int(r["start"])+1,750000)
                self.assertGreaterEqual(float(r["ambiguous_fraction"]),0)
                self.assertLessEqual(float(r["translated_query_coverage"]),1)
            if r["genomic_status"]=="annotation_gap_candidate":
                self.assertEqual(r["all_overlapping_GFF_gene_features"],"NA")

    def test_460_frozen_exclusions_and_cohort(self):
        rows=list(tsv(B/"SDR460A_member_audit.tsv"))
        self.assertEqual(Counter(r["cohort"] for r in rows),{"evidence_rich":105,"other_17":17})
        self.assertEqual(len({r["stable_locus_key"] for r in rows}),122)
        self.assertTrue(all(r["frozen_strict"]=="False" and
                            "missing_compatible_core_or_FAR" in r["frozen_strict_exclusion_reasons"].split(";")
                            for r in rows))
        self.assertTrue(all(r["B32_model_coverage"]!="NA" for r in rows))

    def test_boundary_alignment_members_and_reference_sha(self):
        reference={r["tip_id"]:r for r in tsv(D/"reference_sequence_inventory.tsv") if r["status"]=="verified"}
        for label,s in fasta(D/"new_reference_proteins.fasta"):
            self.assertEqual(hashlib.sha256(s).hexdigest(),reference[label]["sequence_sha256"])
        audit=list(tsv(D/"boundary_candidate_reassessment.tsv"))
        for phase in ("expanded","without_shared_full_length"):
            d=D/phase
            align=dict(fasta(d/"alignment.fasta"))
            tree=Phylo.read(d/"ml.treefile","newick")
            self.assertEqual(set(align),{t.name for t in tree.get_terminals()})
            self.assertEqual(sum(r["scenario"]==phase for r in audit),29)
            if phase=="without_shared_full_length":
                self.assertTrue(all(r["cluster"]!="04fce15dfb54ea02" for r in
                                    tsv(D/"scenario_reference_membership.tsv") if r["scenario"]==phase and r["included"]=="True"))

    def test_expression_receipts_and_read_evidence(self):
        for r in tsv(D/"expression_source_manifest.tsv"):
            p=RUN/"rna"/f'{r["run"]}_1.sampled.fastq.gz'
            self.assertEqual(sha(p),r["fastq_prefix_sha256"])
            self.assertGreater(int(r["assessed_reads"]),0)
        for r in tsv(D/"junction_read_audit.tsv"):
            if r["status"]=="local_splice_read_support":
                self.assertEqual(r["kind"],"spliced_junction")
                self.assertGreater(int(r["matching_reads"]),0)
                self.assertEqual(r["outside_locus_cdna_matches"],"NA")
        rows=list(tsv(D/"disputed_transcript_evidence.tsv"))
        self.assertEqual(len(rows),11)
        self.assertTrue(all(r["translation_evidence"].startswith("missing") for r in rows))

    def test_figure_pdf(self):
        pages=PdfReader(A/"figures/phylogeny_collinearity.pdf").pages
        self.assertEqual(len(pages),8)
        for i,f in enumerate(CORE):
            for j,cohort in enumerate(("strict","provisional")):
                page=pages[2*i+j].extract_text()
                self.assertIn(f,page)
                self.assertIn(cohort.capitalize(),page)

    def test_formal_input_hashes(self):
        rows=list(tsv(OUT/"input_sha256.tsv"))
        for s in SPECIES:
            official=[r for r in rows if f"database/genomes/{s}/raw/" in r["path"]]
            self.assertEqual(len(official),3)
            self.assertTrue(all(r["status"]=="matched" for r in official))
        self.assertFalse(any(r["status"]=="mismatch" for r in rows))


if __name__=="__main__":
    unittest.main(verbosity=2)
