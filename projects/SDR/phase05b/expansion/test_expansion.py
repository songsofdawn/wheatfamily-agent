"""合成边界、实际数据和 05B-1 归档回归。"""

from collections import Counter
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from PIL import Image

from adapters import coding_background,linked_targets
from historical import motif_hits
from shared import FAMILIES, NA, OUT, PILOT, SPECIES, Feature, freeze, rows, scan_genome, unique, write_table
from structure import alternative_start_only, model_qc, protein_comparison, rebuild


def result(name):
    return list(rows(OUT/f"{name}.tsv"))


def feature(kind,start,end,phase=".",strand="+",**attrs):
    return Feature("test",kind,start,end,strand,phase,attrs)


class Contracts(unittest.TestCase):
    def test_forward_reverse_phase_and_split_codon(self):
        for strand,dna,coords in (("+",b"ATGACCCCAATAA",[(1,4,"0"),(9,13,"2")]),
                                  ("-",b"TTATTGGGGTCAT",[(10,13,"0"),(1,5,"2")])):
            gene=feature("gene",1,13,strand=strand)
            data,phases,status=rebuild([feature("CDS",a,b,p,strand) for a,b,p in coords],gene,gene,dna)
            self.assertEqual((data,phases,status),(b"ATGAAATAA",["0","2"],"continuous"))

    def test_partial_phase_keeps_cds_bases(self):
        gene=feature("gene",1,13)
        cds,expected,status=rebuild([feature("CDS",1,4,"1"),feature("CDS",9,13,"0")],
                                    gene,gene,b"ATGACCCCAATAA")
        self.assertEqual((cds,expected,status),(b"ATGAAATAA",["1","0"],"partial_continuous"))

    def test_terminal_stop_and_incomplete_codon(self):
        self.assertIs(protein_comparison(b"ATGAAATAA",b"MK"),True)
        self.assertIs(protein_comparison(b"ATGAAATAAC",b"MK"),NA)
        self.assertTrue(alternative_start_only("TTGAAATAA","LK*","MK"))
        self.assertFalse(alternative_start_only("TTGAAATAA","LR*","MK"))

    def test_multiple_parents_share_exon(self):
        gene=feature("gene",1,13,ID="gene:g",gene_id="g")
        exon=feature("exon",1,9,Parent="transcript:t1,transcript:t2")
        loci,children=linked_targets([gene,exon],[dict(gene_id="g",stable_locus_key="Ta|assembly|g")])
        self.assertEqual(len(loci),1)
        self.assertEqual(children["transcript:t1"],children["transcript:t2"])

    def test_duplicate_keys_and_cross_species_homonyms(self):
        vals=[dict(k="Ta|a|g|t"),dict(k="Td|b|g|t")]
        self.assertEqual(len(unique(vals,lambda r:r["k"])),2)
        with self.assertRaises(ValueError):
            unique(vals+[vals[0]],lambda r:r["k"])

    def test_streamed_title_across_chunk_boundary(self):
        n=4*1024*1024
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"fixture.gz"
            with gzip.open(path,"wb") as stream:
                stream.write(b">1\n"+b"A"*(n-2)+b"\n>unplaced fixture\nAAC\nGT\n")
            lengths,capture=scan_genome(path,{"1":[(n-3,n-2,"at_end")],"unplaced":[(2,5,"u")]})
        self.assertEqual(lengths,{"1":n-2,"unplaced":5})
        self.assertEqual(capture,{"at_end":b"AA","u":b"ACGT"})

    def test_denominator_gene_dedup_and_legal_phase_only(self):
        genes={"g":("1","+")}
        tx={"t1":("t1",["g"],"1","+"),"t2":("t2",["g"],"1","+")}
        links={"t1":{("1","+","p",True,True)},"t2":{("1","+","p",True,True)}}
        count,keys=coding_background(genes,tx,links,{"t1","t2"},{"p"},set(),set())
        self.assertEqual((count,keys),({"1":1},{"g"}))

    def test_empty_table_header(self):
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"empty.tsv"
            write_table(path,[],("stable_locus_key","reason"))
            self.assertEqual(path.read_text(),"stable_locus_key\treason\n")

    def test_overlaps_and_msa_guard(self):
        self.assertEqual([m[1] for m in motif_hits("YYAAKK") if m[0]=="catalytic_YxxxK_like"],[1,2])
        with self.assertRaises(ValueError):
            motif_hits("YAAAK","-YGGGK")

    def test_missing_utr_and_model_specific_failure(self):
        gene=feature("gene",1,9)
        tx=feature("mRNA",1,9,ID="transcript:t")
        base=dict(stable_locus_key="Ta|a|g")
        parts=[feature("exon",1,9),feature("CDS",1,9,"0",protein_id="p")]
        asset=dict(cds={"t":"ATGAAATAA"},protein={"p":"MK"},duplicate_cds=[],duplicate_protein=[])
        good=model_qc(base,gene,tx,parts,b"ATGAAATAA",asset,{})
        bad=model_qc(base,gene,tx,[parts[0],feature("CDS",1,9,"2",protein_id="p")],b"ATGAAATAA",asset,{})
        self.assertTrue(good["codon_eligible"])
        self.assertFalse(bad["codon_eligible"])
        self.assertEqual(good["utr5_state"],"not_explicit")
        self.assertEqual(good["utr5_explicit_nt"],NA)
        self.assertEqual(model_qc(base,gene,tx,parts,b"ATGAAATAA",asset,{})["model_qc"],"PASS")


class RealResults(unittest.TestCase):
    def test_freeze_and_unique_loci(self):
        actual=result("locus_features")
        self.assertEqual({r["stable_locus_key"] for r in actual},{r["stable_locus_key"] for r in freeze()})
        self.assertEqual(len(actual),316)
        tu=[r for r in actual if r["gene_id"]=="TuG1812S0002700900.01"]
        self.assertEqual(len(tu),1)
        self.assertEqual((tu[0]["SDR_family"],tu[0]["chromosome"],tu[0]["sequence_type"]),
                         ("SDR119C","TuUngrouped_contig_6377","unplaced"))

    def test_adapters_and_provenance(self):
        self.assertEqual({r["species_id"] for r in result("species_adapter_audit") if r["adapter_status"]=="PASS"},set(SPECIES))
        self.assertEqual(sum(r["role"] in ("gff3","genome","cds","protein") and r["status"]=="verified"
                             for r in result("input_manifest")),28)
        tested=result("adapter_test_results")
        for s in SPECIES:
            self.assertEqual({r["strand"] for r in tested if r["species_id"]==s and r["status"]=="PASS"},{"+","-"})

    def test_all_transcripts_retained_with_explicit_qc(self):
        iso=result("isoform_features")
        self.assertEqual(len(iso),len({r["transcript_key"] for r in iso}))
        counts=Counter(r["stable_locus_key"] for r in iso)
        self.assertTrue(all(r["official_transcript_count"]==str(counts[r["stable_locus_key"]]) for r in result("locus_features")))
        exceptions=result("exceptions")
        for r in iso:
            if r["model_qc"]!="PASS":
                self.assertTrue(any(e["stable_locus_key"]==r["stable_locus_key"] and e["transcript_id"]==r["transcript_id"]
                                    for e in exceptions))

    def test_tree_roles_references_and_td_mismatch(self):
        trees=result("tree_tip_reconciliation")
        self.assertTrue(all(r["member_hash_ok"]==r["alignment_input_equal"]==r["official_sha_ok"]=="True" for r in trees))
        self.assertTrue(all(r["strict_counted"]=="False" for r in result("tree_auxiliary_tips")))
        td=next(r for r in trees if r["gene_id"]=="TRITD7Av1G026230")
        self.assertEqual((td["tip_id"],td["tree_transcript_id"],td["evidence_transcript_id"],td["status"]),
                         ("L064","TRITD7Av1G026230.1","TRITD7Av1G026230.8","historical_tree_isoform_differs"))
        self.assertFalse(any(r["transcript_id"]==td["evidence_transcript_id"] and r["msa_start"]!=NA
                             for r in result("motif_occurrences")))

    def test_pilot_structure_tree_and_denominators(self):
        models={(r["stable_locus_key"],r["transcript_id"]):r for r in result("isoform_features")}
        for old in rows(PILOT/"isoform_structure.tsv"):
            now=models[old["stable_locus_key"],old["transcript_id"]]
            for field in ("cds_coordinates_phase","exon_coordinates","strand","cds_nt"):
                self.assertEqual(now[field],old[field])
            self.assertEqual(now["cds_exact"],now["protein_exact"])
            self.assertEqual(now["protein_exact"],"True")
        by_locus={r["stable_locus_key"]:r for r in result("tree_tip_reconciliation")}
        for old in rows(PILOT/"tree_tip_reconciliation.tsv"):
            now=by_locus[old["stable_locus_key"]]
            self.assertEqual((now["tip_id"],now["actual_input_sha256"]),(old["tip_id"],old["input_sha256"]))
        den={(r["species_id"],r["group_type"],r["group_id"]):r for r in result("chromosome_denominators")}
        for old in rows(PILOT/"chromosome_denominators.tsv"):
            now=den[old["species_id"],old["group_type"],old["group_id"]]
            self.assertEqual((now["span_bp"],now["coding_loci"]),(old["span_bp"],old["mapped_protein_coding_genes"]))

    def test_denominators_and_distribution_conserve_total(self):
        den=result("chromosome_denominators")
        for species in SPECIES:
            group=[r for r in den if r["species_id"]==species]
            total=next(r for r in group if r["group_type"]=="total")
            for field in ("span_bp","coding_loci"):
                self.assertEqual(int(total[field]),sum(int(r[field]) for r in group if r["group_type"] not in ("total","subgenome")))
            self.assertEqual(total["difference_03b2"],"0")
        dist=result("family_distribution")
        self.assertEqual(sum(int(r["strict_loci_in_group"]) for r in dist if r["group_type"]=="total"),316)

    def test_real_figures_and_source_values(self):
        plots=result("figure_index")
        self.assertEqual(len(plots),13)
        for r in plots:
            self.assertGreater(len(ElementTree.parse(OUT/r["svg"]).getroot()),3)
            with Image.open(OUT/r["png"]) as image:
                self.assertGreater(min(image.size),900)
                self.assertGreater(image.info["dpi"][0],300)
            self.assertTrue(list(rows(OUT/r["data"])))
        raw=list(rows(OUT/"figure_data/01_family_composition.tsv"))
        self.assertEqual(raw,[r for r in result("species_family_summary") if r["species_id"]!="ALL"])
        main=[r for r in result("locus_features") if r["sequence_type"]=="chromosome"]
        figure=list(rows(OUT/"figure_data/03_chromosome_locations.tsv"))
        self.assertEqual({r["key"] for r in figure if r["record"]=="locus" and r["sequence_type"]=="chromosome"},
                         {r["stable_locus_key"] for r in main})

    def test_remaining_figure_data_matches_sources(self):
        def data(name):
            return list(rows(OUT/f"figure_data/{name}.tsv"))
        normalized=data("02_normalized_abundance")
        self.assertEqual(normalized,[r for r in result("species_family_summary") if r["species_id"]!="ALL"])
        self.assertEqual(data("04_chromosome_subgenome_density"),
                         [r for r in result("family_distribution") if r["group_type"] in ("chromosome","subgenome")])
        models=result("isoform_features")
        model_index={(r["stable_locus_key"],r["transcript_id"]):r for r in models}
        for name,fields in [("05_exon_intron_counts",("exon_count","intron_count")),("06_cds_protein_lengths",("cds_nt","protein_aa"))]:
            for row in data(name):
                src=model_index[row["stable_locus_key"],row["transcript_id"]]
                self.assertEqual([row[k] for k in fields],[src[k] for k in fields])
        fig7=[r for r in data("07_domain_motif_architecture") if r["record"]=="cohort_counts"]
        self.assertEqual(
            [(r["family"],r["cofactor_n"],r["yxxxk_n"],r["core_n"],r["far_n"]) for r in fig7],
            [(r["family"],r["cofactor_n"],r["yxxxk_n"],r["core_n"],r["far_n"])
             for r in result("species_family_summary") if r["species_id"]=="ALL"])
        for family in FAMILIES:
            for row in data(f"08_tree_structure_{family}"):
                if row["role"]=="strict_member":
                    original=model_index[row["stable_locus_key"],row["tree_transcript_id"]]
                    self.assertEqual(row["cds_coordinates_phase"],original["cds_coordinates_phase"])
        source={r["stable_locus_key"]:r for r in result("isoform_sensitivity")}
        for row in data("09_isoform_sensitivity"):
            self.assertTrue(all(row[k]==v for k,v in source[row["stable_locus_key"]].items()))
        for row in data("10_SDR117E_focal_isoforms"):
            if row["record"]=="model":
                self.assertEqual(row["cds_coordinates_phase"],
                                 model_index[row["stable_locus_key"],row["transcript_id"]]["cds_coordinates_phase"])


if __name__=="__main__":
    unittest.main(verbosity=2)
