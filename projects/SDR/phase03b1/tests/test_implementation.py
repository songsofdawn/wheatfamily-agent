import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from classify_species import coord_audit, homology, integrity
from inputs import select


class PilotImplementationTests(unittest.TestCase):
    def test_gff_ensembl_assembly_and_cds_parent(self):
        with TemporaryDirectory() as directory:
            gff = Path(directory)/"fixture.gff3"
            gff.write_text(
                "##gff-version 3\n"
                "##sequence-region chr1 1 100\n"
                "#!genome-build-accession GCA_fixture.1\n"
                "chr1\tfixture\tgene\t1\t30\t.\t+\t.\tID=gene:G\n"
                "chr1\tfixture\tmRNA\t2\t28\t.\t+\t.\tID=transcript:T;Parent=gene:G\n"
                "chr1\tfixture\tCDS\t3\t26\t.\t+\t0\tID=CDS:P;Parent=transcript:T\n",
                encoding="utf-8")
            source = {"Demo":{"assembly_accession":"GCA_fixture.1","files":{"gff3":str(gff)}}}
            relation = {"P":{"gff_gene_id":"gene:G","gff_transcript_id":"transcript:T","gff_protein_id":"CDS:P","seqid":"chr1"}}
            with patch("classify_species.catalog",return_value=source):
                positions, qc = coord_audit("Demo",relation)
            self.assertEqual(qc["checked_protein_gff_mappings"],1)
            self.assertEqual(positions["transcript:T"]["start"],2)

    def test_old_homology_thresholds_are_inclusive(self):
        passed={"pident":40,"query_coverage":0.6,"target_coverage":0.6}
        self.assertTrue(homology(passed))
        self.assertFalse(homology(passed | {"query_coverage":0.599}))
        self.assertFalse(homology(passed | {"pident":39.99}))

    def test_short_sequence_is_not_truncated_by_length_alone(self):
        row={"translation_status":"exact","status":"probable","far_architecture":False}
        state, _, flagged = integrity("ACD"*45,row,[],{}, {})
        self.assertEqual(state,"apparently_intact")
        self.assertFalse(flagged)

    def test_selection_respects_readiness_and_background(self):
        inventory = [
            dict(species="D", representative_role="D_diploid",taxonomic_group="Triticeae",
                 data_status="READY",selection_priority=0,genome_n_fraction=0.02),
            dict(species="bad", representative_role="AB_allotetraploid",taxonomic_group="Triticeae",
                 data_status="PARTIAL",selection_priority=2,genome_n_fraction=0.0),
            dict(species="AB", representative_role="AB_allotetraploid",taxonomic_group="Triticeae",
                 data_status="READY",selection_priority=0,genome_n_fraction=0.03),
            dict(species="out", representative_role="distant_diploid",taxonomic_group="Oryzeae",
                 data_status="READY",selection_priority=2,genome_n_fraction=0.0),
        ]
        self.assertEqual(select(inventory), ["D","AB"])
