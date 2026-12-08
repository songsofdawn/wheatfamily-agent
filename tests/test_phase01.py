import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from discover_genome_sources import select_filename
from download_genomes import download_one, stream_https, stream_segments, verify_file
from validate_genomes import check_reference_chromosomes, compare_translation, scan_genome, scan_gff


class Phase01Test(unittest.TestCase):
    def setUp(self):
        context = TemporaryDirectory()
        self.addCleanup(context.cleanup)
        self.root = Path(context.name)
        self.settings = {"attempts": 1, "idle_timeout_seconds": 1}
        self.row = dict(file_type="genome", species_id="Test", local_path="genome.fa.gz",
                        expected_size_bytes="NA", official_blocks="NA", official_checksum="NA",
                        download_url="https://example.invalid/genome.fa.gz", validation_status="pending")

    def test_failed_download_does_not_publish(self):
        with patch("download_genomes.curl", return_value=subprocess.CompletedProcess([], 28, b"000", b"timeout")):
            with self.assertRaisesRegex(OSError, "timeout"):
                download_one(self.root, self.settings, self.row)
        self.assertFalse((self.root / self.row["local_path"]).exists())

    def test_https_range_resume_requires_exact_content_range(self):
        part = self.root / "genome.fa.gz.part"
        part.write_bytes(b"abc")
        row = self.row | {"download_url": "https://ftp.ebi.ac.uk/example.gz", "expected_size_bytes": "5"}
        settings = self.settings | {"no_proxy_hosts": "ftp.ebi.ac.uk", "connect_timeout_seconds": 1,
                                    "transfer_timeout_seconds": 3}
        response = MagicMock()
        response.status = 206
        response.geturl.return_value = row["download_url"]
        response.headers = {"Content-Range": "bytes 0-4/5"}
        response.read1.return_value = b"de"
        with patch("download_genomes.build_opener") as opener:
            opener.return_value.open.return_value.__enter__.return_value = response
            self.assertNotEqual(stream_https(settings, row, part, 3).returncode, 0)
            self.assertEqual(part.read_bytes(), b"abc")
            response.headers = {"Content-Range": "bytes 3-4/5"}
            self.assertEqual(stream_https(settings, row, part, 3).returncode, 0)
        self.assertEqual(part.read_bytes(), b"abcde")

    def test_segmented_resume_appends_bytes_in_order(self):
        data = b"abcdefghij"
        part = self.root / "genome.fa.gz.part"
        part.write_bytes(data[:2])
        row = self.row | {"expected_size_bytes": str(len(data))}
        settings = self.settings | {"https_segments": 2}

        def write_range(settings, row, segment, start, stop, proxy=None):
            with segment.open("ab") as handle:
                handle.write(data[start:stop])
            return subprocess.CompletedProcess([], 0, b"206", b"")

        with patch("download_genomes.SEGMENT_BYTES", 4), patch("download_genomes.stream_https", side_effect=write_range):
            self.assertEqual(stream_segments(settings, row, part, 2).returncode, 0)
        self.assertEqual(part.read_bytes(), data)
        self.assertEqual(list(self.root.iterdir()), [part])

    def test_html_rejected(self):
        path = self.root / "genome.fa.gz"
        path.write_bytes(b"<html>Not found</html>")
        with self.assertRaisesRegex(ValueError, "gzip"):
            verify_file(path, self.row, self.settings)

    def test_corrupt_gzip_rejected(self):
        path = self.root / "genome.fa.gz"
        path.write_bytes(gzip.compress(b">1\nACTG\n")[:-5])
        with self.assertRaises((EOFError, gzip.BadGzipFile)):
            verify_file(path, self.row, self.settings)

    def test_duplicate_ids(self):
        path = self.root / "genome.fa.gz"
        path.write_bytes(gzip.compress(b">1\nACGT\n>1\nAC\n"))
        _, stats = scan_genome(path, ["1"])
        self.assertEqual(stats["duplicate_ids"], 1)
        self.assertEqual(stats["sequence_count"], 2)
        self.assertEqual(stats["total_bases"], 6)

    def test_gff_unknown_chromosome_and_discontinuous_id(self):
        path = self.root / "genes.gff3"
        path.write_text("##gff-version 3\nchr2\tsrc\tCDS\t1\t3\t.\t+\t0\tID=CDS:one\n"
                        "chr2\tsrc\tCDS\t7\t9\t.\t+\t0\tID=CDS:one\n", encoding="utf-8")
        gff = scan_gff(path, {"chr1": 10})
        self.assertEqual(gff.unknown, {"chr2"})
        self.assertEqual(gff.issues["features_on_unknown_seqids"], 2)
        self.assertEqual(gff.issues["conflicting_gff_ids"], 0)

    def test_space_in_assembly_name(self):
        name = "Aegilops_tauschii.Aet_v4.0.dna.toplevel.fa.gz"
        self.assertEqual(select_filename("genome", {name}, "Aet v4.0", 63), name)

    def test_explain_observed_translation_patterns(self):
        self.assertEqual(compare_translation(b"CTGGCTTAA", b"MA"), "alternative_start")
        self.assertEqual(compare_translation(b"ATGGCTA", b"MA"), "terminal_incomplete_codon")
        self.assertEqual(compare_translation(b"ATGGCTA", b"MK"), "mismatch")
        self.assertEqual(compare_translation(b"CTGGCNTAA", b"MA"), "alternative_start")
        self.assertEqual(compare_translation(b"TTGCGNTA", b"MR"), "alternative_start_and_terminal_incomplete_codon")
        self.assertEqual(compare_translation(b"ATGGCNTG", b"MA"), "terminal_incomplete_codon")

    def test_reference_chromosome_lengths(self):
        path = self.root / "sequence_report.txt"
        path.write_text("sequence-name\tsequence-length\tsequence-role\treplicon-type\n"
                        "1A\t20\tassembled-molecule\tChromosome\n"
                        "2A\t35\tassembled-molecule\tChromosome\n", encoding="utf-8")
        result = check_reference_chromosomes(path, {"chr1A": 20, "2A": 30}, ["1A", "2A"])
        self.assertEqual(result["ena_lengths_matched"], 1)
        self.assertEqual(result["ena_chromosome_length_differences"], "2A=30/35")


if __name__ == "__main__":
    unittest.main()
