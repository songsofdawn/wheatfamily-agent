"""读取官方冻结文件，局部保留目标序列和 GFF3 特征。"""

from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from validate_genomes import (  # noqa: E402
    CODONS, attributes, fasta_records, main_chromosome, relation_values, without_namespace,
)

SDR = Path("projects/SDR")
OUT = SDR / "phase05b"
B2 = SDR / "phase03b2"
TREE = SDR / "phase03c/SDR117E/strict"
MANIFEST = Path("database/metadata/genome_manifest.tsv")
STRICT = B2 / "datasets/strict_comparison_set.tsv"
MAPPING = B2 / "integration/sequences/sequence_id_mapping.tsv"
EVIDENCE = B2 / "integration/Triticeae_SDR_isoform_evidence.tsv"
COORDS = SDR / "phase04e/SDR117E_Locus_Coordinates.tsv"
CONFIG = Path("config/species.yaml")
GENOME_STATS = Path("database/metadata/genome_statistics.tsv")
TARGETS = {
    "Ta": ("TraesCS4A03G0970700", "TraesCS7A03G0214000"),
    "Td": ("TRITD4Av1G234280", "TRITD7Av1G026230"),
    "Tu": ("TuG1812S0002700900.01",),
}
ASSEMBLIES = {"Ta": "GCA_018294505.1", "Td": "GCA_900231445.1", "Tu": "GCA_003073215.1"}
COMPLEMENT = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")


def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_rows(name, data):
    with (OUT / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def sha_file(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def sha_text(sequence):
    return hashlib.sha256(sequence).hexdigest() if sequence is not None else "NA"


def selected_fasta(path, selected):
    headers, sequences = set(), {}
    for header, sequence in fasta_records(path):
        key = header[0]
        if key in headers:
            raise ValueError(f"重复 FASTA ID {path} {key}")
        headers.add(key)
        if key in selected:
            sequences[key] = sequence
    return headers, sequences


@dataclass(frozen=True)
class Feature:
    seqid: str
    kind: str
    start: int
    end: int
    strand: str
    phase: str
    attrs: dict

    @property
    def size(self):
        return self.end - self.start + 1

    @property
    def interval(self):
        return f"{self.start}-{self.end}"

    @property
    def key(self):
        return self.attrs.get("ID", "")


def read_annotation(path, targets):
    """一次流式读取，保留局部全结构和分母所需的 Parent 链。"""
    target_spans = defaultdict(list)
    for row in targets:
        target_spans[row["chromosome"]].append((int(row["start"]), int(row["end"])))
    genes, transcripts, cds_links = {}, {}, defaultdict(set)
    local, extents = [], {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            seqid, source, kind, lo, hi, score, strand, phase, raw = line.rstrip("\r\n").split("\t")
            lo, hi = int(lo), int(hi)
            if lo < 1 or hi < lo:
                raise ValueError(f"GFF3 坐标无效 {path} {seqid} {lo} {hi}")
            extents[seqid] = max(hi, extents.get(seqid, 0))
            in_window = any(lo <= end and hi >= start for start, end in target_spans.get(seqid, ()))
            if not in_window and kind not in {"gene", "mRNA", "transcript", "CDS"}:
                continue
            attrs = attributes(raw)
            key = attrs.get("ID", "")
            parents = relation_values(attrs, "Parent")
            if in_window:
                local.append(Feature(seqid, kind, lo, hi, strand, phase, attrs))
            if kind == "gene" and attrs.get("biotype") == "protein_coding":
                if key in genes or not key:
                    raise ValueError(f"蛋白编码 gene ID 重复或为空 {path} {key}")
                genes[key] = (seqid, strand)
            elif kind in {"mRNA", "transcript"}:
                if key in transcripts or not key:
                    raise ValueError(f"transcript ID 重复或为空 {path} {key}")
                transcripts[key] = (attrs.get("transcript_id", without_namespace(key)), parents, seqid, strand)
            elif kind == "CDS":
                protein = attrs.get("protein_id", without_namespace(key))
                for parent in parents:
                    cds_links[parent].add((seqid, strand, protein, phase in {"0", "1", "2"}))
    return local, genes, transcripts, cds_links, extents


def count_coding(genes, transcripts, cds_links, cds_ids, protein_ids):
    supported = set()
    for key, (transcript, parents, seqid, strand) in transcripts.items():
        links = cds_links.get(key)
        if not links or transcript not in cds_ids or strand not in {"+", "-"}:
            continue
        if all(chrom == seqid and direction == strand and protein in protein_ids and valid_phase
               for chrom, direction, protein, valid_phase in links):
            supported.update(parent for parent in parents if genes.get(parent) == (seqid, strand))
    return Counter(genes[parent][0] for parent in supported), supported


def scan_genome(path, spans):
    """分块统计所有 seqid 的长度，只在内存保留先导窗口。"""
    lengths, fragments = {}, defaultdict(bytearray)
    with gzip.open(path, "rb") as handle:
        title = handle.readline()
        if not title.startswith(b">"):
            raise ValueError(f"缺少 FASTA 标题 {path}")
        seqid, offset = title[1:].split()[0].decode(), 0
        while chunk := handle.read(4 * 1024 * 1024):
            for index, section in enumerate(chunk.split(b">")):
                if index:
                    if seqid in lengths or not offset:
                        raise ValueError(f"重复或空 FASTA 序列 {seqid}")
                    lengths[seqid] = offset
                    title, newline, section = section.partition(b"\n")
                    if not newline:
                        title += handle.readline()
                    seqid, offset = title.split()[0].decode(), 0
                bases = section.translate(None, b" \t\r\n")
                end = offset + len(bases)
                for start, stop, key in spans.get(seqid, ()):
                    if max(start - 1, offset) < min(stop, end):
                        fragments[key].extend(bases[max(start - 1 - offset, 0):min(stop - offset, len(bases))])
                offset = end
        if seqid in lengths or not offset:
            raise ValueError(f"重复或空 FASTA 序列 {seqid}")
        lengths[seqid] = offset
    return lengths, {key: bytes(value).upper() for key, value in fragments.items()}


def ordered(parts, strand):
    return sorted(parts, key=lambda entry: (entry.start, entry.end), reverse=strand == "-")


def rebuild_cds(parts, strand, reference, reference_start):
    """相位只用于核验衔接，全部 GFF3 CDS 碱基按转录方向拼接。"""
    expected, chunks, total = [], [], 0
    for part in ordered(parts, strand):
        lo, hi = part.start - reference_start, part.end - reference_start + 1
        if lo < 0 or hi > len(reference) or lo >= hi or part.strand != strand:
            raise ValueError("CDS 片段超出官方窗口或链方向不一致")
        expected.append(str((-total) % 3))
        fragment = reference[lo:hi]
        if strand == "-":
            fragment = fragment.translate(COMPLEMENT)[::-1]
        chunks.append(fragment)
        total += part.size
    return b"".join(chunks), expected


def translate(sequence):
    return bytes(CODONS.get(sequence[i:i + 3], ord("X")) for i in range(0, len(sequence) - 2, 3))


def validated_sources():
    items = [row for row in rows(MANIFEST) if row["species_id"] in TARGETS
             and row["file_type"] in {"genome", "gff3", "cds", "protein"}]
    if len(items) != 12:
        raise ValueError("官方锁定文件缺失或重复")
    sources, receipt = defaultdict(dict), []
    for row in items:
        path = Path(row["local_path"])
        digest = sha_file(path)
        if (digest != row["local_sha256"] or path.stat().st_size != int(row["observed_size_bytes"])
                or row["assembly_accession"] != ASSEMBLIES[row["species_id"]]
                or row["database_release"] != "63" or not row["validation_status"].startswith("file_verified_")):
            raise ValueError(f"官方输入与锁定清单不一致 {path}")
        sources[row["species_id"]][row["file_type"]] = row
        receipt.append(dict(path=path.as_posix(), role=row["file_type"], species=row["species_id"],
                            assembly=row["assembly_accession"], annotation=row["annotation_version"],
                            release=row["database_release"], source=row["download_url"],
                            bytes=path.stat().st_size, sha256=digest, archive_sha256=row["local_sha256"]))
    return sources, receipt
