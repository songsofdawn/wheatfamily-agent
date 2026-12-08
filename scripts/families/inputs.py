"""共享的序列、注释与 Phase 01 输入读取。"""

from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser

from common import compression_open, read_tsv
from io import TextIOWrapper


PROJECT = Path("projects/SDR")
MAPPING = "gene_transcript_protein.tsv"
BENCHMARK_SPECIES = ("At", "Os")


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fasta(path):
    with TextIOWrapper(compression_open(path), encoding="utf-8") as handle:
        for title, sequence in SimpleFastaParser(handle):
            yield title.split()[0], sequence.upper().rstrip("*")


def annotation(path):
    proteins = defaultdict(list)
    for row in read_tsv(path):
        if row["protein_fasta_id"] not in ("NA", ""):
            proteins[row["protein_fasta_id"]].append(row)
    return dict(proteins)


def mapping_path(root, species):
    return root / "database/genomes" / species / "processed" / MAPPING


def phase01_inputs(root, full=False):
    metadata = root / "database/metadata"
    catalog = json.loads((metadata / "genome_catalog.json").read_text(encoding="utf-8"))
    manifest = {(r["species_id"], r["file_type"]): r for r in read_tsv(metadata / "genome_manifest.tsv")}
    cross = {r["species_id"]: r for r in read_tsv(metadata / "cross_file_consistency.tsv")}
    stats = {(r["species_id"], r["file_type"]): r for r in read_tsv(metadata / "annotation_statistics.tsv")}
    species_entries = catalog["species"]
    if catalog["status"] != "COMPLETE" or len(species_entries) != 9:
        raise ValueError("Phase 01 目录未记录九个物种通过验收")
    rows = []
    for species, entry in species_entries.items():
        if (entry["status"], entry["qc"]["status"], cross[species]["status"], str(entry["database_release"])) != (
                "READY", "passed", "passed", "63"):
            raise ValueError(f"{species} 的 Phase 01 验收或发布版本不符")
        for kind, relative in entry["files"].items():
            path = root / relative
            record = manifest[species, kind]
            if (record["local_path"] != relative or not record["validation_status"].startswith("file_verified_")
                    or not path.is_file() or path.stat().st_size != int(record["observed_size_bytes"])):
                raise ValueError(f"{species} {kind} 文件与 Phase 01 清单不符")
            digest = sha256(path) if full and kind in {"protein", "cds", "gff3"} else "NA"
            if digest != "NA" and digest != record["local_sha256"]:
                raise ValueError(f"{species} {kind} 文件 SHA-256 与 Phase 01 清单不符")
            rows.append(dict(species=species, input=kind, path=relative, bytes=path.stat().st_size,
                             verification="sha256_matched" if digest != "NA" else "manifest_size_matched",
                             sha256=digest))
        path = mapping_path(root, species)
        if not path.is_file():
            raise ValueError(f"{species} 缺少 Phase 01 ID 映射")
        if full:
            protein_ids = Counter(identifier for identifier, _ in fasta(root / entry["files"]["protein"]))
            if len(protein_ids) != int(stats[species, "protein"]["sequence_count"]) or any(
                    count != 1 for count in protein_ids.values()):
                raise ValueError(f"{species} 蛋白 FASTA 记录数或 ID 与 Phase 01 统计不符")
            map_ids = annotation(path)
            if protein_ids.keys() != map_ids.keys():
                raise ValueError(f"{species} 蛋白 FASTA 与映射的 ID 集合不一致")
        rows.append(dict(species=species, input="id_mapping", path=path.relative_to(root).as_posix(),
                         bytes=path.stat().st_size, verification="protein_ids_matched" if full else "exists",
                         sha256=sha256(path) if full else "NA"))
    return species_entries, rows
