"""Phase 04 的相对路径、输入和审计表。"""
import csv
import gzip
import hashlib
from pathlib import Path

OUT = Path(__file__).resolve().parent.relative_to(Path.cwd())
SDR = OUT.parent
C = SDR / "phase03c"
B = SDR / "phase03b2"
A = SDR / "phase03a"
RUN = OUT / "runs"
CORE = ("SDR114C", "SDR117E", "SDR119C", "SDR368C")
AUDIT = "SDR460A"
SPECIES = ("Ta", "Td", "Tdic", "Tu", "Aet", "Sc", "Hv")
DIAMOND = (A / "runs/diamond/diamond.exe").resolve()
FIELDS = "qseqid sseqid pident qlen slen qstart qend sstart send evalue bitscore".split()
WINDOW = 12


def tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def emit(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fasta(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rb") as handle:
        key, parts = None, []
        for line in handle:
            if line.startswith(b">"):
                if key is not None:
                    yield key, b"".join(parts)
                key, parts = line[1:].split()[0].decode(), []
            else:
                parts.append(line.strip())
        if key is not None:
            yield key, b"".join(parts)


def put_fasta(path, rows):
    with path.open("wb") as handle:
        for key, seq in rows:
            handle.write(b">" + key.encode() + b"\n" + seq + b"\n")


def members(family, cohort):
    return [r for r in tsv(C / family / cohort / "members.tsv") if r["role"] == "member"]


def key(r):
    return f'{r["species"]}|{r["gene_id"]}'


def manifest():
    return {(r["species_id"], r["file_type"]): r
            for r in tsv("database/metadata/genome_manifest.tsv") if r["species_id"] in SPECIES}


def joined(items):
    return ";".join(map(str, items)) or "NA"
