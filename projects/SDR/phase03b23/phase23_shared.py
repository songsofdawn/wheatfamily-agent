"""Phase 03B-2.3 和 03C 的归档校验及输出清单。"""
from collections import defaultdict
from pathlib import Path
import sys

AUDIT = Path(__file__).resolve().parent
SDR = AUDIT.parent
MANUAL = SDR / "phase03b22/manual_review"
sys.path.insert(0, str(MANUAL))
from build_evidence import ROOT, emit, fasta_records, relative, read_json, require, sha256, tsv, dump
from evidence import yes

SPECIES = ("Ta", "Td", "Tdic", "Tu", "Aet", "Hv", "Sc")
MODES = ("baseline", "primary", "control")
CAT = SDR / "phase03b2/integration"
REF = SDR / "phase02b/reference"
TARGETS = ("AET1Gv20441900", "TuG1812G0100001929.01", "HORVU.MOREX.r3.1HG0047060")


def grouped(rows, *keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[key] for key in keys)].append(row)
    return result


def write(path, body):
    path.write_text(body.strip() + "\n", encoding="utf-8")


def fasta(path, records):
    from families.build_reference_catalog import write_fasta
    write_fasta(path, records)


def checked(path, entry):
    require(path.stat().st_size == int(entry["bytes"]) and sha256(path) == entry["sha256"],
            f"归档摘要不符 {relative(path)}")


def artifact_manifest(directory, **metadata):
    artifacts = {relative(p): dict(bytes=p.stat().st_size, sha256=sha256(p))
                 for p in sorted(directory.rglob("*"))
                 if p.is_file() and p.name != "run_manifest.json" and "__pycache__" not in p.parts}
    dump(directory / "run_manifest.json", metadata | {"artifacts": artifacts})


def table(headers, rows):
    def line(values):
        return "| " + " | ".join(str(x).replace("|", "\\|") for x in values) + " |"
    return "\n".join(line(row) for row in (headers, ["---"] * len(headers), *rows))
