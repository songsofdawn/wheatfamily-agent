"""Phase 03A.1 的只读输入、索引和共享接口。"""
from collections import defaultdict
import json
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
A = OUT.parent / "phase03a"
B = OUT.parent / "phase02b"
C = OUT.parent / "phase02c"
RUN = OUT / "runs"
sys.dont_write_bytecode = True
sys.path.insert(0, str(A))

from search import ROOT as PRIOR_ROOT, RULES, fasta_records, sha256, table, write_tsv
from families.inputs import fasta
from classify import ADMITTED, load_blast
from synteny_search import subgenome


FOCUS = ("SDR108E", "SDR110C", "SDR12C", "SDR65C", "SDR7C", "SDR1E", "SDR50E", "SDR93E")
ANOMALIES = {"reference_truncation", "possible_fusion", "extra_region", "partial_domain",
             "partial", "terminal_incomplete_codon", "alternative_start_and_terminal_incomplete_codon",
             "mismatch", "internal_stop", "genomic_cds_discordance", "nonzero_initial_phase",
             "inconsistent_internal_phase"}
GRASSES = {"Hv", "Os", "Oryza", "Oryza sativa subsp. japonica", "Sorghum", "Sorghum bicolor", "Zea", "Zea mays"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def archive(stem):
    return list(table(A / f"Ta_SDR_{stem}.tsv"))


def save(name, rows, fields=None):
    rows = list(rows)
    write_tsv(OUT / f"{name}.tsv", fields or list(rows[0]), rows)


def collect(rows, key):
    groups = defaultdict(list)
    for row in rows:
        groups[row[key]].append(row)
    return groups


def unique(rows, key):
    groups = collect(rows, key)
    check(all(len(rs) == 1 for rs in groups.values()), f"重复主键：{key}")
    return {k: rs[0] for k, rs in groups.items()}


def values(s):
    return [x for x in s.split(";") if x not in {"", "NA"}]


def joined(items):
    return ";".join(map(str, items)) or "NA"


def best_hit(rows):
    return max(rows, key=lambda r: (r["bitscore"], -r["evalue"], r["query_id"]), default={})


def qualified(h):
    return h["pident"] >= RULES["homology_identity"] and min(h["query_coverage"], h["target_coverage"]) >= RULES["homology_reciprocal_coverage"]


def input_catalog():
    path = ROOT / "database/metadata/genome_catalog.json"
    entry = json.loads(path.read_bytes())["species"]["Ta"]
    check(entry["assembly_accession"] == "GCA_018294505.1" and entry["status"] == "READY",
          "Phase 01 输入组装或验收状态不符")
    return {k: ROOT / v for k, v in entry["files"].items()}


def verify_archive():
    manifest = json.loads((A / "run_manifest.json").read_bytes())
    checks = {}
    for relative, record in manifest["artifacts"].items():
        path = ROOT / relative
        check(path.stat().st_size == record["bytes"] and sha256(path) == record["sha256"], f"历史产物校验不符：{relative}")
        checks[relative] = record["sha256"]
    for row in archive("input_audit"):
        relative = row["path"]
        check(sha256(ROOT / relative) == row["sha256"], f"历史输入校验不符：{relative}")
        checks[relative] = row["sha256"]
    official = {r["file_type"]: r for r in table(ROOT / "database/metadata/genome_manifest.tsv")
                if r["species_id"] == "Ta"}
    cdna = input_catalog()["cdna"]
    record = official["cdna"]
    actual = sha256(cdna)
    check(actual == record["local_sha256"] and record["validation_status"].startswith("file_verified_"),
          "Phase 01 cDNA 校验不符")
    checks[cdna.relative_to(ROOT).as_posix()] = actual
    checks[(A / "run_manifest.json").relative_to(ROOT).as_posix()] = sha256(A / "run_manifest.json")
    for path in (B / "benchmark/family_site_observations.tsv", C / "benchmark/independent_positive_panel.tsv",
                 C / "benchmark/hard_negative_panel.tsv", C / "runs/panel_sequences.fasta",
                 C / "benchmark/external_grass_anchors.tsv", C / "run_manifest.json"):
        checks[path.relative_to(ROOT).as_posix()] = sha256(path)
    RUN.mkdir(exist_ok=True)
    (RUN / "input_sha256.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"核对 {len(checks)} 个历史文件或原始输入的 SHA-256", flush=True)
    return checks


def family_models():
    return unique(table(A / "Ta_SDR_model_policy.tsv"), "model")


def model_hits():
    return collect(table(A / "runs/family.tsv"), "protein_id")


def protein_sequences(ids):
    return {head[0]: seq.decode("ascii") for head, seq in fasta_records(input_catalog()["protein"]) if head[0] in ids}


if __name__ == "__main__":
    verify_archive()
