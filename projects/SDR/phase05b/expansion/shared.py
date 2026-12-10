"""Phase 05B-2 的冻结输入、表格与文件指纹。"""

from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys

import yaml

OUT = Path(__file__).parent
ROOT = OUT.parents[3]
PILOT = OUT.parent
SDR = PILOT.parent
B2 = SDR / "phase03b2"
C = SDR / "phase03c"
CACHE = OUT / "cache"
BASE = "1c1ad1eaec78a26c3dfc8d5174250e6997533b53"
SPECIES = ("Ta", "Td", "Tdic", "Tu", "Aet", "Hv", "Sc")
FAMILIES = ("SDR114C", "SDR117E", "SDR119C", "SDR368C")
EXPECTED = ((35,39,15,6),(22,30,6,3),(11,13,5,0),(11,12,5,1),(7,9,4,0),(14,19,5,3),(11,20,5,5))
STRICT = B2 / "datasets/strict_comparison_set.tsv"
ISO = B2 / "integration/Triticeae_SDR_isoform_evidence.tsv"
MAP = B2 / "integration/sequences/sequence_id_mapping.tsv"
PFAM = B2 / "config/pfam_versions.tsv"
BACKGROUND = B2 / "comparison/species_SDR_summary.tsv"
GENOME = ROOT / "database/metadata/genome_manifest.tsv"
ASSEMBLIES = ROOT / "database/metadata/assembly_reports.tsv"
GENOME_STATS = ROOT / "database/metadata/genome_statistics.tsv"
CONFIG = ROOT / "config/species.yaml"
NA = "NA"

# 复用先导经测试的 FASTA/坐标/翻译原语。该目录作为只读输入。
sys.path.insert(0, str(PILOT))
from pilot_inputs import (Feature, fasta_records, main_chromosome, ordered, rebuild_cds, scan_genome,
                          sha_file, sha_text, translate, without_namespace)


def rel(path):
    return Path(path).resolve().relative_to(ROOT).as_posix()


def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write_table(path, data, columns=()):
    data = list(data)
    path = OUT / path
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys([*columns, *(k for row in data for k in row)]))
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", restval=NA)
        writer.writeheader()
        writer.writerows({k: NA if v is None or v == "" else v for k,v in row.items()} for row in data)
    tmp.replace(path)


def dump(path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf8")
    tmp.replace(path)


def unique(data, key):
    result = {}
    for row in data:
        value = key(row)
        if value in result:
            raise ValueError(f"重复主键 {value}")
        result[value] = row
    return result


def freeze():
    frozen = list(rows(STRICT))
    labels = Counter((r["species_id"], r["SDR_family"]) for r in frozen)
    expected = dict(zip(((s,f) for s in SPECIES for f in FAMILIES), (v for row in EXPECTED for v in row), strict=True))
    if len(frozen) != 316 or labels != Counter(expected):
        raise ValueError(f"冻结队列与预期不一致: {labels}")
    unique(frozen, lambda r: r["stable_locus_key"])
    for r in frozen:
        expected_key = "|".join(r[k] for k in ("species_id","assembly_version","gene_id"))
        if r["stable_locus_key"] != expected_key or r["strict_comparison"] != "True":
            raise ValueError(f"冻结主键或纳入字段冲突 {expected_key}")
    return frozen


def archive_receipt():
    signed = {}
    for manifest in (B2 / "run_manifest.json", C / "run_manifest.json"):
        signed.update((name,a["sha256"]) for name,a in json.loads(manifest.read_text(encoding="utf8"))["artifacts"].items())
    dm = json.loads((B2/"datasets/dataset_manifest.json").read_text(encoding="utf8"))
    signed.update((r["path"],r["sha256"]) for r in dm["datasets"].values())
    for r in rows(PILOT/"sha256_manifest.tsv"):
        signed[r["path"]] = r["sha256"]
    for r in rows(ASSEMBLIES):
        signed[r["local_path"]] = r["local_sha256"]
    paths = [STRICT, ISO, MAP, PFAM, BACKGROUND, GENOME, ASSEMBLIES, GENOME_STATS, CONFIG,
             B2/"run_manifest.json", B2/"datasets/dataset_manifest.json", C/"run_manifest.json",
             C/"analyze_trees.py", PILOT/"sha256_manifest.tsv", ROOT/"scripts/validate_genomes.py",
             *[ROOT/r["path"] for r in rows(PILOT/"sha256_manifest.tsv")],
             *[ROOT/f"database/genomes/{s}/metadata/sequence_report.txt" for s in SPECIES],
             *[C/f/"strict"/n for f in FAMILIES for n in
               ("members.tsv","input.fasta","alignment.fasta","ml.treefile","motif_occurrences.tsv","branch_support.tsv")]]
    data = []
    for path in dict.fromkeys(paths):
        digest = sha_file(path)
        expected = signed.get(rel(path), NA)
        if expected not in (NA, digest):
            raise ValueError(f"归档指纹冲突 {rel(path)}")
        data.append(dict(path=rel(path), role="archive", bytes=path.stat().st_size, sha256=digest, expected_sha256=expected,
                         status="verified" if expected != NA else "local_fingerprint"))
    return data


def configurations():
    config = yaml.safe_load(CONFIG.read_text(encoding="utf8"))
    manifest = unique((r for r in rows(GENOME) if r["species_id"] in SPECIES and
                       r["file_type"] in {"genome","gff3","cds","protein"}), lambda r: (r["species_id"],r["file_type"]))
    return {s: (config[s], {k:manifest[s,k] for k in ("genome","gff3","cds","protein")}) for s in SPECIES}


def source_receipt(species, config, sources, frozen):
    records = []
    annotations = {(r["assembly_version"],r["annotation_version"]) for r in frozen}
    if len(annotations) != 1:
        raise ValueError(f"冻结注释版本冲突 {species}")
    assembly, annotation = annotations.pop()
    for kind, r in sources.items():
        path = ROOT / r["local_path"]
        digest = sha_file(path)
        size = path.stat().st_size
        if (digest != r["local_sha256"] or size != int(r["observed_size_bytes"])
            or assembly != config["assembly_accession"] or (assembly, annotation) != (r["assembly_accession"],r["annotation_version"])
            or r["database_release"] != "63" or not r["validation_status"].startswith("file_verified_")):
            raise ValueError(f"官方输入版本、长度或指纹冲突 {rel(path)}")
        records.append(dict(path=rel(path), role=kind, species_id=species, assembly=assembly, annotation=annotation,
                            release=r["database_release"], source=r["download_url"], bytes=size, sha256=digest,
                            expected_sha256=r["local_sha256"], status="verified"))
    return records


def compact(values):
    return ";".join(map(str,values)) or NA
