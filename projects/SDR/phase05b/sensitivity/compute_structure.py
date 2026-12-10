"""核对冻结队列，仅提取并重建 05B-2 未覆盖的官方目标区间。"""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

OUT = Path(__file__).resolve().parent
EXPANSION = OUT.parent / "expansion"
sys.path.insert(0, str(EXPANSION))
import prepare_inputs
from historical import load_history
from run_expansion import calculate_locus
from shared import (B2, FAMILIES, ISO, NA, ROOT, SPECIES, archive_receipt, configurations,
                    dump, freeze, rel, rows, sha_file, source_receipt, unique, write_table)
from structure import base_row, structure_locus

BASELINE = "d71602ded4032b9f49efef71d8a3db7117632a8d"
CACHE = OUT / "cache"
PROVISIONAL = B2 / "datasets/provisional_accepted_set.tsv"
MEMBERSHIP = B2 / "datasets/dataset_membership_audit.tsv"
KEY = "stable_locus_key"
VERSIONED = ("species_id", "gene_id", "assembly_version", "annotation_version", "SDR_family", "chromosome", "start",
             "end", "strand", "evidence_transcript_id", "evidence_protein_id", "evidence_cds_id",
             "representative_transcript_id", "representative_protein_id", "evidence_selection_rule")
EXPECTED_P = ((41,41,15,6), (26,33,8,4), (26,26,9,4), (14,19,5,2), (12,11,4,2), (15,21,5,3), (11,20,5,5))
MODEL_TABLES = ("locus_features", "isoform_features", "analysis_eligibility", "exceptions", "motif_domain_evidence",
                "domain_hits", "motif_occurrences", "cds_reconstruction_audit", "protein_translation_audit", "id_mapping_audit")


def table(name, data):
    write_table(OUT / (name + ".tsv"), data)


def input_receipts():
    result = {r["path"]: r for r in archive_receipt()}
    for manifest in (EXPANSION / "sha256_manifest.tsv", ROOT / "projects/SDR/phase04d/sha256_manifest.tsv",
                     ROOT / "projects/SDR/phase04e/sha256_manifest.tsv"):
        result[rel(manifest)] = dict(path=rel(manifest), role="archive_manifest", bytes=manifest.stat().st_size, sha256=sha_file(manifest))
        for r in rows(manifest):
            path = ROOT / r["path"]
            actual = sha_file(path)
            if actual != r["sha256"]:
                raise ValueError(f"历史文件 SHA-256 冲突 {r['path']}")
            result[r["path"]] = dict(path=r["path"], role="signed_archive", bytes=path.stat().st_size, sha256=actual,
                                     expected_sha256=r["sha256"], status="verified")
    datasets = json.loads((B2 / "datasets/dataset_manifest.json").read_text(encoding="utf8"))
    freeze_run = json.loads((B2 / "run_manifest.json").read_text(encoding="utf8"))
    signed = {r["path"]: r["sha256"] for r in datasets["datasets"].values()}
    signed.update({k: r["sha256"] for k, r in freeze_run["artifacts"].items()})
    for path in (PROVISIONAL, MEMBERSHIP, B2 / "integrate.py", B2 / "config/v03_execution_snapshot.yaml",
                 EXPANSION / "input_manifest.tsv", *sorted(EXPANSION.glob("*.py"))):
        digest = sha_file(path)
        expected = signed.get(rel(path), digest)
        if digest != expected:
            raise ValueError(f"冻结输入 SHA-256 冲突 {rel(path)}")
        result.setdefault(rel(path), dict(path=rel(path), role="archive", bytes=path.stat().st_size,
                                         sha256=digest, expected_sha256=signed.get(rel(path), NA)))
    return result


def cohorts():
    strict = unique(freeze(), lambda r: r[KEY])
    provisional = unique((r for r in rows(PROVISIONAL) if r["SDR_family"] in FAMILIES), lambda r: r[KEY])
    assert set(strict) <= set(provisional)
    counts = Counter((r["species_id"], r["SDR_family"]) for r in provisional.values())
    assert len(provisional) == 393 and all(counts[s, f] == n for s, expected in zip(SPECIES, EXPECTED_P)
                                           for f, n in zip(FAMILIES, expected))
    for key, r in provisional.items():
        assert r["provisional_accepted"] == "True" and (r["strict_comparison"] == "True") == (key in strict)
        assert key == "|".join(r[k] for k in ("species_id", "assembly_version", "gene_id"))
    different = {key: [f for f in VERSIONED if r[f] != provisional[key][f]] for key, r in strict.items()}
    new = [r for key, r in provisional.items() if key not in strict]
    table("cohort_membership", [r | dict(in_S=key in strict, in_P=True, in_P_only=key not in strict,
                                        common_model_differences=";".join(different.get(key, [])) or NA,
                                        structure_source="05B-2" if key in strict and not different[key] else "05B-3")
                                for key, r in provisional.items()])
    table("provisional_only_loci", new)
    return strict, provisional, new, different


def extract(species, config, sources, targets, history, receipt):
    # 冻结提取函数只在当前子进程绑定新缓存路径，旧模块文件与旧缓存不变。
    prepare_inputs.CACHE = CACHE
    return prepare_inputs.extract(species, config, sources, targets, history, receipt)


def check_target_coverage(asset, targets):
    assert set(asset["loci"]) <= {r[KEY] for r in targets}
    for key, genes in asset["loci"].items():
        if len(genes) == 1:
            gene, = genes
            assert len(asset["windows"][key]) == gene["end"] - gene["start"] + 1


def main():
    CACHE.mkdir(exist_ok=True)
    strict, provisional, new, different = cohorts()
    archive = input_receipts()
    config = configurations()
    old_bounds = {(r["species_id"], r["group_type"], r["group_id"]): r
                  for r in rows(EXPANSION / "chromosome_denominators.tsv")}
    history, mapping, _, _, pfam = load_history(provisional.values())
    targets = new + [provisional[k] for k, diff in different.items() if diff]
    receipts = []
    tables = defaultdict(list)
    diagnostics = []
    old_paths = {r["path"]: r for r in rows(EXPANSION / "input_manifest.tsv")}
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs = {}
        for species in SPECIES:
            subset = [r for r in targets if r["species_id"] == species]
            species_history = [r for r in history.values() if r[KEY] in {x[KEY] for x in subset}]
            cfg, sources = config[species]
            # 旧输出只在同版官方四项输入逐件一致时复用。
            official = source_receipt(species, cfg, sources, [r for r in provisional.values() if r["species_id"] == species])
            assert all(r["sha256"] == old_paths[r["path"]]["sha256"] for r in official)
            receipts.extend(official)
            if subset:
                cache_key = [archive[rel(p)] for p in (PROVISIONAL, MEMBERSHIP, ISO)]
                cache_key.append(dict(path=rel(OUT / "compute_structure.py"), sha256=sha_file(OUT / "compute_structure.py")))
                job = pool.submit(extract, species, cfg, sources, subset, species_history, cache_key)
                jobs[job] = (species, subset, sources)
        table("input_manifest", [*archive.values(), *receipts])
        for job in as_completed(jobs):
            species, subset, sources = jobs[job]
            try:
                _, diagnostic = job.result()
                asset = json.loads((CACHE / f"{species}.json").read_text(encoding="utf8"))
                check_target_coverage(asset, subset)
                for d in asset["denominators"]:
                    old = old_bounds[d["species_id"], d["group_type"], d["group_id"]]
                    assert all(str(d[k]) == old[k] for k in ("coding_loci", "span_bp", "sequence_count"))
                for r in subset:
                    locus, models, issues = structure_locus(r, asset, history)
                    calculate_locus(r, asset, locus, models, issues, history, mapping, {}, pfam, tables)
                diagnostics.append(diagnostic | dict(target_loci=len(subset)))
                print(species, "官方增量提取通过", len(subset), diagnostic["current_seconds"], flush=True)
            except (OSError, ValueError, KeyError, AssertionError) as exc:
                diagnostics.append(dict(species_id=species, input_status="BLOCKED", detail=str(exc), target_loci=len(subset)))
                done = {r[KEY] for r in tables["locus_features"]}
                for r in subset:
                    if r[KEY] not in done:
                        locus = base_row(r, {"sources": sources}) | dict(locus_mapping_status="species_branch_blocked",
                                                                         chromosome=r["chromosome"])
                        calculate_locus(r, {}, locus, [], [(NA, "species_branch_blocked", str(exc))],
                                        history, mapping, {}, pfam, tables)
                print(species, "分支受阻", repr(exc), flush=True)
    table("species_input_run", sorted(diagnostics, key=lambda r: SPECIES.index(r["species_id"])))
    # P-only 未参与归档严格树，角色缺位是实验范围，不计为异常。
    tables["exceptions"] = [r for r in tables["exceptions"] if r["code"] != "tree_member_missing"]
    added = {r[KEY] for r in targets}
    for name in MODEL_TABLES:
        historic = [r | dict(record_origin="05B-2", origin_path=rel(EXPANSION / (name + ".tsv")))
                    for r in rows(EXPANSION / (name + ".tsv")) if r[KEY] not in added]
        expanded = [r | dict(record_origin="05B-3_incremental", origin_path=r.get("source_gff3", r.get("source", NA)))
                    for r in sorted(tables[name], key=lambda r: r[KEY])]
        table(name, historic + expanded)
    print(f"严格 {len(strict)}，核心暂定 {len(provisional)}，独有 {len(new)}，共有模型差异 {sum(map(bool, different.values()))}", flush=True)


if __name__ == "__main__":
    main()
