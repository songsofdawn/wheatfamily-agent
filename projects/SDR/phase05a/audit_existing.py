"""在仓库根目录只读对账。用 -B 执行，并可选重算大型原始输入的 SHA-256。"""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess


SDR = Path("projects/SDR")
B2 = SDR / "phase03b2"
A = SDR / "phase04/04A"
D = SDR / "phase04d/01_methods"
E = SDR / "phase04e"
CORE = {"SDR114C": 111, "SDR117E": 142, "SDR119C": 45, "SDR368C": 18}
PAIR = ("family", "gene_a", "gene_b")
ORTH = "collinear_orthology_candidate"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def indexed(records, columns):
    index = {tuple(row[column] for column in columns): row for row in records}
    if len(index) != len(records):
        raise ValueError(f"键重复 {columns}")
    return index


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def check_hash(path, expected, size=None):
    actual = sha(path)
    if actual != expected or (size is not None and path.stat().st_size != int(size)):
        raise ValueError(f"文件大小或 SHA-256 不匹配 {path}")


def check_catalog():
    manifest = json.loads((B2 / "datasets/dataset_manifest.json").read_text(encoding="utf-8"))
    for entry in (*manifest["datasets"].values(), *manifest["sequence_collections"].values()):
        check_hash(Path(entry["path"]), entry["sha256"])
    catalog_path = B2 / "integration/Triticeae_SDR_gene_catalog.tsv"
    isoform_path = B2 / "integration/Triticeae_SDR_isoform_evidence.tsv"
    run = json.loads((B2 / "run_manifest.json").read_text(encoding="utf-8"))
    for path in (catalog_path, isoform_path, B2 / "config/v03_execution_snapshot.yaml"):
        check_hash(path, run["artifacts"][path.as_posix()]["sha256"])
    catalog = indexed(rows(catalog_path), ("stable_locus_key",))
    strict = indexed(rows(B2 / "datasets/strict_comparison_set.tsv"), ("stable_locus_key",))
    provisional = indexed(rows(B2 / "datasets/provisional_accepted_set.tsv"), ("stable_locus_key",))
    assert len(catalog) == 5291 and len(provisional) == 2547 and len(strict) == 316
    assert strict.keys() <= provisional.keys() <= catalog.keys()
    for cohort, flag in ((strict, "strict_comparison"), (provisional, "provisional_accepted")):
        assert cohort == {key: row for key, row in catalog.items() if row[flag] == "True"}
    isoforms = rows(isoform_path)
    assert {(row["stable_locus_key"],) for row in isoforms} == catalog.keys()
    assert Counter(row["SDR_family"] for row in strict.values()) == CORE
    assert sum(row["SDR_family"] == "SDR460A" for row in provisional.values()) == 122
    scenarios = rows(SDR / "phase03c/scenario_summary.tsv")
    assert len(scenarios) == 16
    assert [(row["family"], row["scenario"], row["loci"]) for row in scenarios
            if row["status"] != "estimated"] == [("SDR460A", "strict", "0")]
    assert {row["family"]: int(row["loci"]) for row in scenarios
            if row["scenario"] == "strict" and row["status"] == "estimated"} == CORE
    print(f"目录 {len(catalog)} 座，暂定 {len(provisional)} 座，严格 {len(strict)} 座，异构体证据 {len(isoforms)} 行")
    print("物种\t候选\t暂定\t严格\tSDR114C\tSDR117E\tSDR119C\tSDR368C")
    for species in sorted({row["species_id"] for row in catalog.values()}):
        totals = [sum(row["species_id"] == species for row in data.values())
                  for data in (catalog, provisional, strict)]
        families = Counter(row["SDR_family"] for row in strict.values() if row["species_id"] == species)
        print(species, *totals, *(families[family] for family in CORE), sep="\t")


def check_replay():
    saturated = indexed(rows(D / "diamond_saturated_queries.tsv"), ("database", "query"))
    caps = rows(D / "diamond_cap_by_database.tsv")
    assert len(saturated) == sum(int(row["saturated"]) for row in caps) == 19847
    for cap in caps:
        subset = [row for (db, _), row in saturated.items() if db == cap["database"]]
        assert len(subset) == int(cap["saturated"])
        assert all(row["original_hits"] == cap["cap"] for row in subset)
        assert sum(int(row["added"]) > 0 for row in subset) == int(cap["saturated_with_added"])
        for field, total in (("added", "supplemental_hits"), ("not_recovered", "absent_after"),
                             ("shared_HSP_changed", "changed_hsps")):
            assert sum(int(row[field]) for row in subset) == int(cap[total])
        db = cap["database"]
        check_hash(SDR / f"phase04/runs/{db}.hits.tsv", cap["archived_sha256"])
        check_hash(SDR / f"phase04d/runs/diamond/{db}.hits.tsv", cap["expanded_sha256"])
    print("查询×库、补出命中查询、新命中、未复现、共有 HSP 更新",
          len(saturated), *(sum(int(row[field]) for row in caps) for field in
                            ("saturated_with_added", "supplemental_hits", "absent_after", "changed_hsps")))

    tables = ("seven_species_collinearity", "pairwise_evolutionary_evidence", "duplication_candidates")
    change_log = rows(D / "changed_records.tsv")
    for table in tables:
        column_key = PAIR if table == tables[0] else ("family", "cohort", "gene_a", "gene_b")
        old, new = [indexed(rows(folder / f"{table}.tsv"), column_key) for folder in (A, D / "replayed")]
        changes = {}
        for key in old.keys() | new.keys():
            first, second = old.get(key), new.get(key)
            if first != second:
                outcome = "added" if first is None else "removed" if second is None else "updated"
                changes[";".join(key)] = (outcome, (first or {}).get("relationship", "NA"),
                                            (second or {}).get("relationship", "NA"))
        assert changes == {row["record"]: (row["outcome"], row["before_relationship"], row["after_relationship"])
                           for row in change_log if row["table"] == table}
        print(table, len(old), len(new), dict(sorted(Counter(v[0] for v in changes.values()).items())))
        if table == tables[0]:
            assert all(row["bilateral_support"] == "True" for row in (*old.values(), *new.values()))
            assert [sum(key[0] in CORE for key in data) for data in (old, new)] == [2459, 2487]
        if table == tables[1]:
            for cohort, before, after in (("strict", 353, 350), ("provisional", 537, 533)):
                old_orth, new_orth = [{key for key, row in dataset.items() if key[0] in CORE
                                      and key[1] == cohort and row["relationship"] == ORTH}
                                     for dataset in (old, new)]
                assert [len(old_orth), len(new_orth)] == [before, after] and new_orth <= old_orth
                for key in sorted(old_orth - new_orth):
                    assert key[0] == "SDR117E" and new[key]["relationship"] == "collinear_multicopy_review"
                    print("正交候选转多拷贝复核", *key, sep="\t")
    for table in ("ABD_homeolog_groups", "orthology_group_members"):
        assert rows(A / f"{table}.tsv") == rows(D / f"replayed/{table}.tsv")
    old, new = [indexed(rows(folder / "ABD_homeolog_pairs.tsv"), ("family", "cohort", "gene_a", "gene_b"))
                for folder in (A, D / "replayed")]
    assert old.keys() <= new.keys()
    print("A/B/D 配对行", len(old), len(new), dict(Counter(key[:2] for key in sorted(new.keys() - old.keys()))))
    old, new = [indexed(rows(folder / "orthology_groups.tsv"), ("family", "cohort", "group_id"))
                for folder in (A, D / "replayed")]
    assert old.keys() == new.keys()
    changed_groups = [key for key in sorted(old) if old[key] != new[key]]
    assert len(changed_groups) == 2 and all(key[0] == "SDR117E" for key in changed_groups)
    print("正交组证据字段更新", changed_groups)


def check_local(raw_sha):
    official = rows(Path("database/metadata/genome_manifest.tsv"))
    core_types = {"genome", "cds", "cdna", "gff3", "protein"}
    raw = [row for row in official if row["download_status"] == "downloaded"
           and row["file_type"] in core_types | {"ncrna"}]
    core = [row for row in raw if row["file_type"] in core_types]
    assert len(indexed(core, ("species_id", "file_type"))) == 45
    qc = rows(Path("database/metadata/cross_file_consistency.tsv"))
    species = {row["species_id"] for row in core}
    assert {row["species_id"] for row in qc if row["status"] == "passed"} == species
    for name in species:
        assert {row["file_type"] for row in core if row["species_id"] == name} == core_types
    for row in raw:
        path = Path(row["local_path"])
        assert path.stat().st_size == int(row["observed_size_bytes"])
        if raw_sha:
            check_hash(path, row["local_sha256"])
    print("Phase 01 本地核心文件、核心字节、补充 ncRNA", len(core),
          sum(int(row["observed_size_bytes"]) for row in core), len(raw) - len(core),
          "已重算 SHA-256" if raw_sha else "已核对大小")
    mappings = [row for row in rows(B2 / "input_manifest.tsv") if row["role"] == "phase01_mapping"]
    assert len(mappings) == 7
    for row in mappings:
        check_hash(Path(row["path"]), row["sha256"], row["bytes"])
    print(f"七个麦族材料的本地 Phase 01 ID 映射文件 SHA-256 通过，共 {len(mappings)} 项。")
    for row in rows(E / "full_rna_alignment_receipts.tsv"):
        assert Path(row["genome_index"]).stat().st_size == int(row["index_bytes"])
    for row in rows(E / "sra_fastq_conversion.tsv"):
        archive = E / f"runs/sra/{row['run']}/{row['run']}.sra"
        assert archive.stat().st_size == int(row["sra_bytes"])
        if raw_sha:
            check_hash(archive, row["sra_sha256"])
        for mate in (1, 2):
            path = Path(row[f"mate{mate}"])
            assert path.stat().st_size > 0
            if raw_sha:
                check_hash(path, row[f"sha256_{mate}"])
    artifacts = rows(E / "sha256_manifest.tsv")
    for row in artifacts:
        check_hash(Path(row["path"]), row["sha256"], row["bytes"])
    print(f"Phase 04E 清单 {len(artifacts)} 项通过。3 个 SRA、6 个 FASTQ、2 个基因组索引在本地。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-sha", action="store_true", help="重算 Phase 01 压缩源及 Phase 04E RNA 源的 SHA-256")
    args = parser.parse_args()
    if not __debug__:
        parser.error("请启用 Python 断言执行对账")
    print("HEAD", subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip())
    check_catalog()
    check_replay()
    check_local(args.raw_sha)
