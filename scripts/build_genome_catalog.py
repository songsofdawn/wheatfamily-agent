from datetime import datetime
import json

from common import CORE, MANIFEST, all_species, atomic_bytes, configure, json_bytes, parser, read_tsv, write_tsv
from download_genomes import VALIDATED, partial_path


STATUS_FIELDS = "species_id file_type download_status validation_status expected_size_bytes observed_size_bytes partial_bytes download_date local_path notes".split()
ARCHIVE = "https://jun2026-plants.ensembl.org/info/data/ftp/index.html"
NAMES = dict(genome="基因组", protein="蛋白组", cds="CDS", cdna="cDNA", gff3="GFF3")


def render(root, species):
    metadata = root / "database/metadata"
    manifest = read_tsv(root / MANIFEST)
    genome_stats = {row["species_id"]: row for row in read_tsv(metadata / "genome_statistics.tsv")}
    annotation_stats = read_tsv(metadata / "annotation_statistics.tsv")
    cross = {row["species_id"]: row for row in read_tsv(metadata / "cross_file_consistency.tsv")}
    reports = read_tsv(metadata / "assembly_reports.tsv")
    catalog = {"phase": "01", "status": "PARTIAL", "species": {}}
    status_rows = []
    verified_count = 0
    verified_bytes = 0
    species_rows = []
    for sid, config in species.items():
        entries = {row["file_type"]: row for row in manifest if row["species_id"] == sid}
        example = next(iter(entries.values()), {})
        downloaded = {}
        missing = []
        for kind in CORE:
            row = entries.get(kind, {"species_id": sid, "file_type": kind, "download_status": "not_discovered",
                                      "validation_status": "pending", "notes": "等待从官方目录确认"}).copy()
            path = row.get("local_path", "NA")
            if path != "NA":
                part = partial_path(root / path)
                row["partial_bytes"] = part.stat().st_size if part.is_file() else 0
            status_rows.append(row)
            if path != "NA" and row["validation_status"] in VALIDATED and (root / path).is_file():
                downloaded[kind] = path
                verified_count += 1
                verified_bytes += (root / path).stat().st_size
            else:
                missing.append(NAMES[kind])
        quality = cross.get(sid, {"status": "pending", "notes": "等待跨文件验证"})
        ncrna = entries.get("ncrna", {})
        supplemental = ncrna.get("local_path") if ncrna.get("validation_status") in VALIDATED else None
        ready = not missing and quality["status"] == "passed"
        catalog["species"][sid] = {
            "scientific_name": config["scientific_name"], "common_name": config["common_name"],
            "taxon_id": example.get("taxonomy_id", "NA"), "cultivar": config["cultivar"],
            "assembly_accession": config["assembly_accession"], "assembly_name": example.get("assembly_name", "NA"),
            "annotation_version": example.get("annotation_version", "NA"), "database": example.get("database", "NA"),
            "database_release": example.get("database_release", "NA"), "files": downloaded,
            "ncrna_fasta": supplemental,
            "assembly_metadata": [row for row in reports if row["species_id"] == sid],
            "status": "READY" if ready else "PARTIAL", "qc": quality,
            "genome_statistics": genome_stats.get(sid, {}),
            "annotation_statistics": [row for row in annotation_stats if row["species_id"] == sid],
        }
        species_rows.append(f"| {sid} | {config['common_name']} · {config['cultivar']} | "
                            f"{catalog['species'][sid]['assembly_name']} · {config['assembly_accession']} | "
                            f"{len(downloaded)}/5 | {quality['status']} | {'、'.join(missing) or '齐全'} |")
    if all(record["status"] == "READY" for record in catalog["species"].values()):
        catalog["status"] = "COMPLETE"
    write_tsv(metadata / "download_status.tsv", STATUS_FIELDS, status_rows)
    atomic_bytes(metadata / "genome_catalog.json", json_bytes(catalog))
    environment_path = metadata / "environment.json"
    environment = json.loads(environment_path.read_text(encoding="utf-8")) if environment_path.is_file() else {}
    environment_lines = [f"- {key}：{value}" for key, value in environment.items() if key != "目录现有条目"]
    files = [f"- {row['species_id']} {NAMES[row['file_type']]}，{row['observed_size_bytes']} 字节，"
             f"{'官方 BSD 校验通过' if row['validation_status'] == 'file_verified_official' else '本地完整性校验通过'}。"
             f"[{row['original_filename']}]({row['download_url']})"
             for row in manifest if row["file_type"] in CORE and row["validation_status"] in VALIDATED
             and (root / row["local_path"]).is_file()]
    stats = []
    for sid, row in genome_stats.items():
        protein = next((entry for entry in annotation_stats if entry["species_id"] == sid and entry["file_type"] == "protein"), {})
        stats.append(f"- {sid} 实测 {row['sequence_count']} 条基因组序列、{row['total_bases']} bp、"
                     f"{row['main_chromosomes']} 条匹配的主要染色体，蛋白序列 {protein.get('sequence_count', 'NA')} 条。")
    pending = [f"- {sid} {row['qc']['notes']}。" for sid, row in catalog["species"].items() if row["status"] != "READY"]
    lines = ["# Phase 01 基因组数据报告", "", f"状态 **{catalog['status']}**，生成于 {datetime.now().astimezone():%Y-%m-%d %H:%M %Z}。",
             f"已校验核心文件 {verified_count}/{5 * len(species)} 个，共 {verified_bytes:,} 字节。", "", "## 数据范围", "",
             "七种麦族植物用于跨物种比较，水稻和拟南芥作为参考。核心文件来自锁定的 Ensembl Plants 归档。"
             f" [Release 63 下载入口]({ARCHIVE})", "", "## 运行环境", "", *environment_lines, "",
             "## 组装和数据状态", "", "| 缩写 | 物种和材料 | 官方组装 | 核心文件 | 跨文件状态 | 缺少文件 |",
             "|---|---|---|---:|---|---|", *species_rows, "", "## 已下载核心文件", "", *(files or ["暂无完成校验的核心文件。"]),
             "", "## 实际统计", "", *(stats or ["等待完整的基因组与注释集。"]), "",
             "详细统计及跨文件差异见 `database/metadata/` 下对应 TSV。缺少官方校验表的文件只报告本地验证。",
             "组装报告、序列报告及获取状态见 `database/metadata/assembly_reports.tsv`。",
             "", "## 待核对", "", *(pending or ["全部物种达到数据准备验收标准。"]), "",
             "Ensembl 的 cDNA 文件与非编码 RNA FASTA 分开发布。已获取的 ncRNA 文件在目录中以 `ncrna_fasta` 记录。",
             "公开表达量数据与当前基因 ID 的兼容性需按表达数据集逐一确认。", "", "## 继续执行", "",
             "在项目目录运行 `python scripts/phase01.py resume`。更新报告使用 `python scripts/phase01.py report`。", ""]
    atomic_bytes(root / "reports/Phase01_Genome_Data_Report.md", "\n".join(lines).encode())
    handoff = ["# Phase 01 交接", "", f"当前状态 **{catalog['status']}**，已校验 {verified_count} 个核心文件。", "",
               "项目根目录下的 `database/metadata/genome_catalog.json` 记录相对路径、版本和 QC 状态。",
               "下阶段应仅将目录中处于 `READY` 状态的物种作为已通过本阶段验收的输入。", "",
               "可用物种和具体路径见目录文件。缺少文件、失败原因与待核对差异分别见下载状态和跨文件一致性表。", "", *pending,
               "", "恢复命令 `python scripts/phase01.py resume`。", ""]
    atomic_bytes(root / "reports/Phase01_Handoff.md", "\n".join(handoff).encode())
    return catalog


def main():
    args = parser("构建基因组目录和阶段报告").parse_args()
    root, _, _ = configure(args)
    render(root, all_species(root))


if __name__ == "__main__":
    main()
