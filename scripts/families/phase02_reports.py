"""从可追溯运行结果生成 Phase 02 汇总。"""

from collections import Counter
import json

from common import atomic_bytes, read_tsv


def counts(counter):
    return "，".join(f"{key} {value}" for key, value in sorted(counter.items())) or "NA"


def report(project, runs, compare, delta):
    metadata = project / "reference/metadata"
    registry = read_tsv(metadata / "sdr_model_registry.tsv")
    controls = read_tsv(metadata / "sdr_reference_metadata.tsv")
    maps = read_tsv(metadata / "sdr_reference_gene_mapping.tsv")
    history = read_tsv(metadata / "sdr_historical_reference.tsv")
    ambiguous = read_tsv(metadata / "sdr_ambiguous_reference.tsv")
    families = read_tsv(metadata / "sdr_family_classification.tsv")
    environment_file = project / "results/environment.json"
    environment = json.loads(environment_file.read_bytes()) if environment_file.is_file() else {}
    env = ", ".join(f"{name} {environment[name]}" for name in ("platform", "python", "blastp", "mafft")
                    if name in environment)
    lines = [
        "# Phase 02 SDR 参考数据库与方法基准", "",
        "阶段状态 **PARTIAL**。原始历史家族及类型 HMM 未取得，独立验证范围和家族覆盖度不足，规则保持试验状态。", "",
        "## 输入与运行环境", "",
        "Phase 01 验收目录记录九个物种为 READY。输入核对表记录核心文件大小、蛋白组/CDS/GFF3 的 SHA-256，以及蛋白 FASTA 和 ID 映射的逐物种一致性。基准仅使用 Release 63 的拟南芥和日本晴水稻全蛋白组。", "",
        f"运行环境 {env or 'NA'}。软件、输入及输出哈希见各物种运行记录。时间单位为秒。峰值内存是每 100 毫秒采样的 Python 及子进程 RSS 和，含加载的蛋白组。", "",
        "## 参考数据与模型", "",
        f"历史主表共 {len(history)} 条记录，不确定表共 {len(ambiguous)} 条。对照序列分类为 {counts(Counter(r['role'] for r in controls))}。按附件原始家族标识归并后，观察到 {sum(r['angiosperm_observed'] == 'True' for r in families)} 个被子植物家族或代表座簇。 [Moummou 等 2012](https://doi.org/10.1186/1471-2229-12-219)", "",
        "正式搜索包含 Pfam 39.0 的以下 SDR 候选模型。控制用模型和排除范围见完整注册表。", "",
    ]
    lines.append("、".join(f"{r['accession']}.{r['model_version']}" for r in registry
                         if r["role"] in {"core", "broad"}) or "NA")
    lines.extend(["", "## 全蛋白组基准", "",
        "联合列统计高置信与可能成员。历史召回以单一映射的旧记录为分母。阳性和阴性指标按整条序列得到唯一基因座映射的独立对照计算。家族一致率以已给出单一归类的历史记录为分母，同时提供全部可比记录数。", "",
        "| 物种 | 方案 | 蛋白 | 转录本 | 基因 | 历史召回 | 实验阳性 | 阴性纳入 | 家族一致 / 给出归类 / 可比 | 秒 | RSS MiB |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"])
    for row in compare:
        lines.append("| {species} | {method} | {proteins} | {transcripts} | {genes} | {historical_hits}/{historical_mapped} | "
                     "{positive_hits}/{positive_total} | {negative_hits}/{negative_total} | "
                     "{family_correct}/{family_assigned}/{family_eligible} | {elapsed_seconds} | {peak_rss_mib} |".format(**row))
    lines.extend(["", "单模型和多 Pfam 分别执行。多 Pfam 的耗时包括对照域搜索。联合耗时仅计证据汇总和代表选择。重建、对齐和训练耗时另列于运行记录。", ""])
    for species, (_, run) in runs.items():
        call = next(r for r in compare if r["species"] == species and r["method"] == "combined")
        lines.append(f"- {species} 搜索了 {run['target_proteins']} 条官方蛋白。可用于判定的重建 HMM 有 "
                     f"{run['active_family_hmms']} 个，训练来自 {run['training_species']}。结果含高置信 "
                     f"{call['high_confidence_genes']}、可能 {call['probable_genes']}、不确定 "
                     f"{call['ambiguous_genes']}、排除 {call['rejected_genes']} 个基因座。")
    lines.extend(["", "## 历史清单差异", "",
                  "2012 年的拟南芥使用 TAIR9，水稻使用 MSU 6.1。当前目录使用 Ensembl Plants 63 及其基因模型，所有蛋白异构体先搜索再归并。RAP-DB 转换和历史水稻蛋白整条序列核对分别记录。找不到唯一映射的记录保留在差异表。 [2012 年论文](https://doi.org/10.1186/1471-2229-12-219) · [RAP-DB](https://rapdb.dna.naro.go.jp/download/irgsp1.html)", ""])
    for species in ("At", "Os"):
        states = Counter(r["mapping_status"] for r in maps if r["species"] == species and r["cohort"] == "historical")
        changes = Counter(r["difference"] for r in delta if r["species"] == species)
        lines.append(f"- {species} 历史 ID 映射为 {counts(states)}。逐条结果为 {counts(changes)}。")
    lines.extend(["", "差异表保留旧蛋白、当前蛋白、映射证据、注释异构体数、各路线及联合状态。"
                  "无法确认旧模型或属于新模型的记录暂列为待核对。恢复差异还涉及历史家族与类型模型、GA 版本、截短成员的同源补筛和历史不确定项的归类。", "",
                  "## 规则冻结前仍需解决", "",
                  "- 获取历史类型及家族模型，或按家族补齐多物种独立训练与验证，重点覆盖稀有、非典型和无正式编号的家族。",
                  "- 增加经过原始实验文献核查的独立对照和容易混淆的 Rossmann 折叠蛋白，核对跨物种高同源及已发布 Pfam 种子的重合。",
                  "- 补齐 TAIR9 历史序列和水稻未决映射的版本证据，对候选新增或删除基因模型逐项作注释或坐标核对。",
                  "- 保留官方 GA 作为优先候选证据，保留宽域、重建模型、BLASTP、位点与完整性的单独记录。正式成员规则和模型阈值继续保持试验状态。", ""])
    atomic_bytes(project / "reports/Phase02_SDR_Reference_Report.md", ("\n".join(lines) + "\n").encode())
    handoff = """# Phase 02 交接

状态 **PARTIAL**。范围为植物 SDR 参考资料和拟南芥、水稻方法基准。阶段结果见 [Phase02_SDR_Reference_Report.md](Phase02_SDR_Reference_Report.md)，规则见 [SDR_Identification_Protocol.md](SDR_Identification_Protocol.md)。

- 基因组与 ID 映射入口为项目根目录的 `database/metadata/genome_catalog.json` 和物种的 `processed/gene_transcript_protein.tsv`。
- 模型和证据位于 `projects/SDR/reference`。基准快照、输入校验、逐域及逐 HSP 记录由 `benchmark/At/latest.json` 和 `benchmark/Os/latest.json` 指向。
- 当前运行仅用于方法复核。正式鉴定前补原始类型模型或独立验证替代模型，扩充阳性和阴性，检查未归类家族及历史基因模型，并重新执行双物种基准。

```powershell
python scripts/phase02.py check --network
python scripts/phase02.py literature
python scripts/phase02.py reference
python scripts/phase02.py benchmark --species At
python scripts/phase02.py benchmark --species Os
python scripts/phase02.py validate
python scripts/phase02.py report
```
"""
    atomic_bytes(project / "reports/Phase02_Handoff.md", handoff.encode())
