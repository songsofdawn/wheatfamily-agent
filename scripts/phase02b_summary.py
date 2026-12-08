"""生成阶段报告及基准快照来源清单。"""
from collections import Counter
import importlib.metadata
import json
import platform

from common import atomic_bytes, json_bytes, read_tsv
from families.benchmark_identification import version
from families.fetch_references import timestamp
from families.inputs import fasta, phase01_inputs, sha256
from phase02b_reference import PREVIOUS


def summarize(root, project):
    b = project / "benchmark"
    ref = project / "reference"
    coverage = read_tsv(ref / "hmm_family_coverage.tsv")
    metadata = read_tsv(ref / "sdr_reference_metadata.tsv")
    compare = read_tsv(b / "phase02b_method_comparison.tsv")
    audit = read_tsv(b / "Phase02B_Missed_Member_Audit.tsv")
    assessed = read_tsv(b / "independent_validation.tsv")
    structure = read_tsv(b / "structure_comparison.tsv")
    phylogeny = [row for scope in ("At", "Os", "external_curated") for row in
                 read_tsv(project / "runs" / scope / "local_trees/tree_assessments.tsv")]
    focal_model = {r["family"]: r for r in coverage}
    hist = [r for r in metadata if r["label"] == "historical_prediction"]
    recovered = Counter(r["species"] for r in hist if r["partition"] != "unresolved")
    statuses = Counter(r["status"] for r in coverage)
    sensitivity = {s: len(read_tsv(project / "runs" / s / "pfam_sensitivity_delta.tsv")) for s in ("At", "Os")}
    negative_queries = {}
    for scope in ("At", "Os", "external_curated"):
        query_file = project / "runs" / scope / "negative_blast/blast_queries.fasta"
        negative_queries[scope] = sum(1 for _ in fasta(query_file)) if query_file.is_file() else 0
    known = [r for r in audit if r["issue"] != "unresolved_mapping"]
    expected = Counter(r["expected_label"] for r in assessed)
    stricter = [r for r in assessed if r.get("near_prior_control") == "False"]
    strict_counts = {label: [r for r in stricter if r["expected_label"] == label] for label in ("positive", "negative")}
    proposed = [r for r in audit if r.get("tblastn_overlapping_genes") == "NA"
                and r["issue"] == "unresolved_mapping" and r["tblastn_query_coverage"] != "NA"]
    shortlist = read_tsv(b / "structure_prediction_candidates.tsv")
    predictions = [r for r in shortlist if r["prediction_need"] == "optional_if_structure_can_discriminate"]
    counts = "、".join(f"{s} {recovered[s]}" for s in ("Arabidopsis", "Oryza", "Zea", "Sorghum", "Glycine", "Populus", "Vitis"))
    lines = [
        "# Phase 02B SDR 参考扩充与方法验证", "",
        "**PARTIAL**。完成双物种 CPU 基准、同源隔离的实验面板和历史争议审计。历史原始类型及家族模型仍待取得，树与结构结果按辅助证据使用，规则继续处于试用状态。", "",
        "## 参考恢复与覆盖", "",
        f"历史蛋白恢复 {sum(recovered.values())}/{len(hist)} 条。优先物种的恢复数为 {counts}。"
        "拟南芥为现行 Release 63 中保持的蛋白 ID，水稻使用 MSU 6.1 旧蛋白原始 ID，玉米使用 MaizeGDB 的 B73 4a.53 WGS。"
        "高粱以 Sorbi1 同基因归档首个转录本恢复。其他序列的旧版、当前版及来源可在逐条参考清单区分。"
        "葡萄的历史 GSVIVT010 编号与当前检查的归档 ID 未建立可复核交叉映射，已另收录葡萄 DFR 的实验结构链。"
        "历史鉴定标签保留为预测证据。 [原始研究](https://doi.org/10.1186/1471-2229-12-219) · [MaizeGDB 4a.53](https://download.maizegdb.org/B73_RefGen_v1/)", "",
        f"49 个家族或代表座簇逐一过账。实际建模 {sum(v for k,v in statuses.items() if k != 'insufficient_multispecies_seeds')} 个，"
        f"按留出序列位分分离可启用 {statuses['calibrated']} 个。未启用原因见覆盖表。"
        f"SDR31E 为 {focal_model['SDR31E']['status']}，SDR93E 为 {focal_model['SDR93E']['status']}。"
        "同源组按序列同一性和双向覆盖建立，同组整组分配。实验面板所在组从训练、校准及 BLAST 查询中移除。"
        "独立面板仍可能与公开 Pfam 模型的原始种子有重合，且多数家族缺独立实验验证。", "",
        "## 原基准的 28 项争议审计", "",
        f"包括 6 个多 Pfam 漏检、3 个实验回归案例和水稻 19 个未决历史映射。"
        f"水稻未决条目中 {len(proposed)} 条在窗口内有局部蛋白同源而最佳中心附近 HSP 无同链注释基因。"
        "全部原始坐标、转录本、HMM 得分、BLASTP 与局部 TBLASTN 可按旧 ID 追溯。"
        "所有历史记录还附六条路线纳入结果及未纳入的原因字段。 [全历史逐条结果](../benchmark/phase02b_history_outcomes.tsv)"
        "历史投影窗口以相邻一对一 RAP/MSU 位点作为坐标锚，表中区分本地同源、旁系冲突和可能的注释缺口。 [逐成员审计](../benchmark/Phase02B_Missed_Member_Audit.tsv)", "",
        "| 已知位点 | 旧原因 | Phase 02B 观察状态 |",
        "|---|---|---|",
    ]
    for row in known:
        lines.append(f"| {row['historical_gene']} ({row['family']}) | {row['explanation']} | {row.get('phase02b_states','NA')} |")
    lines.extend(["", "## 六种方法和成本", "",
                  f"联合两路线都搜索整套 At/Os 蛋白组，最终才按基因座去重。"
                  f"宽松滤波只在 5 个核心/宽域 Pfam 模型上评估，GA 与普通搜索相同。"
                  f"新增 GA 域坐标记录为 At {sensitivity['At']}，Os {sensitivity['Os']}。"
                  f"同源隔离实验面板有阳性 {expected['positive']}、阴性 {expected['negative']} 条。"
                  f"与此前开发对照也不同组的严格子集为阳性 {len(strict_counts['positive'])}、阴性 {len(strict_counts['negative'])} 条，"
                  f"联合方法分别纳入 {sum(r['improved_combined']=='True' for r in strict_counts['positive'])} 和 "
                  f"{sum(r['improved_combined']=='True' for r in strict_counts['negative'])} 条。"
                  "At/Os 旧对照只作开发回放。家族覆盖率以给出一项可比较预测为分子，家族一致率以已给出预测为分母。"
                  "表内时间为各推理步骤耗时之和，峰值 RSS 为父进程及子进程采样和的峰值；校准和训练是单独阶段。", "",
                  "| 范围 | 方法 | 蛋白/基因 | 历史召回 | 实验阳性 | 阴性纳入 | 家族正确/已归类/可比 | 秒 | MiB |",
                  "|---|---|---:|---:|---:|---:|---:|---:|---:|"])
    for row in compare:
        lines.append("| {scope} | {method} | {proteins}/{genes} | {historical_recovered}/{historical_total} | "
                     "{positive_recovered}/{positive_total} | {negative_admitted}/{negative_total} | "
                     "{family_correct}/{family_assigned}/{family_total} | {elapsed_seconds} | {peak_rss_mib} |".format(**row))
    lines.extend(["", f"负参考查询为 At {negative_queries['At']}、Os {negative_queries['Os']}、"
                  f"外部面板 {negative_queries['external_curated']} 条。"
                  "At 的合规负参考查询为空，其排除表现来自竞争域与正证据不足。"
                  "扩充参考后重放旧规则的历史召回在拟南芥较高。改进规则在外部小面板与旧联合规则持平，"
                  "因此当前数据无法判断规则复杂度带来的泛化收益。", "",
                  "## 局部树与结构", "",
                  f"完成 {len(phylogeny)} 个局部树评估表条目，其中支持家族 {sum(r['supported']=='True' for r in phylogeny)}、"
                  f"改变纳入判定 {sum(r['membership_changed']=='True' for r in phylogeny)}。"
                  "局部树比较训练面板最近分支，重采样支持不外推为全超家族系统发育关系。", ""])
    for row in structure:
        if row["status"] == "compared":
            lines.append(f"- {row['accession']} 与 {row['partner']} 有 {row['high_confidence_ca_pairs']} 个对应 Cα，"
                         f"RMSD {float(row['rmsd_angstrom']):.2f} Å。对应残基范围和模型版本见结构比较表。")
    lines.extend(["", f"满足保守筛选并进入待预测 FASTA 的蛋白为 {len(predictions)} 条。"
                  "结构候选以域重叠竞争且已有证据仍不足为前提。基因模型截短或历史坐标不定的案例优先走注释复核。"
                  "运行范围为本地 CPU 和既有结构复核。", "",
                  "## 冻结条件与交接", "",
                  "补齐少见家族、同源隔离的实验阳性与困难阴性，复核无明确历史映射、退化模型及广义域冲突。"
                  "扩充独立面板后复核漏检和误纳入，再决定阈值及版本登记。 [交接](Phase02B_Handoff.md)", ""])
    atomic_bytes(project / "reports/Phase02B_Reference_Expansion_Report.md", ("\n".join(lines) + "\n").encode())
    handoff = """# Phase 02B 交接

状态 **PARTIAL**。工作区参考、模型和实验记录都在本目录。正式全蛋白组测试采用 Release 63 的 At 和 Os。外部测试仅使用经过同源组隔离的少量实验对照序列。

- [阶段报告](Phase02B_Reference_Expansion_Report.md)、[鉴定规程](SDR_Identification_Protocol.md)。
- [家族覆盖](../reference/hmm_family_coverage.tsv)、[原基准逐成员审计](../benchmark/Phase02B_Missed_Member_Audit.tsv)。
- [方法比较](../benchmark/phase02b_method_comparison.tsv)、[独立验证](../benchmark/independent_validation.tsv)、[争议成员](../benchmark/ambiguous_members.tsv)。
- 优先补齐原始模型或独立证据，复核截短/融合及多位点映射，扩充未参与调参的实验阳性和困难阴性。当前使用试验规则，不生成冻结文件。

从项目根目录使用 Phase 02 的 Windows 独立环境。按顺序对 scripts/phase02b.py 运行 reference、audit、structures、benchmark、report 和 validate。归档校验、独立面板和运行证据由 run_manifest.json 对应。正式麦族全蛋白组鉴定需要后续阶段的明确验收。
"""
    atomic_bytes(project / "reports/Phase02B_Handoff.md", handoff.encode())
    entries, _ = phase01_inputs(root)
    input_paths = [root / "database/metadata/genome_catalog.json"]
    for scope in ("At", "Os"):
        input_paths.extend(root / entries[scope]["files"][kind] for kind in ("protein", "gff3", "genome"))
        input_paths.append(root / f"database/genomes/{scope}/processed/gene_transcript_protein.tsv")
        previous = root / PREVIOUS / "benchmark" / scope / "latest.json"
        input_paths.append(previous)
        previous_info = json.loads(previous.read_bytes())
        input_paths.append(root / previous_info["path"] / "completed.json")
    input_paths.extend(sorted((project / "config").glob("*")))
    input_paths.extend(sorted((root / "scripts").glob("phase02b*.py")))
    outputs = [p for p in sorted(project.rglob("*")) if p.is_file() and "raw" not in p.parts and p.name != "run_manifest.json"]
    manifest = dict(status="PARTIAL", generated_at=timestamp(), platform=platform.platform(),
                    python=platform.python_version(), blastp=version(root,"blastp"), mafft=version(root,"mafft"),
                    libraries={name: importlib.metadata.version(name) for name in ("biopython","pyhmmer","numpy","psutil")},
                    input_sha256={path.relative_to(root).as_posix(): sha256(path) for path in input_paths},
                    output_sha256={path.relative_to(root).as_posix(): sha256(path) for path in outputs})
    atomic_bytes(project / "run_manifest.json", json_bytes(manifest))
