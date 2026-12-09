# Phase 04E 交接

## 基因组与转录证据验证

**本轮科研状态 PARTIAL。** G05 与 G04 的 v1 缺注释位点在独立 Svevo Rel.2.0 中均存在正式高可信注释，两个核心竞争模型的剪接结构已分开。G04 的小穗短读段支持共享 GT–AG 连接，非标准 AT–AG 和完整转录本仍待验证。G07 的两种计算异构体尚无全长分子证据。野生二粒小麦新增的 4A 对应座支持 SDR117E 两座在 AABB 阶段已共存。独立组装确认两座及候选区间的侧翼，具体重排连接和供体仍未解析。

| 交付 | 内容 |
|---|---|
| [G05/G07/G04 验证报告](G05_G07_G04_Validation_Report.md) | 官方序列、独立注释、三份完整双端文库、分层判定 |
| [候选转录本](candidate_transcript_evidence.tsv) · [逐连接](splice_junction_evidence.tsv) | 候选和独立注释投影、相位、深度、MAPQ、合格片段 |
| [RNA-seq 比对投递](full_rna_alignment_receipts.tsv) · [逐库连接](rna_junction_by_run.tsv) · [阳性比对记录](qualifying_splice_alignments.tsv) · [特异区段连续读段](model_specific_contiguous_evidence.tsv) | 完整 FASTQ 身份与计数、全基因组比对、实际支持记录 |
| [SDR117E 断点报告](SDR117E_Breakpoint_Report.md) · [尺度比较](breakpoint_comparison.tsv) · [独立断点证据](SDR117E_Breakpoint_Evidence.tsv) | 局部锚点切换、独立组装端点投影 |
| [位点和基因结构](SDR117E_Locus_Coordinates.tsv) · [侧翼基因](SDR117E_Flanking_Gene_Order.tsv) · [逐锚点表](SDR117E_Local_Synteny.tsv) | 七个基线物种与独立 Svevo Rel.2.0 局部数据 |
| [竞争性演化模型](SDR117E_Evolutionary_Models.md) · [局部演化研究报告](SDR117E_Evolutionary_Report.md) | 祖先共存、复制／重排模型与推翻条件 |
| [候选 CDS 结构图](figures/candidate_coding_models.png) · [4A/7A 顺序图](figures/SDR117E_local_synteny.png) · [断点端点图](figures/SDR117E_breakpoint_brackets.png) | 分别显示坐标结构、侧翼基因顺序和独立组装投影 |
| [公开来源](public_evidence_sources.tsv) · [测试记录](test_results.tsv) · [SHA-256](sha256_manifest.tsv) | 数据和实验级别、实测断言及交付校验 |

运行脚本顺序为 `genome_evidence.py`、`local_synteny.py`、`alternate_assembly.py`、`alternate_check.py`、`alternate_transcripts.py`、`derive_evolution.py`、`independent_flanks.py`。完整 RNA 路径用 `fetch_sra.py`、`convert_sra.py`、`rna_align.py`、`splice_probes.py`，生成报告、图和测试用 `publish_validation.py`、`plot_validation.py`、`test_genome_transcript_validation.py`。RNA 基因组索引用 `minimap2 -x splice:sr -I 1250M -t 4 -d <species.mmi> <genome.fa.gz>`，需要原项目基因组、注释、DIAMOND 库和 Phase 04D 的未截断邻域结果。工具版本和输入指纹随交付保存，基因组索引、SRA/FASTQ 和原始比对存于 ignored 的本地 `runs/`。[工具和注释来源](genome_validation_tool_sources.tsv) · [官方输入清单](official_region_sha256.tsv) · [FASTQ 指纹](sra_fastq_conversion.tsv)

后续优先检查三处候选的同品系独立长读长原始分子，并用覆盖不同起始和终末外显子的设计验证 G05 和 G07 的竞争模型。对 4A/7A，应先核实独立组装约 655.906 Mb 的跨界 DNA 分子和 7B 的互惠邻域，再区分易位、复制及同源保留。第 15 次提交是本轮基准，Phase 04A–D 的历史结果原样保留。

## 先前的提交复现与 SDR460A 审计

**总状态：PARTIAL**。复现修复为 PASS。SDR460A 的架构漏检和阴性覆盖缺口已通过重新搜索证实。探索性规则缺少独立植物 NmrA 对照、独立 IFR/麦族 PIP 阳性和候选功能实验。

| 交付 | 内容 |
|---|---|
| [提交后可复现性审计](Reproducibility_Audit.md) | 14/15 提交关系、修复范围、命令、LF 与 CRLF 检出及历史修改拒绝实验 |
| [SDR460A 规则一致性报告](SDR460A_Rule_Consistency_Report.md) | 架构门槛、区间重叠、混淆矩阵、实验边界与 v0.4 探索方案 |
| [参考面板](reference_panel_v2.tsv) · [序列](reference_panel_v2.fasta) | 26 条参考的功能标签、来源、序列版本和留出判定 |
| [混淆矩阵](architecture_confusion_matrix.tsv) · [逐序列比较](calibration_comparison.tsv) | 五个面板、七种规则、Wilson 95% 区间及 122 条麦族候选诊断 |
| [HMM 指纹](model_sources.tsv) · [逐域命中](model_hits.tsv) | 七个原模型、阈值、匹配坐标和分数 |
| [测试记录](test_results.tsv) · [交付清单](sha256_manifest.tsv) | 实际退出码、重跑的哈希一致性、Phase 04E 文件 SHA-256 |

在仓库根目录用 `.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase04e/calibrate.py` 可基于原 HMM、Phase 04D 已登记参考序列和 UniProt JSON 快照重算所有评分表。模型文件需有原始本地副本，脚本会核对归档 SHA-256。用同一 Python 运行 `projects/SDR/phase04e/audit_repro.py` 可复跑隔离检出和本地证据测试。后者复现原故障时也使用本机的历史 ignored 输入和依赖。测试记录在每次复跑时更新，生成文件的 SHA-256 可在新运行后重新登记。

后续优先补充与麦族更接近的非 PIP NmrA 功能阴性，以及与已有历史参考隔离的 IFR 功能阳性。完成预注册评估和代表性麦族酶学验证之后，再决定是否定稿 v0.4。工作基准为原第 15 次提交。研究输出和修复均在当前工作区，Phase 04A–C 及 v0.3 冻结结果原样保留。
