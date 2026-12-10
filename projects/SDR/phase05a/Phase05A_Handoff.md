# Phase 05A 交接

状态整合与规划 **COMPLETE**。SDR 科研整体 **PARTIAL**。论文主分析采用 316 个冻结严格座与 04D 搜索重放结果，04A 独立用于敏感性比较。公共组织表达、GO 和 KEGG 仍需通过数据兼容性验收。

| 入口 | 内容 |
| --- | --- |
| [项目上下文](../../../PROJECT_CONTEXT.md) | 后续任务的第一阅读入口，含数据版本和保护范围。 |
| [阶段状态](Phase05A_Project_State.md) | 工作区、本地原始数据、历史阶段和关键证据的复核。 |
| [覆盖矩阵](Analysis_Coverage_Audit.tsv) | 分析缺口及对应现存路径。 |
| [结论矩阵](Claim_Evidence_Matrix.tsv) | 支持文件、证据等级及论文措辞。 |
| [研究路线](Phase05_Roadmap.md) | 05B 到 05E 科学问题、先导、输入、方法、交付和验收。 |
| [本轮校验](Phase05A_Validation.md) · [SHA-256](sha256_manifest.tsv) | 只读重放命令、历史测试差异、关键证据及交付文件指纹。 |

## 05B 首个计算任务

在新目录 `projects/SDR/phase05b/` 建立四座试点映射。Ta 使用 `TraesCS4A03G0970700`、`TraesCS7A03G0214000`，Td 使用 `TRITD4Av1G234280`、`TRITD7Av1G026230`。从[冻结严格集](../phase03b2/datasets/strict_comparison_set.tsv)取得 evidence transcript/protein/CDS ID，逐条连接[序列映射](../phase03b2/integration/sequences/sequence_id_mapping.tsv)、[03C 树成员](../phase03c/SDR117E/strict/members.tsv)与[Phase 01 对应 GFF3 和 CDS](../../../database/metadata/genome_manifest.tsv)。

按原 strand/phase 还原外显子、编码区和翻译，保存每个模型的原始 ID、坐标、对账状态、FAR 域和架构证据。由相同 GFF3 提取 Ta/Td 染色体和亚基因组蛋白编码座分母。四座已包含负链 Td 4A，以及分别使用证据 `.8` 和代表 `.1` 的 Td 7A；另以 Tu 的 `TuG1812S0002700900.01` 验证未定位分支。以四座主映射无歧义、坐标和翻译与锁定记录吻合、异常明确保留为先导验收。通过后扩展到所有 316 严格座，再对 393 个核心暂定座执行相同规则的敏感性比较。

05C 可并行先登记 04D/04A 配对样本及版本，主要率分析以 05B 的序列和结构 QC 为输入。05D 可先查元数据和少量 ID，缺兼容定量或背景的分支保持 BLOCKED。旧 `phase05/` 的五件历史候选资料自提交 `90df8011ac8fafd2773d911dbd69bc52beaa6f10` 起纳入版本控制，保留供历史研究参考。05A 启动时的状态见校验回执。
