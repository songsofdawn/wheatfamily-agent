# v0.3 运行快照

本轮复用 Phase 02C 暂定规程、Phase 02B 已有阈值及 Phase 03A 候选并集策略。按 SHA-256 核对规程、参数、已保存 Pfam 与 FAR 模型、家族 HMM、参考序列、证据判定代码和历史基线。三套 BLAST 查询分别为跨物种 SDR 参考 292 条、原 v0.3 阴性 1 条、困难阴性复核 19 条。全部新筛查物种使用各自相同的三个 FASTA，并统一排除任何受试物种和普通小麦的直接同物种参考。补充阴性命中保留复核标记，身份判定沿用原 v0.3。

家族模型表区分 v0.3 联合判定继续使用的 Phase 02B 校准模型、Phase 02C 留出复核的状态、报告级辅助模型和无可用模型的家族。家族证据需要同源、相容结构域或局部树交叉支持。候选层保留低分报告，蛋白长度用于质量观测和原局部树排队。Pfam 逐模型版本和 GA、FAR 及 HMM 阈值见快照所附表格。

运行采用 blastp: 2.17.0+、PyHMMER 0.12.3 和 MAFFT v7.526 (2024/Apr/26)。局部树沿用邻接树与列重采样。实际查询、命令、运行时间和输出摘要见各物种运行记录及总清单。

本轮实施的变化限于多物种输入、通用 CDS/GFF3 对账、冻结统一查询集与证据导出。历史规程和参数文件保留原 SHA-256。

[执行快照](../config/v03_execution_snapshot.yaml) · [HMM 模型表](../config/hmm_model_policy.tsv) · [Pfam 版本表](../config/pfam_versions.tsv) · [输入清单](../input_manifest.tsv)

### 已装载的 HMMER 后端

用当前 PyHMMER 库在内存中序列化模型，运行库实际写出的头为 HMMER3/f [3.4 | Aug 2023]。执行时的 YAML 快照保留原摘要，精确后端版本及核验方法见 [引擎指纹](../config/engine_fingerprints.json)。
