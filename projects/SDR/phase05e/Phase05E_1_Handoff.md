# Phase 05E-1 交接

**阶段状态 COMPLETE，可进入 Phase 05E-2。** 英文初稿见 [manuscript.md](manuscript.md)。科学问题、纳入规则、统计结果、解释及限制均已落实到主文或补充材料。

## 05E-2 组版入口

1. 按 [figure_index.tsv](figure_index.tsv) 的新图号和面板号组合现有源图和数据，再用 [figure_legends.md](figure_legends.md) 核对统计单位、图例和分母。正文 Figure 2 以性状与架构总览为主，完整四家族树见 Figure S2。基序和注释安排到 Figures S9–S10。
2. 优先核对 Figure 3 的同源组计数和复制统计单位、Figure 4 的有效率区间和同号配对、Figure 5 的 TPM 单位和分面纵轴。Figure S6 保留标明版本的 04A 历史图供对照。源图全部登记，冗余视图留档可查。
3. 按 [补表初稿 S1–S9](supplement/README.md) 整理投稿版文件。归档表以原始键和版本连接，保留全部测试、有效分母及排除原因。检查期刊图注、参考文献体例和数据可用性链接。
4. 按 [科研陈述矩阵](claim_traceability.tsv) 审校摘要和讨论。整体科研边界继续以已有证据为准。断点、供体、祖先拷贝保留率和麦族候选生化功能均有未解条件。独立表达与未通过的富集分支持续保留 BLOCKED。

## 版本和复现

本地 `main` 与远端 `origin/main` 均为 `b47783203f023b82e1a64482fa4135d3b8f42e04`。启动时 Git 工作区干净。交付时 Git 状态仅含下列 Phase 05E 新文件，尚未提交或推送。原阶段和冻结结果保持原样。

- 主文和证据：`manuscript.md`、`figure_index.tsv`、`figure_legends.md`、`claim_traceability.tsv`。
- 补充材料：`supplement/README.md`、`supplement/sources.tsv`。
- 文献：`references/doi_sources.tsv`、`references/doi_verification.json`、`references/reference_register.tsv`、`references/verify_dois.py`。
- 报告：`Phase05E_1_Report.md`、`Phase05E_1_Handoff.md`、`Validation_Report.md`。
- 复现和清单：`assemble_indexes.py`、`validate.py`、`input_manifest.tsv`、`run_manifest.json`、`sha256_manifest.tsv`。

从仓库根目录运行 `python -B -X utf8 projects/SDR/phase05e/validate.py` 可只读复核已封存稿件和清单。图索引或公用资料改动后，详见 [运行清单](run_manifest.json) 的生成与封存顺序。
