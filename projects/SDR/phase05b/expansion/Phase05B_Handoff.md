# Phase 05B-2 交接

主输入继续沿用 03B-2 冻结严格集及同一组装的 Release 63 数据。所有阶段只读使用 [316 座主表](locus_features.tsv)、[异构体主键与原始 ID](id_mapping_audit.tsv) 和 [分析资格](analysis_eligibility.tsv)。官方压缩数据、v0.3、历史阶段和 05B-1 归档均保持原样。

## 后续计算

1. **05B-3** 可先按四家族汇总证据与代表模型差异，对保守结构和潜在注释偏差做同源组级比较。使用 04D 正交候选和 04A 敏感性记录相互核对。若后续授权扩展暂定队列，使用冻结 393 座、独立目录和独立统计表。此轮覆盖 316 严格座。
2. **05B-4** 技术输入已齐备。先从同一 03C 归档创建独立对照和替换队列，单独将 L064 的 `.1` 换为官方 `.8`。保留所有其他树叶、参考与分析参数，比较 4A/7A 焦点分割、内部支持度和距离，并用同源列掩蔽检查缺口效应。建树敏感性另按授权运行。
3. **05C** 可将 316 条通过模型级 QC 的证据 CDS 与 04D 候选对连接，使用 04A 评估版本敏感。所有对按双侧覆盖、可比密码子、移码、缺省和状态单独筛选。技术合格的基因座数与可估计的进化率序列对数分别报告。

## 复现

在仓库根目录运行。材料缓存可安全复用，SHA-256 不符时重新提取。输出和图表随命令生成。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
& $py -B -X utf8 projects/SDR/phase05b/expansion/pipeline.py compute
& $py -B -X utf8 projects/SDR/phase05b/expansion/pipeline.py seal
& $py -B -X utf8 projects/SDR/phase05b/expansion/pipeline.py verify
```

先读 [全量报告](Phase05B_Expansion_Report.md)，再按 [图表索引](figure_index.tsv)、[异常](exceptions.tsv)、[树输入](tree_tip_reconciliation.tsv) 调用所需证据。
