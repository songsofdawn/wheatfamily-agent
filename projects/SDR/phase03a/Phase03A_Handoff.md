# Phase 03A 交接

**PARTIAL。** 普通小麦试运行结果使用暂定规程 v0.3。以基因座为分类和统计单位，蛋白与基因座通过 Phase 01 映射表关联。各表保留官方 ID。

## 结果入口

- 基因座判定及方法并集见 [分类表](Ta_SDR_final_classification.tsv) 和 [候选并集](Ta_SDR_candidate_union.tsv)。`protein_ids` 是直接命中异构体，`all_protein_ids` 是这些基因座的全套官方蛋白异构体。
- 异构体证据见 [证据表](Ta_SDR_member_evidence.tsv)、[异构体归并](Ta_SDR_isoform_summary.tsv)、[候选 FASTA](Ta_SDR_candidate_proteins.fasta) 和 [争议 FASTA](Ta_SDR_ambiguous_proteins.fasta)。`direct_candidate=False` 表示因同座关系保留的异构体。
- 争议成员和非接纳成员可通过 [争议表](Ta_SDR_ambiguous_members.tsv)、[拒绝表](Ta_SDR_rejected_members.tsv) 和 [复核队列](Ta_SDR_review_queue.tsv) 检索。拒绝表以基因座为单位，保留表头便于机器读取。争议表以蛋白为单位，`locus_status` 给出归并后的基因座判定。
- 同源组以 `group_id` 为主键，同一槽位多个基因以分号分隔。用 [配对证据](Ta_SDR_homeolog_pair_evidence.tsv) 回查双侧共线性，用 [区间复核](Ta_SDR_homeolog_copy_review.tsv) 和 [HSP](Ta_SDR_homeolog_genomic_hsps.tsv) 追踪 TBLASTN。配对表 `outside_sdr_union` 提示需回查的并集外注释座。
- [质量控制](Ta_SDR_quality_control.tsv) 使用蛋白 ID 关联。潜在异常分为短域、同源覆盖不完整、非相邻竞争结构域或额外区域、CDS 末尾不完整和基因组重建差异等。异构体和基因座计数见 [报告](Phase03A_Report.md)。
- [运行清单](run_manifest.json) 记录软件、重放命令、参数和文件摘要。原始 Pfam、BLASTP、家族 HMM、共线性蛋白对比、局部树和基因组区间搜索结果归档在本目录的 `runs/`，原始和中间运行产物由本目录的 Git 规则排除。

## 从项目根目录重放

使用现有 Phase 02 Windows 环境。共线性阶段复用 `runs/diamond/diamond.exe`，其发行包校验值和来源在运行清单中。搜索开始前脚本按输入审计重新核对本地原始文件，无需再次下载 Phase 01 数据。若需从归档恢复，保留与本批结果对应的 `runs/` 和 Phase 01、Phase 02 系列输入。

```powershell
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/search.py
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/synteny_search.py
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/classify.py
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/homeology.py
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/genome_qc.py
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase03a/publish.py
```

下轮优先核对高证据争议蛋白和竞争酶家族、SDR108E 等高丰度家族的近缘分支、同源组中的低覆盖或并集外配对，以及有基因组命中的未配对槽位。生物学缺失仍需验证，家族阈值继续沿用 v0.3。原阶段资料留在各自目录供重验。
