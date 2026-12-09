# Phase 04｜交接与复现

从仓库根目录执行。Phase 01 正式数据和 Phase 03 的成员、序列、模型和系统发育结果作为只读输入。Phase 04 的输出和参考快照独立存放。v0.3 规则文件和历史名录仍由原阶段维护。

## 优先文件

| 用途 | 文件 |
| --- | --- |
| 七物种局部双侧共线证据 | [seven_species_collinearity.tsv](04A/seven_species_collinearity.tsv) |
| 严格／暂定正交候选及原始 ID | [orthology_groups.tsv](04A/orthology_groups.tsv) · [orthology_group_members.tsv](04A/orthology_group_members.tsv) |
| 普通小麦 A/B/D | [ABD_homeolog_groups.tsv](04A/ABD_homeolog_groups.tsv) · [ABD_homeolog_pairs.tsv](04A/ABD_homeolog_pairs.tsv) |
| 复制、缺位和基因组命中 | [duplication_candidates.tsv](04A/duplication_candidates.tsv) · [copy_slot_audit.tsv](04A/copy_slot_audit.tsv) · [copy_slot_genomic_HSPs.tsv](04A/copy_slot_genomic_HSPs.tsv) |
| 家族树和共线性图 | [八页 PDF](04A/figures/phylogeny_collinearity.pdf) |
| SDR460A 逐座和全异构体 | [member audit](04B/SDR460A_member_audit.tsv) · [isoform evidence](04B/all_locus_isoform_evidence.tsv) |
| 边界参考和 29 条候选复评 | [reference inventory](04C/reference_sequence_inventory.tsv) · [candidate reassessment](04C/boundary_candidate_reassessment.tsv) |
| 争议剪接、读段和翻译状态 | [逐模型证据](04C/disputed_transcript_evidence.tsv) · [验证报告](04C/Disputed_Transcript_Report.md) |

跨表以 `species + gene_id` 或 `stable_locus_key` 关联，不删除各自的原始 ID。共线表中的带物种前缀键写作 `物种|原基因座`。树使用场景固定的异构体，以 `tip_id` 回查。跨物种正交候选、亚基因组同源候选和同谱系旁系候选分别使用关系字段。多拷贝、受树支持的竞争配对及仅传递连通的关系须检查配对表，不直接按组内全连接解释。

## 重放

环境及版本为 Python 3.13.13、Biopython 1.88、PyHMMER 0.12.3、Matplotlib 3.11.2、DIAMOND 2.2.9、TBLASTN 2.17.0+、MAFFT 7.526 和 IQ-TREE 2.4.0。DIAMOND 复用 Phase 03A 归档二进制。MAFFT、TBLASTN 和 IQ-TREE 复用项目已有 Windows 环境。Matplotlib 和 pypdf 用于图件及核验。

```powershell
$phase04Python = '.venv/phase02/Scripts/python.exe'
& $phase04Python -B -X utf8 projects/SDR/phase04/verify.py inputs
& $phase04Python -B -X utf8 projects/SDR/phase04/prepare.py
& $phase04Python -B -X utf8 projects/SDR/phase04/copy_slots.py
& $phase04Python -B -X utf8 projects/SDR/phase04/plot.py
& $phase04Python -B -X utf8 projects/SDR/phase04/audit460.py
& $phase04Python -B -X utf8 projects/SDR/phase04/boundary.py
& $phase04Python -B -X utf8 projects/SDR/phase04/transcript_reads.py
& $phase04Python -B -X utf8 projects/SDR/phase04/test_phase04.py
& $phase04Python -B -X utf8 projects/SDR/phase03c/verify_phase.py --hash-only
& $phase04Python -B -X utf8 projects/SDR/phase04/verify.py outputs
```

`runs/` 保存中间文件、完整 DIAMOND 和 TBLASTN 输出、命令日志及 RNA 数据前缀。大体积的基因组和读段以本地引用复用。若需恢复 RNA 输入，按表达来源清单下载相同 mate 1 的压缩前缀，支持从断点继续。将原始压缩前缀以 `runs/rna/<SRR>_1.fastq.gz.part` 保存，保留前 201,326,592 字节，并核对清单里的前缀 SHA-256。已有 `sampled.fastq.gz` 可直接重放。官方整库 MD5 用以标识全量源文件。位点审计严格使用抽样范围内的完整记录。

报告和表格受输出清单保护。使用 `verify.py check` 按现有清单校验。重跑输出模式会基于当次本地文件生成新清单，留存旧清单以便比较变化。对可能丢失、模型缺失和翻译证据的复核应继续在独立证据层中进行。
