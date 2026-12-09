# 人工复核证据包使用说明

从逐座报告进入 22 张复核卡。每张卡包括物种、组装、基因及异构体关系、三面板、建议身份与家族、反向证据和剩余问题。17 个历史变化座以另一张索引逐条核对。

- [原始异构体映射](isoform_inventory.tsv)、[基因座三面板](locus_three_panel_results.tsv)、[异构体三面板](isoform_three_panel_results.tsv)
- [阳性 HSP](positive_blast_hsps.tsv)、[竞争 HSP](competing_blast_hsps.tsv)、[Pfam／FAR](pfam_far_domain_hits.tsv)、[家族 HMM](family_hmm_hits.tsv)、[B41 与 B43 校准](SDR73C_SDR7C_model_calibration.tsv)
- [现有局部树](archived_local_tree_evidence.tsv)、[限定比对](alignments/bounded_alignment.fasta)、[锚点比对摘要](alignment_pair_summary.tsv)、[簇去冗余保守位点](reference_conserved_columns.tsv)、[候选位点映射](candidate_conserved_site_projection.tsv)、[基序模式](motif_observations.tsv)
- [官方蛋白 FASTA](alignments/review_proteins_official.fasta)、[参考来源与版本](alignments/reference_anchor_manifest.tsv)、[树输入序列](alignments/phylogeny_sequences.fasta)、[树输入 ID 及状态](alignments/phylogeny_input_manifest.tsv)

从仓库根目录使用原 Phase 02 解释器。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$d = 'projects/SDR/phase03b22/manual_review'
& $py -B -X utf8 "$d/build_evidence.py"
& $py -B -X utf8 "$d/review_report.py"
& $py -B -X utf8 "$d/verify_package.py"
```

官方 FASTA 保留原序列和 ID。对齐输入只移除末尾终止符，内部星号在比对时用 X 表示。保守列从 1 开始，以 bounded_alignment.fasta 为坐标。树准备比对从同一 MSA 选列并剔除全空列，树输入和保守位点表的列号各自独立。局部树结果来自已有重放回执。建议列等待人工接受、修订或驳回。

[输入摘要](input_manifest.tsv) · [测试和输出校验](run_manifest.json)
