# Phase 03B-2 交接

新增 Td、Tu、Sc 使用原 Phase 03B-1 冻结配置。Ta、Aet、Tdic、Hv 复用归档证据。困难阴性及异构体冲突保留审计来源。未完成的独立验证和家族争议留在人工复核队列。

## 数据入口

- [基因座名录](../integration/Triticeae_SDR_gene_catalog.tsv)和[异构体证据](../integration/Triticeae_SDR_isoform_evidence.tsv)
- [严格比较](../datasets/strict_comparison_set.tsv)、[暂定接纳](../datasets/provisional_accepted_set.tsv)、[争议与待补漏](../datasets/unresolved_candidate_set.tsv)和[纳入原因](../datasets/dataset_membership_audit.tsv)
- [家族成员矩阵](../comparison/family_provisional_accepted_matrix.tsv)、[家族存在状态](../comparison/family_presence_status_matrix.tsv)和[亚基因组分布](../comparison/subgenome_family_distribution.tsv)
- [证据 FASTA](../integration/sequences/Triticeae_SDR_evidence_proteins.fasta)、[证据 CDS](../integration/sequences/Triticeae_SDR_evidence_CDS.fasta)和[跨物种序列 ID](../integration/sequences/sequence_id_mapping.tsv)
- [人工复核队列](../audit/remaining_manual_review_queue.tsv)和[外群基准入口](../integration/outgroup_benchmark_index.tsv)

## 重放

从仓库根目录调用原 Phase 02 Windows Python 环境。搜索回执和大文件保留在本机，完整的本阶段引擎输出按目标和快照摘要复用。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$stage = 'projects/SDR/phase03b2'
& $py -B -X utf8 "$stage/stage.py" freeze
& $py -B -X utf8 "$stage/benchmark_dedup.py"
& $py -B -X utf8 "$stage/stage.py" preflight
& $py -B -X utf8 "$stage/stage.py" screen
& $py -B -X utf8 "$stage/audit_members.py"
& $py -B -X utf8 "$stage/integrate.py"
& $py -m pip install --target "$stage/runs/plot_deps" "matplotlib==3.10.8"
& $py -B -X utf8 "$stage/figures/plot.py"
& $py -B -X utf8 "$stage/test_runner.py" base phase02c phase03b1 phase03bt phase03b2
& $py -B -X utf8 "$stage/publish.py"
```

优先使用严格集合的稳定 ID 对应证据蛋白及 CDS，再按每个家族的证据状态扩大工作集。普通小麦的历史参考差异、SDR108E/SDR115E、SDR93E、蛋白边界不完整的模型和未定位座应带入后续分析。若进一步评估精确去重，需控制搜索报告空间并核对原始同分 HSP、域与分类。

[输入摘要](../input_manifest.tsv) · [执行快照](../config/v03_execution_snapshot.yaml) · [阶段运行清单](../run_manifest.json) · [测试结果](../test_results.json)
