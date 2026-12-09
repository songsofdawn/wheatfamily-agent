# Phase 03A.1 交接

**PARTIAL，继续使用暂定规程 v0.3。** Phase 03A.1 的分类叠加表是本轮审计的主入口。Phase 03A 原始分类、原始搜索、基因组文件和 Phase 02C 的模型及规程按 SHA-256 核验并留存。

## 文件和主键

- [候选对账](candidate_reconciliation.tsv)、[同源组对账](homeolog_group_reconciliation.tsv) 和 [分类叠加](Ta_SDR_audited_classification.tsv) 的主键为官方基因座 ID。分组以 group_id 汇总。同一基因座只有一行，组大小统计以成员行计数。
- [拷贝槽位对账](copy_slot_reconciliation.tsv) 的主键为 slot_id。每个槽位对应同源组及预期亚基因组，source_gene_id 可包含来自同一二联体的两个基因。低覆盖片段、N 富集区间和无法定位均有独立状态。
- [困难阴性](hard_negative_audit.tsv) 按基因座列出判定，[异构体表](hard_negative_isoform_evidence.tsv) 给出同源分数、FAR、Pfam、基序及家族 HMM 证据。Pfam 与竞争参考的一致性用于审计叠加表的拒绝判定。
- [重点家族成员](family_review_member_evidence.tsv) 的主键为家族与蛋白 ID。原始家族成员和争议近邻分别标明。家族比较支持独立于身份等级，局部树列选择对应代表序列。每族候选 FASTA 位于本目录，局部比对和树位于 runs/families。
- [模型审计](model_anomaly_audit.tsv) 按基因座分级，使用 [转录本和外显子表](model_anomaly_transcripts.tsv) 及 [局部 HSP](model_anomaly_genomic_hsps.tsv) 回查。注释 cDNA 和独立剪接读段的证据分别记录。对高优先级位点可用同组装资源继续查验接头和单倍型。
- [限定比较成员集](family_bounded_comparison_members.tsv) 记录达到本轮比较条件的成员。后续比较须保留每条记录的 Phase 03A 身份和源版本。[审计报告](Phase03A1_Audit_Report.md) 给出全家族的适用范围。

## 从项目根目录复现

使用已有 Windows Phase 02 环境，先核对归档散列，再读历史 TSV 和局部序列。复现只重跑本目录中的审计，包括八个家族的 MAFFT 比对和小型邻接树，以及受审基因座的局部 TBLASTN。复算槽位使用 Phase 03A 原 HSP。大文件及命令原始输出位于 runs 并由本目录 Git 规则排除。软件、参数、测试和摘要见 [运行清单](run_manifest.json)。

```powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/audit_common.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/reconcile.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/negative_audit.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/family_audit.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/model_audit.py
& .venv/phase02/Scripts/python.exe -B -X utf8 -m unittest discover -s tests -p 'test_*.py' -q
& .venv/phase02/Scripts/python.exe -B -X utf8 -m unittest discover -s projects/SDR/phase02c/tests -q
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03a1/publish_audit.py
```

Phase 03B 可按同一规程组织证据和筛查。重点保留 SDR108E 与 SDR115E 的边界、SDR50E 的弱参考、短域模型及未定位拷贝槽位。启动下一阶段或正式冻结全家族名录需另外依据相应验证结果。
