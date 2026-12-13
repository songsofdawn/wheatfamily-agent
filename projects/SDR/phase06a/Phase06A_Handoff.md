# Phase 06A 交接

工作停在 06A。复核从 [报告](Phase06A_Report.md)、[问题矩阵](Reviewer_Issue_Matrix.tsv)、[验证](Validation_Report.md) 和 [全文件索引](sha256_manifest.tsv) 开始。保持 2f4c6daa 基线，只读既有阶段。下阶段先审 [假说表](Scientific_Question_and_Hypothesis_Matrix.tsv) 和 [资源](Reference_Resource_Manifest.tsv)。

1. **06C READY，优先。** 读取 Annotation_Recovery_Pilot.tsv、pilot/ORF_check.tsv、pilot/proposed.fna、pilot/liftoff.tsv 和 pilot/nt_models.tsv。先确认 TRIDC2AG047110 上游首段和 TRIDC2BG049700 延长部分。独立比对新版同位 DNA、CDS 相位及全长转录支持，排除错误首端或旧异构体共存。不得把新蛋白中的点直接当作基因组终止。AL8/78 v6 和 B12 近缘阴性分别在取得数据前保持阻塞。
2. **06B EXPLORATORY。** 从 literature/Dvorak_S1.tsv、audits/focus.tsv、pilot/spel_hits.tsv、pilot/spel_reverse.tsv 和 pilot/legacy_summary.tsv 起步。预先列出 7D 竞争假说、第二近缘的单倍型选择与转换检测。无法区分时仅报位置与未定同源。Shi 需与图名相连的 Table 1、旧版本和序列，不能对当前行序配对。
3. **06D READY，限预注册和局部验证。** 从 pilot/ranks.tsv、audits/clusters.tsv 和 pilot/cluster_anchors.tsv 起步。先锁共享簇分层与机会集，保留阴性结果。无合格留出时不得复用探索尾频当验证。

未执行 06B–G、大规模 reads 或泛基因组下载。下一次若获批准，应建新目录、先锁定本阶段清单和门禁。
