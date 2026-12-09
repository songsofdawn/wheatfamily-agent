# 代表蛋白选择

| 物种 | 选择成功／编码座 | 官方 Canonical | 最长完整 CDS | 暂定最长有效 CDS | 无有效代表 | 代表蛋白序列去重后 |
| --- | --- | --- | --- | --- | --- | --- |
| 粗山羊草 AL8/78 | 39,614／39,614 | 18,971 | 9,829 | 10,814 | 0 | 39,133 |
| 野生二粒小麦 Zavitan | 62,569／62,569 | 26,264 | 16,398 | 19,907 | 0 | 62,025 |
| 大麦 Morex | 35,825／35,825 | 35,797 | 1 | 27 | 0 | 34,526 |

先选通过完整性审核的官方 `Ensembl_canonical`。否则以 CDS 长度选完整模型，同长用稳定 ID 排序。若只有可对账的部分 CDS，按有效 CDS 长度选暂定代表，同长时考虑官方标记。无法选出的编码座保留 `no_valid_representative`。完整模型要求 ATG、同框终止、整密码子、无内部终止、翻译一致、无未确认残基，并遵循 GFF3 的不完整标记和首 CDS 相位。代表选择入口只读取注释和序列。

部分模型允许末端不齐或已知可解释的替代起始，前提是整密码子翻译与官方蛋白相符且无内部终止。暂定代表只说明当前 CDS 边界未满足完整性条件。GFF3 内的官方 Canonical 状态和替代原因均可追踪。

[选择逐座 TSV](../representative/representative_transcripts.tsv) · [备选及淘汰原因](../representative/representative_selection_audit.tsv) · [代表蛋白 FASTA](../representative/representative_proteins.fasta)
