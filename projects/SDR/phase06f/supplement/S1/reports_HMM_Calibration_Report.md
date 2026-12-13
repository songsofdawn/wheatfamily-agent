# Phase 02C 家族 HMM 校准

旧 49 家族按实际参考分区重算。已有模型的校准状态汇总为 {'calibration_missing_or_small': 22, 'insufficient_seeds': 18, 'holdout_score_overlap': 5, 'separated_in_development': 4}。使用按旧参考簇划出的非 At/Os 留出组和 1 条旧开发阴性。新实验验证面板没有参与定阈。家族负类同时包含其他 SDR 和有身份依据的非 SDR 蛋白。每簇任意一个异构记录通过即计为命中。缺失报告得分只在阈值边界计算中按 0 处理，原始得分表保留 NA。

超过最少留出簇门槛并有开发间隔的家族为 SDR114C, SDR119C, SDR368C, SDR460A。定阈后另保存全部模型对 8 个严格独立阴性簇的得分，便于核对宽域竞争证据。新模型按重新打开的归档 HMM 评分，避免文本模型序列化的微小数值差。

| 重点家族 | 模型 | 种子簇 | 目标留出簇 | 最低目标减最高非目标 bits（整序列/域） | 判定 |
|---|---|---:|---:|---|---|
| SDR108E | B08 | 32 | 21 | -191.33283233642578 / -191.1508026123047 | holdout_score_overlap |
| SDR108E | SDR108E_C | 32 | 21 | -181.61407470703125 / -181.33456420898438 | holdout_score_overlap |
| SDR110C | B09 | 26 | 9 | -55.93608093261719 / -55.79225158691406 | holdout_score_overlap |
| SDR110C | SDR110C_C | 22 | 9 | -56.47077178955078 / -56.32299041748047 | holdout_score_overlap |
| SDR12C | B14 | 8 | 6 | -9.665321350097656 / -9.548980712890625 | holdout_score_overlap |
| SDR12C | SDR12C_C | 6 | 6 | -20.84363555908203 / -20.74334716796875 | holdout_score_overlap |
| SDR1E | B18 | 6 | 4 | -6.62786865234375 / 3.310302734375 | holdout_score_overlap |
| SDR50E | B34 | 3 | 2 | -6.613397598266602 / -1.4008617401123047 | calibration_missing_or_small |
| SDR65C | B37 | 23 | 7 | -12.312667846679688 / -12.134292602539062 | holdout_score_overlap |
| SDR65C | SDR65C_C | 13 | 7 | -4.0977783203125 / -3.8636016845703125 | holdout_score_overlap |
| SDR7C | B43 | 11 | 2 | 137.45498657226562 / -6.6416473388671875 | calibration_missing_or_small |
| SDR7C | SDR7C_C | 7 | 2 | 151.2124481201172 / 4.535003662109375 | calibration_missing_or_small |
| SDR93E | NA | 0 | NA | NA / NA | insufficient_seeds |

重建种子取训练簇，每簇一次，按物种轮取。质量筛查剔除非标准残基及偏离家族长度中位数 ±25% 的种子。MAFFT `--auto --thread 1`，PyHMMER Builder 随机种子 42。输出记录 ≥80% 非缺口列、在这些列中 ≥90% 一致的列数，以及序列上两类常见基序出现次数。基序仅作为质量观察。共享目标与异家族标签的簇视为参考分类冲突。重叠家族可依据最低目标和最高异家族记录细查分支；当前数据未验证亚家族阈值。

原 Pfam GA 和 TC 按模型自带值比较。自建模型无官方 GA/TC，表中作不可用。阈值表保留原自定义、两侧端点及具有 ≥5 bits 间隔时的中点。广义 Pfam 部分展示 SDR 留出参考检出率，家族层面不适用。重建模型用于比较，当前规程继续用原已启用模型，待新实验对照和近邻差异复评后再决定替换。

[模型审计](../benchmark/hmm_family_calibration.tsv) · [阈值对照](../benchmark/hmm_threshold_comparison.tsv) · [逐条分数](../runs/hmm_calibration_scores.tsv) · [严格阴性得分](../benchmark/hmm_strict_negative_scores.tsv) · [新种子](../runs/calibration/new_seeds.tsv)
