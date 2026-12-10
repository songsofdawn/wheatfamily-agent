# Phase 05C-1C Ka/Ks 方法先导

**COMPLETE。** 33 个比对场景（23 个 E、10 个异构体或共同比对场景）各运行 3 个方法，保存 99 个方法级结果。CODEML 共 99 次运行（含 0 次边界重试），按同一比对的最高似然选记录，同时登记初值跨度。程序版本为 PAML 4.10.10。CODEML 使用 runmode=-2、CodonFreq=2、自由 κ/ω，YN00 使用标准遗传密码、各对独立频率、无额外路径加权。NG86 使用 Biopython 1.88。CODEML 有 method 2 输出时取较高精度 dN、dS 和近似 SE。对标准误阶段遇边界退出的初值，在独立目录关闭 SE 重试，保留失败日志。完全相同序列的比值仍不可估。[PAML 官方版本](https://github.com/abacus-gene/paml/releases/tag/v4.10.10) · [YN00 手册](https://github.com/abacus-gene/paml/wiki/yn00) · [Biopython 方法说明](https://biopython.org/docs/1.88/api/Bio.Align.analysis.html)

## 23 个 E 场景

| 方法 | 实际估算对 | 可输出比值 | 无本轮诊断标记 |
| --- | ---: | ---: | ---: |
| CODEML_F3x4 | 23 | 16 | 13 |
| PAML_YN00 | 23 | 16 | 13 |
| Biopython_NG86 | 23 | 15 | 14 |

A 层 11 个先导均进入估算，7 个 CODEML 结果无诊断标记。其余层选入了重复 CDS 和深分化等技术诊断。进入估算说明比对已合格，率的可解释性另行判断。

7 对可比较 CDS 完全一致，保留原估算值而比值记 NA。CODEML 可在这类场景返回极小正 dS 的参数下界，YN00 和 NG86 返回零。Ta/Td 7A 一对非零但低 dS。P1192、P2031 的 CODEML dS 分别为 5.844 和 10.352，YN00 同样触发高 dS，P2031 的 NG86 给出饱和哨兵。高 dS 为诊断风险指标，受密码子信息、模型和比对共同影响。

| 对照 CODEML | 比值差不超过 2 倍 | 超过 2 倍 | 至少一法无比值 |
| --- | ---: | ---: | ---: |
| PAML_YN00 | 15 | 1 | 7 |
| Biopython_NG86 | 8 | 7 | 8 |

逐对表保留 dN、dS 和 Ka/Ks 的实际差值。PAML YN00 在 16 对共有比值中 15 对与 CODEML 相差不超过 2 倍。NG86 在部分低分化和高分化对更敏感，作为诊断对照。结果为目的性样本，不能外推四家族选择压力分布。[逐对方法结果](pairwise_rates.tsv) · [差值](rate_method_comparison.tsv) · [边界和失败](estimation_failures.tsv) · [候选 dS 阈值](rate_threshold_sensitivity.tsv)

## SDR117E 四焦点 E 结果

| 关系 | 方法 | dN | dS | Ka/Ks |
| --- | --- | ---: | ---: | ---: |
| Ta_Td_4A | CODEML_F3x4 | 0 | 2e-05 | NA |
| Ta_Td_4A | PAML_YN00 | -0 | -0 | NA |
| Ta_Td_4A | Biopython_NG86 | 0 | 0 | NA |
| Ta_4A_7A | CODEML_F3x4 | 0.02053 | 0.10556 | 0.19449 |
| Ta_4A_7A | PAML_YN00 | 0.0213 | 0.0876 | 0.24315 |
| Ta_4A_7A | Biopython_NG86 | 0.020197 | 0.10457 | 0.19314 |
| Ta_Td_7A | CODEML_F3x4 | 0.00186 | 0.00895 | 0.20782 |
| Ta_Td_7A | PAML_YN00 | 0.0018 | 0.0089 | 0.20225 |
| Ta_Td_7A | Biopython_NG86 | 0.0017894 | 0.0095848 | 0.1867 |
| Td_4A_7A | CODEML_F3x4 | 0.01945 | 0.11839 | 0.16429 |
| Td_4A_7A | PAML_YN00 | 0.0204 | 0.0967 | 0.21096 |
| Td_4A_7A | Biopython_NG86 | 0.019043 | 0.11937 | 0.15953 |

| 关系 | 异构体场景 | 有效密码子 | CODEML dN | CODEML dS | CODEML Ka/Ks |
| --- | --- | ---: | ---: | ---: | ---: |
| Ta_Td_7A | T | 494 | 0.00188 | 0.00507 | 0.37081 |
| Ta_Td_7A | E_common | 478 | 0.00186 | 0.00895 | 0.20782 |
| Ta_Td_7A | T_common | 478 | 0.00194 | 0.00522 | 0.37165 |
| Td_4A_7A | T | 494 | 0.0207 | 0.10969 | 0.18871 |
| Td_4A_7A | E_common | 478 | 0.01945 | 0.11839 | 0.16429 |
| Td_4A_7A | T_common | 478 | 0.0195 | 0.1136 | 0.17165 |

Td 7A 完整 T 为 .1，完整 E 为 .8。对比双方共同的 478 个密码子后，Ta/Td 7A 的 dS 和比值仍对模型敏感，两种模型的 dS 均低于 0.01。Td 内部 4A/7A 的差值较小。Ta/Td 4A 比较区 CDS 完全一致，比值不可估计。AABB 共存证据继续来自历史树、局部共线和独立组装证据。Ka/Ks 或树枝长度不足以确定绝对复制年代、正选择、方向与供体。

## 不确定度与下一轮判断

对四个焦点 E 比对用固定种子 31523、100 次密码子列重抽样做 NG86 方法诊断。以下为经验 2.5%–97.5% 分位，Ka/Ks 区间用可估计重采样项。CODEML 和 YN00 的 SE、初值似然跨度及失败比例均保留。

| 座对 | 可估计重采样 | dS 区间 | Ka/Ks 区间 |
| --- | ---: | ---: | ---: |
| P1997 | 0/100 | 0–0 | NA–NA |
| P1995 | 100/100 | 0.067831–0.14244 | 0.11791–0.35112 |
| P2112 | 97/100 | 0.0014661–0.021034 | 0–0.86594 |
| P2652 | 100/100 | 0.079813–0.15716 | 0.095436–0.26571 |

技术结果支持下一轮分批配对 QC 及估算，先筛关系和比对再确定有效分母。候选口径使用 ≥150 有效密码子、两端 ≥0.80、0.01≤dS<2 并核查可辨同义信息、参数边界与方法差异。正式估算等待新阶段授权，分析规则见[拟冻结方案](Phase05C_Full_Analysis_Protocol.md)。

[SDR117E 全部场景](focal_SDR117E_rates.tsv) · [异构体配对](isoform_rate_sensitivity.tsv) · [不确定度](rate_uncertainty.tsv) · [逐次初值](codeml_all_initializations.tsv)
