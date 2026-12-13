# 染色体证据分层复核

**基因位置可判，供体与远端精确边界未决。** [Dvorak 等原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6208953/)以 Avni 2017 Zavitan 组装对 AL8/78 v4.0。作者将易位的 7BS 片段置于区块 7，相对 4A 伪分子坐标递增方向呈反向，相对 7DS 保持着丝粒向端粒方向。以 7D 为比较对象并不指定 D 供体。

## 直接复核

原文 XML 给出的三个附件 MD5 均与 PMC 开放存档下载相同。按 [S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6208953.1/122_2018_3165_MOESM2_ESM.xlsx) 第一表和 Notes 解码，第 3380、3381、3486 工作表行对应编号 3378、3379、3484。最后一行所指焦点 TRIDC4AG058480.5 的 F 列明确为 7，M 列为 50,225,067，深绿 FF00B050，符合反向共线。此为原作者直接列出的模型。当前 AET7Gv20235800 基因跨度 50,224,979–50,227,593 包含该 7D 坐标，位置相容仍需核转录本。见 [原表抽取](literature/Dvorak_S1.tsv)、[坐标口径](literature/coordinates.tsv)。

三个 S1 转录本起止与 [release 63 GFF3](audits/Zavitan_GFF.tsv) 逐一相符。TRIDC4AG056470 基因始于 640,594,076，.2 始于 640,594,166，差 90 bp。TRIDC4AG056510 与 .1 都始于 640,877,889。原文两起点差 283,723 bp，基因间无锚注释空隙按 640877889 − 640596362 − 1 得 281,526 bp。TRIDC4AG058480 基因 650,758,562–650,761,237，起点在右锚起点以远 9,880,673 bp，**与断点区间无交集**。.5 起点为 650,758,886，冻结证据为 .4。7A 对应 TRIDC7AG010200 为 47,301,950–47,304,532。所有本地位置按 1 基闭区间。

原文给出 81,791,655 bp。S1 区块 7 标号记录从编号 3379 到 4350，记录外包络长 85,538,224 bp，部分没有着色共线单元。外包络和物理片段不可混用。以近端锚起点加正文长度无法对应 S1 明确末端标记，东拼边界会产生伪精度。连续远端为 UNRESOLVED。焦点归入区块可由原表直接判定。

## 跨版问题及修稿

[模型表](audits/focus.tsv)分列 Ta v2.1、Td v1、Tdic v1、Svevo Rel.2.0。Ta 4A/7A 起点分别为 668,032,577 和 57,688,190，Td 为 655,225,863 和 52,210,835。04E 新版 Svevo 两个模型起点为 668,748,917 和 59,560,564。[端点复算](audits/projections.tsv)中 14 条有 11 条两端分别定位，9 条复用 655,906,287、655,906,311、655,906,459 之一，不能把端点当作连续接头或九次独立重复。Liu 2025 的 CS-IAAS 767 kb 是两个事件断点间距。各版需要序列、方向和双翼唯一锚，未作坐标平移。

[逐句清单](audits/manuscript_sentences.tsv)以修订 Markdown 行号定位。第 137 行距离正确，需改左锚解释。第 181 行首句必须替换。建议英文用语如下。

> In Zavitan, TRIDC4AG058480 lies distal to the published breakpoint interval. Dvorak et al. assigned transcript TRIDC4AG058480.5 to synteny block 7 and recorded a collinear position on 7D. This placement is consistent with retention on a translocated segment, but does not establish the ancestry of the individual copy.

第 53、300 行和图 4D 将断点夹区放大，区块另用标号轨道，标出不同模型。第 183 行区分原七参考和新增探索。图与原稿未写入。
