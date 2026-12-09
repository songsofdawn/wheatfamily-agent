# Phase 03B-2.3 成员证据裁决

自动化证据裁决覆盖 22 座、58 条异构体。21 座保留高置信 SDR 身份，1 座保留可能成员身份。19 座暂列 SDR73C，3 座保持家族未定。证据源于冻结 v0.3 和官方模型的逐段对账。

| 物种 | 原始基因座 | 身份 | 家族 | 置信度 | 证据蛋白 |
| --- | --- | --- | --- | --- | --- |
| Aet | AET1Gv20441900 | high_confidence | NA | unresolved_boundary | AET1Gv20441900.1 |
| Tu | TuG1812G0100001929.01 | high_confidence | NA | unresolved_boundary | TuG1812G0100001929.01.T03 |
| Hv | HORVU.MOREX.r3.1HG0047060 | probable | NA | unresolved_same_cluster_nonself_support | HORVU.MOREX.r3.1HG0047060.1 |
| Aet | AET2Gv21233900 | high_confidence | SDR73C | provisional_reference_dependent | AET2Gv21233900.1 |
| Hv | HORVU.MOREX.r3.2HG0209470 | high_confidence | SDR73C | provisional_reference_dependent | HORVU.MOREX.r3.2HG0209470.2 |
| Sc | SECCE1Rv1G0026830 | high_confidence | SDR73C | provisional_reference_dependent | SECCE1Rv1G0026830.1 |
| Sc | SECCE2Rv1G0137670 | high_confidence | SDR73C | provisional_reference_dependent | SECCE2Rv1G0137670.1 |
| Ta | TraesCS1A03G0461300 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS1A03G0461300.2.CDS |
| Ta | TraesCS1B03G0549100 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS1B03G0549100.1.CDS |
| Ta | TraesCS1D03G0433300 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS1D03G0433300.2.CDS |
| Ta | TraesCS2A03G1294300 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS2A03G1294300.1.CDS |
| Ta | TraesCS2B03G1485200 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS2B03G1485200.1.CDS |
| Ta | TraesCS2D03G1257100 | high_confidence | SDR73C | provisional_reference_dependent | TraesCS2D03G1257100.1.CDS |
| Td | TRITD2Av1G287760 | high_confidence | SDR73C | provisional_reference_dependent | TRITD2Av1G287760.1 |
| Td | TRITD2Bv1G256590 | high_confidence | SDR73C | provisional_reference_dependent | TRITD2Bv1G256590.2 |
| Tdic | TRIDC1AG026050 | high_confidence | SDR73C | provisional_reference_dependent | TRIDC1AG026050.2 |
| Tdic | TRIDC1BG030950 | high_confidence | SDR73C | provisional_reference_dependent | TRIDC1BG030950.1 |
| Tdic | TRIDC2AG078130 | high_confidence | SDR73C | provisional_reference_dependent | TRIDC2AG078130.1 |
| Tdic | TRIDC2BG086030 | high_confidence | SDR73C | provisional_reference_dependent | TRIDC2BG086030.1 |
| Tu | TuG1812G0200005984.01 | high_confidence | SDR73C | provisional_reference_dependent | TuG1812G0200005984.01.T01 |
| Td | TRITD1Av1G110120 | high_confidence | SDR73C | provisional_reference_dependent | TRITD1Av1G110120.3 |
| Td | TRITD1Bv1G108510 | high_confidence | SDR73C | provisional_reference_dependent | TRITD1Bv1G108510.5 |

## AET1Gv20441900 与 TuG1812G0100001929.01

对 11 条官方转录本逐段从基因组重建外显子、cDNA 和 CDS，核对 CDS 相位和翻译。全部 cDNA 和 CDS 序列吻合。AET 的 .2 和 .7 使用相同的下游编码起点 246721090，给出同一条 284 aa 蛋白，均为 .1 长模型的连续子串。.2 的注释外显子跨过 .1 的第一个内含子，.7 使用另一个转录起始边界。Tu 的 .T02 注释外显子跨过 .T01 的 287255537–287255762 内含子，并使用下游编码起点 287255952。其蛋白为 .T01 长模型的连续子串。这些是可核对的注释结构差异。实际可变剪接、转录起始及内部翻译起始仍缺少独立读段或蛋白证据。

AET .1 出现 TC-AG，.5 出现 GC-AC，.6 出现 AT-AG。其他已观察连接为 GT-AG 或 GC-AG。十条翻译与官方蛋白一致。AET .5 的首密码子为 TTG，常规翻译首位为亮氨酸，官方蛋白标为甲硫氨酸，余位吻合。三条非典型连接及 TTG 起始均须查阅独立证据。Tu 的三条模型在本轮均未发现非典型连接。长模型支持 SDR73C 倾向，短型的历史 SDR7C 局部树支持保留。座级家族保持未定。

## 大麦、其余参考敏感成员与历史对账

大麦 HORVU.MOREX.r3.1HG0047060 的 Q42850 精确自匹配从裁决证据中排除。异种 historical:783 及其他同簇成员保留为非自身、相关证据。B41 家族模型缺少充分留出校准。Q42850 与 historical:783 按一个同源簇计数。

其余 19 座保留暂定 SDR73C。结构域支持 SDR 超家族身份，B41/B43 域分数及小参考面板的保守位点为辅助指标。2 座具归档 SDR73C 局部树支持。17 个历史变化座已复现，7 座为相关阳性参考互换，10 座为困难阴性搜索空间改变，两项均单列为分析口径影响。

[基因座叠加层](locus_adjudication_overlay.tsv) · [异构体叠加层](isoform_adjudication_overlay.tsv) · [历史对账](historical_17_adjudication.tsv) · [官方序列重建](splice/transcript_reconstruction.tsv) · [剪接连接](splice/junctions.tsv) · [异构体结构对比](splice/isoform_pair_structures.tsv)
