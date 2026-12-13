# 旧 FAR 逐名核查

**Shi 跨版对应 BLOCKED，独立来源对照已运行。** 重新访问 [预印本 PDF](https://www.biorxiv.org/content/10.1101/424739v1.full.pdf) 和 2018-09-23 早期路径成功，API 仅列 v1、published 为 NA。未核实另一正式发表版本。28 页原稿第 24 页前后为文献及图件过渡，文字第 339–340 行给出 Table 1 和引物表 S1 的表题。末四页逐图检查，未见登录号表体或嵌入附件。方法第 109–118 行写 EnsemblPlants，未锁定发布版。页面、T1、补件、候选附件和 XML 多次 403，Europe PMC 标记无 PDF/补件且补件接口给错误 XML，Figshare DOI 检索为空。不能由此声称原作者未提供。

[逐名表](prior_FAR_gene_crosswalk.tsv)按第 25 页图 1 顺序人工读名，第 26 页星号为前人研究标志，第 27 页图 3B 表达核对单列。A/B/D 后缀各 11/16/14。没有从图形长度或数字名称推导登录号。旧名 41/41，旧序列 0/41，反向 Ta 暂定 41（严格 39）对 Shi 可验证 0/41。两个方向分行保存，行号不是交叉键。恢复需取得 Table 1 原件或作者提供的版本化 FASTA，再将同版本官方记录与表按登录号、长度和序列哈希对账。没有代发联系。

## 独立可追溯对照

[预设口径](resources/budget.md)先判全长全同和基因座多重性，再考查双向覆盖、身份与竞争分数。对 Ta 131,813 条蛋白及 Aet 全异构体分别运行 BLASTP 和全同枚举。全部竞争与比对串见 pilot/mapped_Ta.tsv、mapped_Aet.tsv。反向在相同 HSP 集逐座倒排，见 pilot/legacy_reverse.tsv。该步骤不等于反向最佳命中。pilot/construct_map.tsv 是前四条先行子集，不重复计数。

- TaFAR1–5 由 Wang 2017 补表 4 和 GenBank 交叉核对，6–8 依 Chai 2018。8 条中全同唯一 2、近似 5、歧义 1。TaFAR4 AMR68894.1 对 TraesCS5A03G1240000.1.CDS，TaFAR5 AID81988.1 对 TraesCS4D03G0014500.1.CDS。TaFAR6 同时近似 3B 和未定位座，先排冗余。TaFAR1 的首位接近 4A03G0764700，不能据 4AL 臂名指认 4A03G0970700。TaFAR2 首位为 7D，4A 与 7A 仍为竞争者。功能限原构建体。
- [节节麦 S3](literature/Aet_S3.tsv)恢复 10 条登录对象。AMH86041.1 在 GenBank 称 FAR11，按原表记 Ae.tFAR1。M8B4B3 为 SV1，其余八条现行 FASTA 与 UniParc 查询返回空体，改取 UniSave 条目版本 1 并核 F775 编号。原研究未给所有条目的序列版本，历史快照与实验材料一致性未完全证实。Ae.tFAR1、2、3、4、6 有文献实验标签。10 条得全同唯一 3、近似 4、未确认 3。Ae.tFAR2 对 AET7Gv20235800 的局部一致性 100%，覆盖目标约 98.99%，仍属近似。Ae.tFAR1 与 6 首位同座，不能默认一对一。
- [总表](pilot/legacy_summary.tsv)和[分类计数](prior_FAR_mapping_summary.tsv)区分来源。身份百分数按单 HSP，覆盖为跨度除以全长。无匹配只表示未达预设条件。缺旧表时不能计算本研究新增成员数。
