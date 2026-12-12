# 文献核对记录

检索截止 2026-12-12。正文 [1–21] 延续原文献顺序，第 21 条改给三个版本化 ENA 入口。[22–32] 的完整作者、年、题名、来源、DOI 及上阶段矩阵号在 [added.tsv](added.tsv)。完整书目见 [bibliography.md](bibliography.md)。书目信息取自上阶段保存的 Crossref 记录。科学解释结合 [逐篇比较](../../review/Literature_Comparison.tsv)、本轮 [查询与候选网址](search_log.json) 和 [访问回执](shi_access.tsv)。后者 SHA-256 是访问当时的响应指纹，动态 API 的字节可能变化。

## Shi 等 2018 的开放问题（N01）

[预印本](https://doi.org/10.1101/424739) 由 bioRxiv API 确认发布日期为 2018-09-23。[收录摘要](https://ndl.iitkgp.ac.in/re_document/biorxiv/biorxiv/_content_10_1101_424739v1) 可核实 41 个成员和六组。按题名、DOI、摘要中的命名范围、补充材料和序列关键词检索，查阅 bioRxiv、Europe PMC、Crossref、OpenAlex 和 Figshare。14 个端点中 bioRxiv 正文、PDF、补充材料及源 XML 页面访问返回 403。Europe PMC 的 PPR56694 记录标记 hasPDF=N、hasSuppl=N，其补充文件接口返回错误说明 XML，即便 HTTP 为 200 也没有可用表。OpenAlex 仅给出 bioRxiv 原站 PDF 地址，Figshare 按论文 DOI 返回空列表。公开索引覆盖有限，不能断言原作者没有提供补充材料。

未获得可追溯至具体组装的完整旧表。旧 ID、旧组装、跨版映射、全长全同和近似匹配均未判定。[本研究 Ta 清单](../supplement/revision/Ta117E.tsv) 只有当前 41 个核心暂定座，其中 39 个严格。每一行均标 unresolved，行序不能对应到旧文章。将来若获得原表，应保存原始 ID、版本和序列，先做可查的组装间对应，再区分唯一全同、多个全同、近似与未解。不能从现有差额报告新增座。

## 其余引文边界

- [22、24–28] 用作分类、节节麦、4AL 定位及其他 FAR 实验背景。文献 [8] 的单独构建体实验配合 [21] 和 S9 逐项核对。TaFAR2、TaFAR3 的近似匹配均不承担酶活证明。TaFAR5–10 只用于背景，未将名称移植到本研究特定座。
- [6、29–32] 提供已有染色体重排框架。Dvorak 等原文 synteny block 7 段的两个基因 ID 与 Tdic 对 Sc 投影一致。历史报告坐标与 release 63 来源分列于 published_interval.tsv。左锚起点差 90 bp 的原因仍未判定。不能从该区间单独推出一个 SDR 的移动路径。

