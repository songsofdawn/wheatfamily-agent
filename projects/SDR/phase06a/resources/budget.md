# 运行前预算
起始 main 2f4c6daa80ffa38f563f10aec3454b6d172029c1 第27次，git status --short --branch 干净，git ls-remote origin refs/heads/main 一致。16 逻辑 CPU，可用内存 17641688 KiB / 32670448 KiB，C 可用 32.50 GiB，GitHub、GWH 与 bioRxiv PDF 可达。仅取 GWHBFXR00000000.1 蛋白（染色体级、提供配套注释，按数万蛋白估计压缩约 10–25 MB），单文件上限40 MB。文献及 API 同限。只从本地流取目标窗口 ±5 kb、展开一份 Ta 蛋白库，临时空间预留 1 GiB，BLAST 单任务，预计分钟级。整套新增 DNA、RNA reads 与群体集合不取。
## 先定历史映射规则
旧表必须有原始 ID 与可追踪序列，未知来源 SOURCE_UNAVAILABLE。对所有当前蛋白含异构体逐序列全同扫描，去末端星号，按 gene 计 EXACT_UNIQUE / EXACT_MULTIPLE。另留 BLASTP E≤1e-5 全部竞争 HSP。无精确时按最高 bit 单 HSP 一致性≥98% 且两个序列跨度均≥95%，合格且距最高分≤2% 的不同座多于一个为 AMBIGUOUS，一个 NEAR_MATCH，余为 NO_CONFIRMED_MATCH。反向穷举每个当前 SDR117E 暂定座所连旧记录。独立构建体分表，绝不按名补入 Shi。
