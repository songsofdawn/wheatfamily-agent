# 核验与复现

## 不依赖历史工程的核验

从附加文件 3 提取 verify_evidence.py。两个 ZIP 在同一目录时，用装有 NumPy 的 Python 执行以下命令。无需联网，不读原始序列。

```powershell
python -B verify_evidence.py Derived_Evidence.zip Opportunity_Set.zip
```

检查 132 个文件摘要、成员嵌套、机会集、32 组原始抽样计数的上尾概率和分位数、Holm、36 个整块区间、4 个集合和 10 个文件前缀的总量。无法据此声称重新获得了原始基因组或完整 RNA 文库。

## 仓库核验

以最终交付的 Git 版本为准。历史计算基线为 53dc64ddb6453b56cf5e9e700f4c0914b27efcef。所有命令从仓库根执行。在只读核验时，使用以下命令验证各目录的 SHA-256，勿对 Python 使用 -O。

```powershell
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06h/seal.py --verify
```

该命令验证交付文件。加 --inputs 同时检查上游输入，需要本地缓存。输出清单记录内容文件，sha256_manifest.tsv 另含输出清单，自身不参与自哈希。每个阶段的 run_manifest.json 登记实际环境和步骤，Run_Log.md 标注失败和限制。阶段输入清单包括脚本直接使用的记录或完整上游清单。只读历史阶段不写入。

## 需要复算时

在单独副本按 G1、G2、G3、G4、G5、G6、H 的顺序运行各阶段清单命令。使用的原件须按输入清单验证。缺失原件时停止对应的序列检查，不得用结果表代替原始读取。基因组窗口来自 phase06a/cache/windows.fa、phase06c/data/AL8_v6.tsv 指定的两个缓存，读端为 phase06c/cache/DRR842311.gz 及同名 .cont 延长段。回源参考 phase06a、phase06c 和 phase06c_s 的脚本、来源记录和日志。上游原始文件不在此次提交中。

- G1 先查历史清单与文件，再按排序重建编码秩、密度、质量、空间统计和区块。重读四棵树，抽取六座并按链方向翻译。G2 复算精确期望、限制连接、读段竞争和 P93。补件附带的检查脚本配合基线使用时，无内部审稿登记也能输出 P93。
- G3 用已存返回值运行 references.py 和 revise.py。只有更新检索时才运行 records.py 与 retry.py，外部服务返回会变化。G4 先运行 plots.py、tree.py、data.py 再生成工作簿。工作簿依赖桌面 Node、artifact-tool 和样式检查工具。G5 为人工网页政策核对，固定当次取舍，投前核对新政策与价格。
- G6 先按签认结果在私有副本更新文本，使用文档 Python 和 Microsoft Word 导出。H 的 render.py 依赖 Poppler，再执行 qa.py 与 trace.py。若改动正文行数，要同步映射。建立新清单仅在新的版本副本中执行 seal.py --build。Word、图件元数据、压缩包时间戳等可导致重建文件字节不同，优先比对数据、提取文本和独立统计，原交付按哈希核验。
- 上游参数、软件和历史时间看原阶段运行清单。没有重建 v0.3 模型、重新估树或全量重跑模拟。统计核验与全部历史步骤从头重跑的范围不同。
