# 复现入口

从 WheatFamily-Agent 根目录执行。基线为 [fc33aba](https://github.com/songsofdawn/wheatfamily-agent/tree/fc33aba82b53700e7fe0a3f917dc25bcc660b2d7)。本目录为本地审阅交付，须与仓库和本地输入一同保留。重建会覆盖本目录生成件，请在副本中运行。论文唯一排版输入为 [manuscript.md](manuscript/manuscript.md)。修改行数后同步 [行号映射](logs/paragraphs.tsv)，逐句检查引文与证据，再运行 trace.py。图注由正文提取。

## 先确认数据边界

1. 用 [input_manifest.tsv](input_manifest.tsv) 验证当前输入。公开来源和组装登录号见正文表 1、S1 及 [文献表](Reference_Validation.tsv)。仓库中的文件以基线 Git 树为准。原始基因组、个别归档包、缓存、RNA 前缀与历史运行环境可能仅在本地。缺少文件须按原始 manifest 的来源和版本重新获取并核对摘要。不要用更新装配替代。重建论文并不需要重跑全蛋白组。
2. 查看 [全表目录](supplement/catalogue.tsv)、[字段表](supplement/dictionary.tsv)、[分母](supplement/denominators.tsv) 和 [说明](supplement/README.md)。工作簿仅供阅读。补充图的旧页保留原编号，按 [逐页索引](figures/supplementary/index.tsv) 对应新组。旧表 S1、S2、S3/S4、S5、S6、S7/S8/S9 依次归入现 S1、S2、S3、S4、S6、S5。旧 4A 坐标解释服从本文图 6。2B 服从 S9 的 RNA_segments 和修订列。
3. 方法细节见 [身份冻结规程](../phase02c/reports/SDR_Identification_Protocol_v0.3.md)、[执行快照](../phase03b2/config/v03_execution_snapshot.yaml)、[空间协议](../phase06d/Protocol.md)、[候选协议](../phase06c/Protocol.md) 与 [转录专项](../phase06c_s/Protocol.md)。同源主分析使用 04D。原始运行参数、种子和命令以各阶段 run_manifest、脚本、树日志和 S7 各情景表为准。历史脚本在原环境解释，勿直接在冻结目录再次执行。
4. 空间数组以家族名、模式及 stat 连缀为键，存各次配置的分子。对照 S7 的 n 和 num，按大于或等于观察分子的次数加一后除以 100000。32 项升序乘剩余检验数，累积最大值截于 1。复算脚本仅核查既有抽样。树和 RNA 直接读取原始输出，检查结果见 [checks](logs/checks.tsv) 与 [splits](logs/splits.tsv)。

## Windows 重建命令

使用项目虚拟环境、桌面运行时 Python 和 Node、Word 16 及 Poppler。版本与路径见 [运行登记](run_manifest.json)。脚本使用相对路径。桌面运行时缺失时需安装相应依赖并调整工具路径。工作簿使用 artifact-tool，Windows 下为字体工具提供缺失的 POSIX 文件模式兼容处理。工作簿构建在系统临时目录放置脚本与依赖链接。PDF 通过 Word 固定格式导出并要求嵌入字体。

~~~powershell
$ErrorActionPreference = "Stop"
$dir = "projects/SDR/phase06f/scripts"
$py = ".venv/phase02/Scripts/python.exe"
$doc = "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
& $py -B -X utf8 "$dir/audit.py"
& $py -B -X utf8 "$dir/draws.py"
& $py -B -X utf8 "$dir/figures.py"
& $py -B -X utf8 "$dir/panels.py"
& $py -B -X utf8 "$dir/supplement.py"
& "$dir/workbook.ps1"
& $doc -B -X utf8 "$dir/document.py"
& "$dir/export.ps1"
& $py -B -X utf8 "$dir/trace.py"
& $py -B -X utf8 "$dir/bibliography.py"
& $doc -B -X utf8 "$dir/render.py"
& $doc -B -X utf8 "$dir/verify.py"
& $py -B -X utf8 "$dir/manifest.py"
~~~

本版 1,536 个直接和上游核查文件中，有三项不在基线 Git 树内。原始核对需要 06A/cache/aws2（Dvorak 原始工作簿）、06D/cache/PMC13746720（Zhu 正文）和 06D/cache/long.Protein.faa.gz（长穗山羊草蛋白组），实际路径大小写见输入清单。前两项由 audit.py 直接读取，第三项用于上游校验。回源入口分别为 [原论文补件](https://doi.org/10.1007/s00122-018-3165-8)、[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13746720/) 和 [GWH 组装](https://ngdc.cncb.ac.cn/gwh/Assembly/24533/show)。原始基因组和读段并未计入这三个文件的统计，若要重跑上游分析仍需相应数据。

每步检查退出值。fetch.py 仅记录首次题录请求，离线复现使用 references/crossref.json，无须刷新。绘图 PDF、Office 文件和归档的生成时间可能变化，应核对内容和本次摘要。生成新版本时需重做逐页人工检查。完整性清单不包含清单自身。未取得新版 Zavitan 配套 DNA 和索引，无法用当前输入复核其全基因组坐标。任何公开发布须另核数据许可与敏感路径。
