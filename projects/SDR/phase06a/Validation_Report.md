# Phase 06A 验收与复算说明

2026-12-13，Asia/Shanghai。验收对象为本地 06A 证据包。科学状态 PARTIAL。见 [检查断言](validation/checks.tsv)、[运行清单](run_manifest.json)、[输入](input_manifest.tsv) 和 [交付指纹](sha256_manifest.tsv)。路径以仓库根为准，报告中的链接以本目录为准。

## 保护及核查

起始 git status --short --branch 为 main 与 origin/main 同步且干净。第 27 次提交 2f4c6daa80ffa38f563f10aec3454b6d172029c1，标题 Complete Phase 05E-3B SDR manuscript revision and reviewer responses。git ls-remote 实查 main，未 fetch、回退、提交或推送。结束复查同一提交、暂存区无改动，变化仅限新目录。早期项目上下文的历史快照仅作索引。

[历史核对](validation/history.tsv)逐件重算 05E-1、组版、审查、3B 清单 17+336+65+342 项及使用的 18 个 Release 63 原始压缩输入。其余历史路径记录现场哈希并结合 Git 状态核验。未宣称重新验收全部 Phase 01 文件。另查七个原模型来源表。只读抽取最新 PDF 17 页、Word 257 段及补表九页签行数，结合 304 行 Markdown、正式图页结构与主张追踪，见 [文档记录](validation/documents.tsv)。未重新排版或逐像素验图。审计时发现蛋白坐标跨度不能用于 HMM 覆盖，已回到七份原表读取 hmm_coverage 并断言范围。04B 树和冻结蛋白不同的条目保留两个 ID。

## 可复现入口

在项目根目录使用 PowerShell。只读验证命令如下。

~~~powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06a/scripts/validate.py
~~~

完整重算应使用工作副本保留原件。重算会更新该副本的 06A 表，不运行历史阶段写入脚本。保留 cache 中有来源记录的响应，含档案 PDF、XML、ZIP 与 FASTA，均为本地忽略项。若缺缓存，先建 cache，按 run_manifest.json 网络命令重取并核哈希。下载器使用系统 Python 与 requests，单项 40 MB 上限。外部动态响应可能变化，需区分新快照。局部窗口由 extract.py 流读官方压缩 DNA，缓存可重建。图名与星标为人工读图录入，复核 Shi PDF 第 25–27 页；外部资源判断、论文建议、矩阵与报告含人工审读，不由数值脚本自动生成。

~~~powershell
$v = ".venv/phase02/Scripts/python.exe"
$p = "projects/SDR/phase06a"
foreach ($step in "history","extract","homology","expression","annotation","reconstruct","cluster","extend","audit","integrate") {
    & $v -B -X utf8 "$p/scripts/$step.py" *> "$p/logs/$step.txt"
    if ($LASTEXITCODE -ne 0) { throw $step }
}
~~~

每个网络批次以 resources/同名.txt 指定，原始响应时间、类型、字节、错误及 SHA 见 [访问总表](resources/access.tsv)，BLAST 命令见 logs/homology.txt、annotation.txt、extend.txt。validate.py --seal 仅用于当前基线的本轮生成，要求本地与远端未变、无其他工作区改动。常规检查不使用此选项。sha256_manifest.tsv 排除自身、临时缓存与解释器缓存，输入表另含非空外部响应。初验在验收文档尚未落盘时触发断链断言，补齐后重新校验。

## 未通过与替代路径

- HTTP 成功不保证可用。Shi 表体未取，Europe PMC 补件为错误 XML。需原作者或可信归档给出原表。NCBI 名称检索未命中不能推导序列不存在。多条 UniProt 响应为空，已按条目取回 UniSave。Aet S3/S4 从 PMC 取得。
- Dvorak 直接补件访问超时或失败，改走 PMC 开放存档并对三个 MD5。终端物理边界、单基因祖源仍未确认。TS01 的 BioSample 详情未成功取得，限定到 GWH 组装与文献材料。Svevo 目录拒绝访问，复用已归档投影。Dryad 注释包需可用授权入口。2020 IPK 页面是 Galaxy 入口，仅以具体 ENA XML 核组装。未据下载链接推断已下载整套序列。
- 旧 ENA 查询失败由其他字段组合和 SRA RunInfo 补充。仍缺逐读段分配、同材料转录闭合、近缘独立阴性和独立留出。04D 及 05C 正式配对、树和速率未重拟合。没有因试验结果重定义主集或引入大型任务。
