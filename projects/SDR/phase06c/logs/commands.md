# 运行与复核记录

2026-12-13，Asia/Shanghai。仓库根目录执行。初始 main 对应 origin/main，工作区干净。检查 git rev-parse HEAD、git rev-parse origin/main、git ls-remote origin refs/heads/main、git status --short --branch。读取 PROJECT_CONTEXT.md、AGENTS.md 和 06A 交接材料。06A 原校验脚本验证 124 项输出和 1138 项输入。先固定 Protocol.md，再取新数据。以下为按依赖排序的实际命令汇总，联网与计算有重叠。

```powershell
$p = "projects/SDR/phase06c"
$v = ".venv/phase02/Scripts/python.exe"
& $v -B -X utf8 projects/SDR/phase06a/scripts/validate.py
& $v -m pip install --target "$p/cache/packages" pyahocorasick==2.3.1
& $v -B -X utf8 $p/scripts/windows.py
& $v -B -X utf8 $p/scripts/registry.py
& $p/scripts/align.ps1 main
& $p/scripts/align.ps1 extra
& $v -B -X utf8 $p/scripts/orfs.py
& $v -B -X utf8 $p/scripts/replay.py --search
& $v -B -X utf8 $p/scripts/assembly.py
& $v -B -X utf8 $p/scripts/offsets.py
& $v -B -X utf8 $p/scripts/check_offsets.py
& $v -B -X utf8 $p/scripts/rna.py
& $v -B -X utf8 $p/scripts/competitors.py
& $v -B -X utf8 $p/scripts/transcripts.py
& $v -B -X utf8 $p/scripts/architecture.py
& $v -B -X utf8 $p/scripts/synthesize.py
& $v -B -X utf8 $p/scripts/figures.py
& $v -B -X utf8 $p/scripts/inputs06.py
& $v -B -X utf8 $p/scripts/validate.py --seal
& $v -B -X utf8 $p/scripts/validate.py
```

网络取证使用系统 Python，依次调用 python -B $p/scripts/ 下的 fetch.py、regions.py、samples.py、more.py、target.py、expand.py、sources.py、workflow.py、novelty.py。先取 8 MiB R1 前缀，再根据初筛阳性有选择地补 R1、R2 到最多各 30 MiB。总计收到约 370 MiB 测序相关响应，含无效响应。具体 URL、范围、时间和失败按 [访问表](../resources/access.tsv) 与本目录同名 JSON。重算优先用缓存；重新联网可能改变响应，须用新目录保存并先核对指纹。原始 BLAST 命令见 [参数](../resources/blast_commands.json)。本地数据、网络响应、软件包和搜索中间库留在忽略目录，不进入版本控制。

## 失败与修正

- 第一次按旧链强制核对新 GTF 触发 AssertionError。改为保留原始方向，发现 TRIDC1AG002140 和 TRIDC3AG001530 两座方向改变，未强行反转成阳性。五条蛋白长度差一个末端终止符，保存直接与规范化两套比较。
- DRR842312、315、317 元数据缺 FASTQ 链接。SRR11514762 原始访问失败。DRR842310 续传失败，DRR842311 配对端收到 780 字节 HTML，DRR842316 配对端、SRR31746182 续传失败。SRR31746182 配对端连接中断，保留已收到的 gzip 前缀内完整 FASTQ 记录。每端独立计数，未将缺失配对补作零表达。原始区间数据不是完整归档，不能验证整库 MD5。
- DRR 和 SRR 编号对应真实样本，使用同一编号合并双端和重复局部命中。data/read_hits.tsv 中一个读端可有多个候选起点。data/contiguous.tsv 进一步检查连续 Q20 匹配，data/transcript_summary.tsv 给出最终汇总。
- NGDC 区域请求、下载目录探测与 WheatOmics 访问未返回可用目标序列。仅以实际取得的 WEW_NT 文件做投影与导出检查。Dryad 401 与 UCSC 404 后改用 NCBI 局部序列。HTTP 200 或 206 本身不作为成功判据。
- F1–F5 由 matplotlib 直接绘制，复查 PNG 缩略图并调整相对坐标刻度。报告中的 1 基闭区间为基因组坐标，脚本原始比对及读段位置为 0 基半开区间。SHA-256 清单不递归包含自身。
首次封存的链接检查先于清单生成，因缺 validation/checks.tsv 中止。封存时延后这两份自引用索引的链接检查，随后在只读校验中检查全部链接。
