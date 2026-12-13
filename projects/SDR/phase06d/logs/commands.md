# Phase 06D 命令与复核

2026-12-13，仓库根目录，PowerShell。启动时核对 git rev-parse HEAD、git ls-remote origin refs/heads/main、git status --short --branch。两阶段协议指纹在主分析前登记。初次试算的错误处理和失败记录见[更正日志](corrections.md)。试算及正式分析累计运行时间见 spatial.txt。命令按依赖顺序列出，独立任务实际存在并行。

## 只读验收

```powershell
$v = ".venv/phase02/Scripts/python.exe"
$p = "projects/SDR/phase06d"
& $v -B -X utf8 $p/scripts/validate.py
```

默认重读两个阶段的输入和可交付输出，核对历史指纹需要本机已验收的原始文件和缓存。传入 phase06d 或 phase06c_s 可单独核对。清单路径相对仓库根目录。忽略的树检查点和临时目录无需归档。网络原始响应的 URL、状态、接收长度、接收上限与摘要见本目录 JSON，失败响应不当作证据。

## 计算过程

完整重跑应另用隔离副本，保留协议、配置、历史输入及精确的网络快照，建立空的 cache、data、logs、trees、figures、validation 目录。已有树文件会跳过推断。用存档响应复算时跳过联网脚本。以下列出原始抓取和计算的等价命令，联网结果可能变动。

```powershell
$v = ".venv/phase02/Scripts/python.exe"
$p = "projects/SDR/phase06d"
& $v -B -X utf8 $p/scripts/gaps.py
& $v -B -X utf8 $p/scripts/opportunity.py
& $v -B -X utf8 $p/scripts/spatial.py
& $v -B -X utf8 $p/scripts/spatial.py --main
& $v -B -X utf8 $p/scripts/pack_draws.py
& $v -B -X utf8 $p/scripts/blocks.py
& $v -B -X utf8 $p/scripts/trees.py
python -B -X utf8 $p/scripts/external.py
& $v -B -X utf8 $p/scripts/holdout.py
python -B -X utf8 $p/scripts/jagger.py
python -B -X utf8 $p/scripts/papers.py
python -B -X utf8 $p/scripts/jag_files.py
python -B -X utf8 $p/scripts/legacy.py
& $v -B -X utf8 $p/scripts/jag_map.py
& $v -B -X utf8 $p/scripts/validation_material.py
& $v -B -X utf8 $p/scripts/old_ids.py
python -B -X utf8 $p/scripts/checkpapers.py
& $v -B -X utf8 $p/scripts/expanded.py
& $v -B -X utf8 $p/scripts/reconcile.py
& $v -B -X utf8 $p/scripts/order.py
& $v -B -X utf8 $p/scripts/extra.py
& $v -B -X utf8 $p/scripts/iso_check.py
& $v -B -X utf8 $p/scripts/coverage_check.py
& $v -B -X utf8 $p/scripts/plots.py
```

gaps 和 opportunity 各用 4 个进程。初次 199 次试算不写正式检验。以 60611429、情景、模型和家族拼合后的 SHA-256 前 12 位十六进制派生 NumPy 种子。分批最多 3000 次。main_draws.npz 的键为家族、模型、统计量连续拼写，例如 SDR114CA2、SDR114CBpartner。值为 99999 个逐次计数。同一家族各 A 群共用相同配置。模型 B 另抽样。

MAFFT 自动策略，2 线程。IQ-TREE 的命令和运行输出保留在各树名的 iqlog，主树用 1000 次 UFBoot，三个诊断窗口只用快速拓扑。BLAST 使用表格格式，E 值上限 1e-8，关闭 SEG，保留至多 10000 个目标，3 线程。具体比对字段、模型路径和版本参见脚本、输入清单和运行清单。图件源表及绘图程序共同定义图中数据。字形依赖 Windows 微软雅黑。计时和 PDF 创建时间不是复算不变量。

## 生成清单

报告和脚本完成后执行。只读复核不执行本节。

```powershell
& $v -B -X utf8 $p/scripts/inputs.py phase06d
& $v -B -X utf8 $p/scripts/inputs.py phase06c_s
& $v -B -X utf8 $p/scripts/validate.py --seal
```

inputs 对 06A 和 06C 两组输入与输出清单逐个核对，重复路径只计算一次。验证脚本固定三个协议或配置摘要，核对当前分析基线后登记新目录的交付文件，随后复读。清单自身不作自引用。
