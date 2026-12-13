# 执行记录

2026-12-13，仓库根目录 PowerShell。启动时 git status --short --branch 仅有 main...origin/main，git rev-parse HEAD origin/main 和 git ls-remote origin refs/heads/main 均为 f7bc0166a4b5d030da305a7da8cd23cca063c8f3，git diff --exit-code HEAD --stat 无差异。原始输入只读。终检同一远端，仅新增 phase06e。

~~~powershell
$p = '.venv/phase02/Scripts/python.exe'
$d = 'projects/SDR/phase06e/scripts'
& $p -B -X utf8 "$d/history.py"
& $p -B -X utf8 "$d/protect.py"
& "$d/preview.ps1"
& $p -B -X utf8 "$d/check.py"
& $p -B -X utf8 "$d/integrate.py"
& $p -B -X utf8 "$d/plan.py"
& $p -B -X utf8 "$d/release.py" seal
& $p -B -X utf8 "$d/release.py" verify
~~~

历史查证另用 git log -1 -p -- projects/SDR/phase05a/Phase05A_Handoff.md。报告与手工决策用 UTF-8，脚本仅生成结构化表、日志及封存记录，不能从计数机械推导科学等级。preview.ps1 使用 pdftoppm 和 .NET 生成临时审阅索引，查阅后移除 tmp/pdfs 下六个临时 PNG，不入清单。历史图片不改动。

初次排查系统 Python 缺 Bio 与 fitz，实际使用现有 phase02 环境及 Poppler。缩略图首版高度取整导致预览交叠，改双精度后重新渲染检查。旧审稿 N01 的结果为“通过，旧表映射未决”，首次统一等值检查拒绝，通过逐条明确 N01 特例恢复，未将未决标成解决。
