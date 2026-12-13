# 复算记录

仓库根目录执行。先核对 protocol.sha256。系统 Python 执行 python -B projects/SDR/phase06c_s/scripts/access.py。限六次请求，每项最多 500000 字节，失败详见同名 JSON。其余输入复用历史只读缓存。

```powershell
$v = ".venv/phase02/Scripts/python.exe"
$z = "projects/SDR/phase06c_s"
& $v -B -X utf8 $z/scripts/recheck.py
& $v -B -X utf8 $z/scripts/rna_follow.py
```

复用同轮 06D scripts/base.py 读表函数与 06C 缓存 pyahocorasick 2.3.1。两项专用计算 CPU 计时见 recheck.txt 与 rna.txt，共约 18.2 核秒，不含解释器启动、网络和公共校验。接收上限和磁盘占用均在预算内，未执行全基因组提取。
从仓库根目录运行 & $v -B -X utf8 projects/SDR/phase06d/scripts/validate.py phase06c_s 进行只读验收。建档步骤及版本记录见同轮 06D 的 logs/commands.md 和本目录 run_manifest.json。
