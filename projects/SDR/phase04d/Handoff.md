# Phase 04D｜复现交接

从仓库根运行。脚本使用第 14 次提交的 Phase 04A–C 文件与对应本地运行数据。Phase 04 文件和基因组原始文件只读。新增 DIAMOND、GenomeThreader、HISAT2 数据及分析结果统一写在本目录。大体积临时文件保存在本目录的 `runs/`。

```powershell
$phase04dPython = '.venv/phase02/Scripts/python.exe'
& $phase04dPython -B -X utf8 projects/SDR/phase04d/methods.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/gaps.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/gap_comparisons.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/verify_windows.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/duplication.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/calibration.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/transcripts.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/transcript_start.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/phase05.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/figures.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/test_phase04d.py
& $phase04dPython -B -X utf8 projects/SDR/phase04d/verify.py --check
```

在 `runs/gth/` 中保留 GenomeThreader 1.7.3 Windows 二进制和发行包，在 `runs/hisat/` 中保留 HISAT2 2.1.0 Windows 构建及发行包。后者由 HISAT2 官网链接的 Windows 单独构建提供。RNA 模式匹配依赖本目录 `runs/deps/` 中的 `pyahocorasick==2.2.0`。其余软件沿用 Phase 04 环境。[GenomeThreader](https://genomethreader.org/download.html) · [HISAT2 下载页](https://daehwankimlab.github.io/hisat2/download/)

`rna_sources.py` 用于恢复公开样本来源和续传下载。部分服务器在计划字节数之前关闭连接，所以本次实际压缩前缀长度因样本而异。精确重放应使用 `rna_input_sources.tsv` 中的记录大小和本地前缀 SHA-256；重新采样会产生新的运行，结果和哈希须重新生成。旧 RNA mate 1 归档来源于 Phase 04C。原始命中较大的重复计算通过第 14 次提交和 `01_methods/diamond_cap_by_database.tsv` 重放到 `runs/diamond/`。

`verify.py --check` 按已有清单核验大小和 SHA-256。只有发布新一批结果时才使用无参数模式更新清单。本次以测试输出和 SHA-256 校验为验收，科研状态详见总报告。
