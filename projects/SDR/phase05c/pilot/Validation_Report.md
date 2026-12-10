# Phase 05C-1 验收与复现

05C-1A、05C-1B 和 05C-1C 均通过验收。实际运行 11 项测试，覆盖冻结队列、版本差异、27 对专项、名单冻结、核对回译、过滤门槛、同义与非同义测试、完全相同 CDS、移码/内部终止、低 dS 和饱和。合成运行保存于 synthetic 目录，仅用于测试。

本地及远端核验为 841b60782436e04251279076e69dc25051db9d4f，受保护跟踪文件差异为零。复核 946 个历史路径的 947 项指纹，包含 Phase 01 原始输入和阶段归档。登记 71 项实际输入并按字节封存输出。3 组图保存 SVG、320 dpi PNG 和逐图数据。实际估算与参数写入场景目录，程序输出、日志、初值和运行状态保留。

PAML 4.10.10 部署在本目录 tools 下。安装和重建可在仓库根目录执行，使用官方归档和发布方指纹。MAFFT 使用项目已有版本。部署收据、二进制指纹和软件版本见运行清单。

```powershell
& ./projects/SDR/phase05c/pilot/install_tools.ps1
& ./.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/pipeline.py compute
& ./.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/pipeline.py verify
```

本轮逐步复现命令如下。完整执行回执见运行日志。

```text
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/protect.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/integrate_pairs.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/codon_alignment.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/estimate_rates.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/prepare_handoff.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/plot_pilot.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/write_reports.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/test_pilot.py
```

[输入清单](input_manifest.tsv) · [运行清单](run_manifest.json) · [历史指纹](historical_protection.tsv) · [交付 SHA-256](sha256_manifest.tsv) · [执行日志](run.log)
