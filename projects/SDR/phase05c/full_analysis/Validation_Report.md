# Phase 05C-2 验收与复现

本地 HEAD 与远端 main 均为 130dde651412cef44bc11e0190878c003ba927b0，历史跟踪文件差异为零。核对已验收的直接上游指纹和 05C-1 复用场景。301 个实际 E 模型按官方文件哈希及先导流程一次提取。65 项实际输入、参数、结果文件、原始日志及工具签名均已登记。保留唯一原始结果和失败证据，PAML 工作目录中可从正式输出重建的辅助矩阵作为本地中间文件管理。

验收覆盖 2053 个模型合格候选、2053 个配对 QC 回执、4851 个方法级结果、3939 条来源记录及 478 个焦点匹配密码子。5 组图均有 320 dpi PNG、矢量 SVG 和源数据。正式率与候选关系资格分别核验，程序异常及不合格记录保留。

复现命令（仓库根目录）。按正式配对章使用 8 个并行任务；每个 MAFFT 比对单线程。重复执行正式计算会按内容指纹续用独立场景。PAML 来自先导已验证的官方安装。原始运行命令和控制文件随场景保存，先导复用路径保留来源。

```powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/formal_compute.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/copy_evidence.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/summarize_rates.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/plot_formal.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/phase05d_inputs.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/write_formal_reports.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/full_analysis/validate_formal.py seal
```

[输入](input_manifest.tsv) · [运行](run_manifest.json) · [SHA-256](sha256_manifest.tsv) · [总报告](Phase05C_Final_Report.md)
