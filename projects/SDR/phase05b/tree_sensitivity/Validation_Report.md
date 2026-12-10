# 05B-4 验收与复现

两分支均为 COMPLETE。4 个只读归档场景和 10 个新建树场景通过叶集合、序列 SHA-256、固定模型、支持度参数及拓扑对账。两套掩蔽比对已使用逐列映射重建并复核。

历史基准为 d71602ded4032b9f49efef71d8a3db7117632a8d，与核验时远端 main 相同。Git 对受跟踪历史文件的差异为 0。逐字节复核了 680 个受保护路径，共 681 项历史指纹，含 49 个 Phase 01 官方压缩文件。Phase 05A 交接的旧指纹和 05B-1 修订版分别用既有 Git 对象和当前工作区验证。详见[历史保护](../sensitivity/historical_protection.tsv)。

本目录复核 51 个输入及 3 组正式图，PNG 超过 300 dpi。每图均有 SVG、图数据和双语说明。实际新旧测试通过 5 项。逐版本和参数见[运行清单](run_manifest.json)，测试回执见[运行日志](run.log)，输入及结果见[输入指纹](input_manifest.tsv)和[交付指纹](sha256_manifest.tsv)。

在仓库根目录执行以下实测命令。树场景的 MAFFT、IQ-TREE 命令随各场景 plan.json 与原生日志归档。

```powershell
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05b/tree_sensitivity/run_trees.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05b/tree_sensitivity/analyze_trees.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05b/tree_sensitivity/publish.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05b/tree_sensitivity/test_tree_sensitivity.py
```
