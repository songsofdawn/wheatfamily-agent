# Phase 02C 交接

**PARTIAL，继续使用暂定规程 v0.3。**

主结果

- [方法审计](Phase02C_Audit_Report.md)记录 A–F 及旧方法的基因座结果和分母。历史差异可回查到所有相关转录本。
- [独立验证](Phase02C_Validation_Report.md)和[全指标](../benchmark/panel_metrics.tsv)记录严格组 10/10 阳性获准、0/8 阴性误纳入及置信区间。
- [HMM 审计](HMM_Calibration_Report.md)保留原 HMM、重建候选的分数及阈值比较。探索性模型没有进入暂定规程。
- [历史病例](Historical_Member_Audit.md)登记 28 例，另有 156 条葡萄历史记录定位到有可用蛋白的 v1 单座候选。历史原序列仍需验证。
- [大麦迁移](External_Grass_Transfer.md)复核 109 个选定位点。训练参考有大麦蛋白且近邻广泛，结果定位为外部迁移测试。

工作从项目根目录运行。保留已验收的本地 Phase 01 数据及 Phase 02、02B 完整运行目录。复现依赖已有 Windows Phase 02 虚拟环境，新增参考来源已存档。

```powershell
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase02c/scripts/run.py
```

单独从已保存异构体表执行规程判定

```powershell
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase02c/scripts/review.py
```

原阶段与本阶段测试、1188 个历史输入完整性核对、命令、软件版本和结果 SHA-256 见[运行清单](../run_manifest.json)。[字段说明](TSV_Data_Dictionary.md)包含各 TSV 的主键和分母。

冻结前需要扩大去泄漏的独立阳性、困难阴性和主要家族样本，核查大麦多座映射及水稻短模型的转录支持。原始家族 HMM 未归档可取得，尤其 SDR93E 有实验身份锚点但种子不足。继续保持原注释和分类证据，等待新的独立数据后再验证阈值或亚家族模型。
