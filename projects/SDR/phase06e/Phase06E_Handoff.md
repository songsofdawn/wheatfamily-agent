# Phase 06E 交接

当前停止在负责人审查点。建议批准六图、两项贡献的重构方案。没有自动开始 06F、改写旧论文、提交或推送。

1. 先看[报告](Phase06E_Report.md)、[科研裁定](Final_Project_State.md)和[验收](Validation_Report.md)。重点审 Q20–26 的块权重与保留假说、Q27–31 的反事实和 RNA 降级。
2. [历史对照](Historical_Claim_Reconciliation.tsv)以 05E-3B 的稿件 1 基行定位。E 编号为旧记录，L 编号为重点原句，NEW 为新增层。A-C 是旧归档专题，不能当作旧正文。REMOVE 针对 L181 首句。06C-J2 是旧稿之后发生的修订。
3. [图源](Figure_Source_Mapping.tsv)中 02 指 05E-2，3B 指 05E-3B。C/D 分别为 06C、06D，CS 是 06C-S 的表。S2 合册的四张分图分开编号。所有 TSV 内路径相对仓库根目录，多个路径用分号分隔。正文词句按主张表的允许范围重新起草。
4. 旧 05A 交接有两份历史指纹，按版本核对，不能重新封存旧清单。非 Git 缓存中的长穗蛋白组和原始压缩数据在本机复核。仅当完整本地缓存存在时做全量保护重验。常规交付校验从仓库根运行下列只读命令。

~~~powershell
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06e/scripts/release.py verify
~~~

06F 的写作、图件和作者确认顺序见[执行计划](Phase06F_Execution_Plan.md)。作者、单位、投稿期刊、利益披露及数据发布范围仍待确认。
