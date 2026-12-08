# Phase 02B 交接

状态 **PARTIAL**。工作区参考、模型和实验记录都在本目录。正式全蛋白组测试采用 Release 63 的 At 和 Os。外部测试仅使用经过同源组隔离的少量实验对照序列。

- [阶段报告](Phase02B_Reference_Expansion_Report.md)、[鉴定规程](SDR_Identification_Protocol.md)。
- [家族覆盖](../reference/hmm_family_coverage.tsv)、[原基准逐成员审计](../benchmark/Phase02B_Missed_Member_Audit.tsv)。
- [方法比较](../benchmark/phase02b_method_comparison.tsv)、[独立验证](../benchmark/independent_validation.tsv)、[争议成员](../benchmark/ambiguous_members.tsv)。
- 优先补齐原始模型或独立证据，复核截短/融合及多位点映射，扩充未参与调参的实验阳性和困难阴性。当前使用试验规则，不生成冻结文件。

从项目根目录使用 Phase 02 的 Windows 独立环境。按顺序对 scripts/phase02b.py 运行 reference、audit、structures、benchmark、report 和 validate。归档校验、独立面板和运行证据由 run_manifest.json 对应。正式麦族全蛋白组鉴定需要后续阶段的明确验收。
