# Phase 06C-S 验收

限定任务交付 COMPLETE。原因 UNRESOLVED，同版 DNA 双方法提取及非 SDR 独立对照 BLOCKED。转录本仍为 TRANSCRIPT_UNRESOLVED。

- [逐座表](Offset_Pattern_Recheck.tsv)与 06C 逐基因核对，36 座判定一致。87 条模型按原始标识核对。448 个分段中 401 个在旧窗口唯一匹配，按座和坐标去重后为 239 种。左端及去重判定均为 29/5/2。右端诊断为 32/2/2。
- 发布 CDS 与蛋白的翻译、相位、996 个点对应的终止三联体已在重算时核对。4 个包 MD5 匹配。仅检查发布文件之间的一致性。87 条模型和 16 类预定控制层中均明确记录未进行基因组重提取。
- 8 个 run 的 10 个缓存前缀共 2849511 个读端。按读段和位置回查第一连接的两个起点，第二连接的 2A 竞争记录仍在[逐段表](data/RNA_segments.tsv)。无首 83 nt 和全长证据。
- 六次访问限制已达到，未下载整套组装。专用复核 CPU 计时见[重算](logs/recheck.txt)和[转录](logs/rna.txt)，新增目录小于 2 GB。到达停止条件后未继续尝试取序列，也未联系原作者。

[主报告](Phase06CS_Report.md) · [命令](logs/commands.md) · [输入](input_manifest.tsv) · [共用验收脚本](../phase06d/scripts/validate.py)

本阶段单独登记 validation/checks.tsv、run_manifest.json、sha256_manifest.tsv。技术验收确认复算记录和未决状态均可追溯。不能据此判定具体软件错误、修复序列或推断整个新版基因组异常。
