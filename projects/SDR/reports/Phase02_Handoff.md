# Phase 02 交接

状态 **PARTIAL**。范围为植物 SDR 参考资料和拟南芥、水稻方法基准。阶段结果见 [Phase02_SDR_Reference_Report.md](Phase02_SDR_Reference_Report.md)，规则见 [SDR_Identification_Protocol.md](SDR_Identification_Protocol.md)。

- 基因组与 ID 映射入口为项目根目录的 `database/metadata/genome_catalog.json` 和物种的 `processed/gene_transcript_protein.tsv`。
- 模型和证据位于 `projects/SDR/reference`。基准快照、输入校验、逐域及逐 HSP 记录由 `benchmark/At/latest.json` 和 `benchmark/Os/latest.json` 指向。
- 当前运行仅用于方法复核。正式鉴定前补原始类型模型或独立验证替代模型，扩充阳性和阴性，检查未归类家族及历史基因模型，并重新执行双物种基准。

```powershell
python scripts/phase02.py check --network
python scripts/phase02.py literature
python scripts/phase02.py reference
python scripts/phase02.py benchmark --species At
python scripts/phase02.py benchmark --species Os
python scripts/phase02.py validate
python scripts/phase02.py report
```
