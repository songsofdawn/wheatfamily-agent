# Phase 01 交接

当前状态 **COMPLETE**，已校验 45 个核心文件。

项目根目录下的 `database/metadata/genome_catalog.json` 记录相对路径、版本和 QC 状态。
下阶段应仅将目录中处于 `READY` 状态的物种作为已通过本阶段验收的输入。

可用物种和具体路径见目录文件。缺少文件、失败原因与待核对差异分别见下载状态和跨文件一致性表。


恢复命令 `python scripts/phase01.py resume`。
