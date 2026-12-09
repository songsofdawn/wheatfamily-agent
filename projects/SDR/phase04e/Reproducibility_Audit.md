# Phase 04E 提交后可复现性审计

**状态：PASS**。原版在第 15 次提交失败，工作区补丁通过了仓库模式、本地证据模式和受保护路径拒绝测试。测试记录中的 PASS 表示实际退出码和错误原因符合预期，原版失败记录的退出码仍为 1。[测试结果](test_results.tsv)

## 提交与保护范围

| 提交 | 完整 SHA | 父提交 | 提交时间（UTC+08:00） |
|---|---|---|---|
| 14，Phase 04 历史基准 | `3b0951265c616473ee60e53030d5c565a32cdf6d` | `6ef870b2bc97830c97b554bef9b2380be58b0b49` | 2026-12-10 00:47:31 |
| 15，Phase 04D 审计基准 | `59cfe281b61d4123e600e577981d92ff711a4f7a` | `3b0951265c616473ee60e53030d5c565a32cdf6d` | 2026-12-10 01:42:46 |

第 15 次提交增加了 111 个文件。第 14 次提交中 `projects/SDR/phase04/` 的 93 个 Git 路径与第 15 次提交一致。修复继续以第 14 次提交为 BASE，检查 BASE 是否为 HEAD 的祖先，并分别检查 BASE→HEAD、HEAD→暂存区、暂存区→工作区的历史路径。三种比较均使用第 14 次提交下已跟踪的路径集合。归档 `baseline.json` 保留原始记录，校验其 BASE 和父提交的来源。[历史基准记录](../phase04d/baseline.json)

## 实测与修复

- 在第 15 次提交的独立检出恢复清单所需的原始字节和本地证据后，原 `verify.py --check` 在历史 HEAD 判断退出，原测试运行 10 项且仅 `test_baseline_files_are_preserved` 失败。干净 LF 检出还分别复现了 YAML 换行哈希差异和导入 `ahocorasick` 失败。
- 仓库模式核验 161 个已跟踪文件，包括 51 个历史输入和 110 个 Phase 04D 交付文件。52 个 ignored 条目由 22 个历史运行输入和 30 个 Phase 04D 中间产物或下载件组成。仓库模式报告跳过的条目数，本地模式对这些文件按原始字节核验。本机完整模式通过 213 个文件的大小和 SHA-256 校验。
- 已跟踪且 Git 索引标记为纯 LF 的文本，原字节校验失配时只尝试 LF/CRLF 转换。转换结果仍须同时匹配历史大小和 SHA-256。GA 回执测试继续校验原始退出码和 stdout 哈希。RNA 前缀的本地字节测试可通过 `--local-evidence` 启用，普通单元测试保留对已提交证据表和剪接坐标的检查。
- 补丁覆盖在两个独立的第 15 次提交检出上，分别确认了 Git 工作区的 LF 和 CRLF，仓库模式和 10 项测试均通过。干净检出的本地模式明确报告缺失的 ignored 输入。临时检出里的未暂存修改、暂存后以工作区原字节掩盖的修改、缺少 BASE 祖先的 HEAD 均被拒绝。原 PyHMMER GA 回归也在独立进程中重新运行并通过。[复现实验脚本](audit_repro.py) · [逐项结果](test_results.tsv)

## 运行

从仓库根目录执行。测试使用已有的 Biopython 和 pypdf。校验器使用已取回的 Git 历史，完整本地模式还依赖清单所列本地输入。

```powershell
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase04d/verify.py --repository
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase04d/test_phase04d.py
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase04d/verify.py --local
.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase04d/test_phase04d.py --local-evidence
```

`--check` 是完整本地模式的兼容入口。无参数入口用于重新生成清单。本次修改在 `base.py`、`verify.py`、`transcripts.py` 和 `test_phase04d.py`，仅更新这四行文件的 Phase 04D 清单哈希。第 15 次提交保留在原 HEAD，独立检出仅用于验证工作区补丁。仓库模式的范围是提交中可见的历史和交付物，完整本地模式的范围是 Phase 04D 清单所列证据。[Phase 04D 清单](../phase04d/sha256_manifest.tsv)
