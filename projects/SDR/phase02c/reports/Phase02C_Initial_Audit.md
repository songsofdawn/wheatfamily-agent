# Phase 02C 初始只读审计

启动时 Git 在 `main`，工作区干净。先读根目录说明、三期交接、结果树及测试入口。

```text
baec1e9 优化sdr鉴定方法-phase02-b
609e118 sdr基准测试
0049023 完善项目 README 和 Phase 01 操作说明
8042bb8 初始化 WheatFamily-Agent 项目
```

已找到指定的 Phase 02B 方法汇总、历史记录、异构体证据、28 例审计、对照、争议表、模型覆盖、参考元数据及规程。Phase 02 的 At/Os 快照保存独立的 BLASTP 和家族 HMM 判定。Phase 02B 还保留序列、训练种子、模型、局部树和基因组比对中间件。

- Phase / 来源 01 · present · 72 个文件
- Phase / 来源 02 · present · 582 个文件
- Phase / 来源 02B · present · 498 个文件
- Phase / 来源 code · present · 33 个文件
- Phase / 来源 project · present · 3 个文件

清单中的文件均存在，已登记可匹配的历史校验值。

Windows 本地 Phase 02 虚拟环境实测 Python 3.13.13、Biopython 1.88、PyHMMER 0.12.3、PyYAML 6.0.4、BLAST+ 2.17.0+ 和 MAFFT 7.526。PATH 及已检查的 Phase 02 / wheattoolkit 目录未找到 IQ-TREE 或独立 hmmsearch；使用 PyHMMER 进行模型搜索。WSL 无已安装发行版。

[输入清单](../input_manifest.tsv)记录项目相对路径、字节数、实际 SHA-256、来源和已有期次的校验值。原始历史 HMM 和未恢复参考的限制见 Phase 02B 来源检索记录。
