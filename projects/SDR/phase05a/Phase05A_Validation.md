# Phase 05A 校验回执

2026-12-10，本地基准 `9c2d2dbc600382853e8c0a14dda069d0befa5902`。以下命令从仓库根目录运行，`$py = '.venv/phase02/Scripts/python.exe'`。Phase 04E 用 unittest 发现入口读取历史表，保留原始测试回执文件。

| 检查 | 命令（均通过 `& $py` 执行） | 实测 |
| --- | --- | --- |
| 基础测试 | `-B -X utf8 -m unittest discover -s tests` | 19/19 通过，含 PyHMMER GA 原回归。下载重试的 timeout 提示来自测试夹具。 |
| 03B-2.3 / 03C 回归 | `-B -X utf8 -m unittest discover -s projects/SDR/phase03c -p verify_phase.py -v` | 8/8 通过。 |
| 03B-2.3 / 03C 输出及输入 | `-B -X utf8 projects/SDR/phase03c/verify_phase.py --hash-only` | 22 与 471 个归档输出通过，命令还核查两阶段的登记输入。 |
| 04A–C 测试和归档 | `-B -X utf8 projects/SDR/phase04/test_phase04.py` 和 `-B -X utf8 projects/SDR/phase04/verify.py check` | 10/10 通过，120 项清单逐字节通过。 |
| 04D 回归和归档 | `-B -X utf8 projects/SDR/phase04d/test_phase04d.py --local-evidence` 和 `-B -X utf8 projects/SDR/phase04d/verify.py --local` | 10/10 通过，213 项通过（51 个跟踪历史输入、110 个跟踪交付、52 个 ignored），无换行归一化匹配。 |
| 04E 测试 | `-B -X utf8 -m unittest discover -s projects/SDR/phase04e -p test_genome_transcript_validation.py -v` | 6/7 通过，退出码 1。唯一失败是历史测试固定 HEAD 为 `59cfe281b61d4123e600e577981d92ff711a4f7a`。 |
| 05A 只读对账 | `-B -X utf8 projects/SDR/phase05a/audit_existing.py --raw-sha` | 退出码 0。03B-2 三个数据集、八组序列、完整座/异构体及冻结快照匹配历史哈希。04A/04D 的 16 份原/合并 hits、19,847 条查询×库回执、逐键关系和分组对账通过。04E 的 89 项清单、3 个 SRA 及 6 个 FASTQ 匹配原指纹；2 个索引匹配字节数。Phase 01 的 45 核心及 4 ncRNA 匹配原指纹。 |

Git 独立检查为 `git merge-base --is-ancestor 59cfe28 HEAD`、`git diff --name-only 3b09512 HEAD -- projects/SDR/phase04` 和 `git diff --name-only 59cfe28 HEAD -- projects/SDR/phase04d`。结果依次为祖先通过、无路径差异、仅出现 Phase 04E 记录的 `base.py`、`verify.py`、`transcripts.py`、`test_phase04d.py`、`sha256_manifest.tsv`。Phase 05A 的工作区历史阶段与 HEAD 一致。

Phase 03B-2 的历史总输入清单还登记当时的项目说明，更新后的根目录说明有各自的本轮指纹。其 `AGENTS.md` 原摘要能在 Git `609e118df950a08c29596ec52b8142c723192399` 的同名文件匹配。README 的旧工作区摘要与所查 Git 文档版本的字节/统一换行均未对上，作为历史来源差异登记。此处复核 03B-2 数据集、输出与冻结执行快照，未将旧总输入清单记为本轮全通过。

两张 TSV 均通过 UTF-8、主键唯一、非空字段、列宽和源文件路径检查，分别为 18 个覆盖项与 26 条结论。新文档的仓库相对链接及根目录变更的 `git diff --check` 通过。

## 启动时已有的未跟踪文件

以下文件均位于 `projects/SDR/phase05/`，启动与结束指纹一致。

| 文件 | 字节 | SHA-256 |
| --- | ---: | --- |
| `Candidate_Sequence_Audit.tsv` | 16350 | `b0253722d062ebf359bdff074625b8d883c1133d1739d248686f306fc4a6ab7d` |
| `Catalytic_Residue_Analysis.tsv` | 2995 | `f3fdb87e50b6eb892ee541d6cb2a5b9ad7cd34709e84f4a1f4dfed1ef91280da` |
| `candidate_CDS.fasta` | 14901 | `cce437257a04b4d15c653cea0535dea179a193baf1cd227bdde3eaa578d8937f` |
| `candidate_cDNA.fasta` | 18118 | `05749cab47e8a45b06ebc22079decc96e646db3599a1051ca71470315596aa0e` |
| `candidate_proteins.fasta` | 5180 | `caacc774a3250dfb09fc75ee95b7ab520fc6646072e7077a4f48f92b72d17801` |

## 本阶段清单的核验

新清单包括本轮根目录文档、本阶段交付和支持结论的关键证据快照，使用项目根目录相对路径。清单自身不递归登记，原始压缩数据及大体积运行缓存各自沿用来源清单。若干输入的 Git 检出可改变文本换行，本清单记录审计时的本地原字节。

```powershell
Import-Csv projects/SDR/phase05a/sha256_manifest.tsv -Delimiter "`t" | ForEach-Object {
    $item = Get-Item -LiteralPath $_.path -ErrorAction Stop
    if ($item.Length -ne [int64]$_.bytes -or
        (Get-FileHash -LiteralPath $_.path -Algorithm SHA256 -ErrorAction Stop).Hash -ne $_.sha256) {
        throw "文件大小或 SHA-256 不匹配 $($_.path)"
    }
}
```
