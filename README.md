# WheatFamily-Agent

WheatFamily-Agent 为植物基因家族比较基因组学建立可复核的计算流程，以 SDR 为首个试点。Phase 01 将 **7 种麦族植物、拟南芥和水稻**的参考组装与配套注释放入统一目录，记录来源、版本和校验结果，并生成供下游读取的基因组目录与 ID 映射。

Phase 01 为 **COMPLETE**，覆盖环境检查、官方数据发现、下载与续传、单文件校验、跨文件质控和目录构建。新任务先读 [项目上下文](PROJECT_CONTEXT.md) 与 [项目约定](AGENTS.md)。

## Phase 02 植物 SDR

当前为 **PARTIAL**。Phase 02 已建立历史清单、实验与阴性对照、Pfam 模型及按物种留出重建的探索性家族模型。v0.3 已冻结为后续计算口径，科研验证仍为暂定。正式开发基准使用本地 Release 63 的 At 和 Os。[v0.3 规程](projects/SDR/phase02c/reports/SDR_Identification_Protocol_v0.3.md)

- [结果与差异](projects/SDR/reports/Phase02_SDR_Reference_Report.md)
- [环境与复现](workflows/sdr_reference/README.md)
- [鉴定规程](projects/SDR/reports/SDR_Identification_Protocol.md)
- [阶段交接](projects/SDR/reports/Phase02_Handoff.md)

## Phase 03 七种麦族材料的 SDR 名录与系统发育

全异构体筛查与基因座整合已交付，科研验证为 **PARTIAL**。5,291 个候选座中 2,547 个暂定接纳，包含 316 个冻结严格座。严格集由 SDR114C、SDR117E、SDR119C、SDR368C 构成。03C 已完成 15 个可计算的系统发育场景，SDR460A 严格树因队列为空不可估计。[03B-2 报告](projects/SDR/phase03b2/reports/Phase03B2_Report.md) · [03C 报告](projects/SDR/phase03c/Phase03C_Report.md)

## Phase 04A–04E 局部共线、复制与专项证据

| 阶段 | 科研状态 | 进度 |
| --- | --- | --- |
| 04A | PARTIAL | 历史四家族双侧共线 2,459 对、严格正交候选 353 对、暂定 537 对；保留复制及缺位审核。[04A 报告](projects/SDR/phase04/04A/Report.md) |
| 04B | PARTIAL | SDR460A 审计 122 个暂定座，冻结严格 0。[04B 报告](projects/SDR/phase04/04B/Report.md) |
| 04C | PARTIAL | 扩展参考支持边界队列的 SDR73C 侧序列归属，局部剪接与完整异构体验证继续分层。[04C 报告](projects/SDR/phase04/04C/Report.md) |
| 04D | PARTIAL | DIAMOND 补跑审计后对应计数为 2,487、350、533，另外完成缺注释窗口、片段关系、模型和 RNA 复核。[04D 报告](projects/SDR/phase04d/Phase04D_Report.md) |
| 04E | PARTIAL | 核实 G04/G05 独立注释，G04/G07 有局部 RNA 支持；推进 4A／7A 和 SDR460A 架构偏差验证。断点、全长转录和预测功能仍有缺口。[04E 交接](projects/SDR/phase04e/Handoff.md) |

## Phase 05 论文路线

**05A 状态整合与规划已完成，项目科研状态为 PARTIAL。** 论文比较四个核心家族的组成、染色体与亚基因组分布、复制与进化分化。配对主结果使用 04D 重放，04A 用于敏感性对照。SDR460A、SDR73C／SDR7C 与 G04/G05/G07 作为独立专项证据。项目为纯计算研究。[状态审计](projects/SDR/phase05a/Phase05A_Project_State.md) · [详细路线](projects/SDR/phase05a/Phase05_Roadmap.md)

- **05B** 核对基因结构、蛋白基序与染色体分布。
- **05C** 比较复制、同源保留及质量合格的 Ks 和 Ka/Ks。
- **05D** 核查公开输入后分析组织表达、启动子、GO/KEGG 和功能分化。
- **05E** 整理论文图表、正文和可追溯补充材料。

## 数据库操作目录

- [数据来源与物种](#数据来源与物种)
- [环境准备](#环境准备)
- [快速开始](#快速开始)
- [命令参考](#命令参考)
- [质量控制与验收](#质量控制与验收)
- [目录与产物](#目录与产物)
- [迁移和复用](#迁移和复用)
- [常见问题](#常见问题)

## 数据来源与物种

核心文件锁定为 **Ensembl Plants Release 63**。同一物种的核心文件使用同一参考组装和注释来源。组装号、Ensembl 物种目录名与预期主要染色体定义在 [config/species.yaml](config/species.yaml)，注释版本和逐文件下载地址见 [genome_manifest.tsv](database/metadata/genome_manifest.tsv)。[Ensembl Plants 官方归档](https://jun2026-plants.ensembl.org/info/data/ftp/index.html)

| 缩写 | 物种 | 材料 | Ensembl 组装名 | 组装号 |
|---|---|---|---|---|
| `At` | 拟南芥 · *Arabidopsis thaliana* | Col-0 | `TAIR10` | `GCA_000001735.1` |
| `Ta` | 普通小麦 · *Triticum aestivum* | Chinese Spring | `IWGSC_RefSeq_v2.1` | `GCA_018294505.1` |
| `Td` | 硬粒小麦 · *Triticum turgidum* subsp. *durum* | Svevo | `svevo` | `GCA_900231445.1` |
| `Tdic` | 野生二粒小麦 · *Triticum dicoccoides* | Zavitan | `WEWSeq v.1.0` | `GCA_002162155.1` |
| `Tu` | 乌拉尔图小麦 · *Triticum urartu* | G1812 | `Tu2.0` | `GCA_003073215.1` |
| `Aet` | 粗山羊草 · *Aegilops tauschii* | AL8/78 | `Aet v4.0` | `GCA_002575655.1` |
| `Hv` | 大麦 · *Hordeum vulgare* | Morex | `MorexV3_pseudomolecules_assembly` | `GCA_904849725.1` |
| `Sc` | 黑麦 · *Secale cereale* | Lo7 | `Rye_Lo7_2018_v1p1p1` | `GCA_902687465.1` |
| `Os` | 水稻 · *Oryza sativa* Japonica Group | Nipponbare | `IRGSP-1.0` | `GCA_001433935.1` |

`Td` 和 `Tu` 的官方文件名分别使用 `Svevo.v1` 和 `IGDB`。脚本按配置中的 `file_assembly` 匹配文件名，组装号仍以锁定记录为准。

| 文件类型 | 格式 | 用途 |
|---|---|---|
| `genome` | DNA FASTA · `.fa.gz` | 统计基因组序列，核对主要染色体和注释坐标。优先匹配 `dna.toplevel`，其次匹配 `dna.primary_assembly`。 |
| `protein` | 蛋白 FASTA · `.fa.gz` | 保留官方发布的蛋白序列及 ID，供蛋白分析使用。 |
| `cds` | CDS FASTA · `.fa.gz` | 核对 CDS 与蛋白翻译关系。 |
| `cdna` | cDNA FASTA · `.fa.gz` | 核对转录本 ID，保留官方发布的 cDNA 序列。 |
| `gff3` | GFF3 · `.gff3.gz` | 记录基因组坐标及基因、转录本、外显子、CDS 和蛋白的关联。 |
| `ncrna` | ncRNA FASTA · `.fa.gz` | 可选补充文件。其获取结果单独记录。 |

仓库保留的 [Phase 01 交接记录](reports/Phase01_Handoff.md) 来自已通过验收的数据集。45 个核心压缩文件的记录总大小为 **17,394,910,098 字节（约 16.20 GiB）**。该快照还记录了 `At`、`Aet`、`Tdic`、`Os` 的 4 个补充 ncRNA 文件。克隆仓库可取得代码、清单和验收记录，实际序列文件需下载或从已有数据目录迁入。

## 环境准备

准备 **Python 3.11 或更新版本、PyYAML 和 curl**。Git 用于获取和管理代码。Windows 上下载脚本会调用 `curl.exe`。发现流程使用 curl 的 `%header{content-length}` 输出读取远端文件字节数。

建议把项目放在有充足空间的磁盘。完整核心数据约占 16.20 GiB，还需为补充文件、下载片段和派生输出留出空间。[下载配置](config/download_settings.yaml) 额外设置了 1 GiB 的最低空闲磁盘余量。给单个大基因组做质控也可能耗时较长。

在克隆后首次使用时，从项目根目录运行命令。已有项目可以直接在其根目录打开终端。

```powershell
git clone https://github.com/songsofdawn/wheatfamily-agent.git
cd wheatfamily-agent
```

使用 Conda 时，按 [environment.yml](environment.yml) 创建环境。文件固定了 Python 3.12.9 和 PyYAML 6.0.3。

```powershell
conda env create -f environment.yml
conda activate wheatfamily-phase01
```

已有满足版本要求的 Python 和可用的 curl 时，也可以在所用 Python 环境中安装 PyYAML。

```powershell
python -m pip install PyYAML==6.0.3
```

检查 Python、依赖和网络。`check_environment.py` 会生成本机的 `database/metadata/environment.json`，记录软件版本、磁盘空间和网络探测结果。

```powershell
python --version
python -c "import yaml; print(yaml.__version__)"
python scripts/check_environment.py --network
python -m unittest discover -s tests -v
```

请查看环境检查输出里的 `网络` 字段。脚本会记录探测失败的原因。Windows 上优先使用 PATH 中的 `sum`，其次使用配置指定的 `windows_bsd_sum` 或 Git for Windows 自带的 `sum.exe`。找不到这些工具时，脚本会用内置 BSD 校验算法处理，处理大文件耗时可能增加。

## 快速开始

### 新环境先试跑拟南芥

`At` 的核心文件相对较小，可以先验证下载、解压读取、质控和报告生成。

```powershell
python scripts/phase01.py discover --species At
python scripts/phase01.py dry-run --species At
python scripts/fetch_assembly_reports.py --species At
python scripts/phase01.py download --species At
python scripts/phase01.py validate --species At
```

`dry-run` 按已有清单估算仍需写入的字节数，并显示目标磁盘的可用空间。`validate` 重跑所选物种的跨文件质控，并刷新目录和报告。完成后在 `genome_catalog.json` 中查看 `species.At.status` 和 `species.At.qc.status`，预期分别为 `READY` 和 `passed`。只准备一个物种的空数据目录仍会显示全项目 `PARTIAL`。

### 准备全部九个物种

已有官方清单的克隆可以直接计划下载。只有清单不完整或需要重新确认官方地址时才需要单独运行 `discover`。`download` 和 `resume` 也会补查缺失的来源记录。

```powershell
python scripts/phase01.py dry-run
python scripts/fetch_assembly_reports.py
python scripts/phase01.py download
python scripts/phase01.py validate
```

默认流程先处理拟南芥，再准备普通小麦的四类注释，随后处理其他物种的注释和较大的基因组文件，最后尝试获取 ncRNA。显式运行 `validate` 可以重新生成全部映射和跨文件结果，适用于从保存了历史质控记录的仓库恢复数据库。确认全项目状态时，请同时看本地文件、质控结果和目录状态。带 `--species` 的运行只覆盖所选物种，单次命令成功后仍应查看目录顶层的 `status` 确认全项目是否完成。

### 中断后继续

`download` 与 `resume` 使用同一套流水线。中断后保留 `.part` 文件，再运行 `resume`。已验证且大小仍与记录一致的正式文件会被复用。临时文件经过校验后才会发布为正式文件。

```powershell
python scripts/phase01.py resume
```

网络较慢时可将本次并行数降到 1。例如仅继续普通小麦的准备。

```powershell
python scripts/phase01.py resume --species Ta --parallel 1
```

## 命令参考

主要入口是 [scripts/phase01.py](scripts/phase01.py)。`--species` 支持一个或多个物种缩写，例如 `--species At Ta`。省略时默认为全部配置物种。`--parallel` 覆盖本次流程的并行数，默认值为 3。`--root` 指定包含 `config/` 的项目根目录，默认根据脚本位置确定。

| 子命令 | 行为 |
|---|---|
| `discover` | 为所选物种查找五类核心文件，记录官方地址、文件名、大小信息与校验值。可复用已缓存的官方物种表、校验表和说明。 |
| `dry-run` | 根据现有清单和本地文件估算待下载量。该命令只做计划。 |
| `download`、`resume` | 按阶段发现并下载数据、复用现有文件、进行质控并刷新目录。 |
| `validate` | 对所选物种运行跨文件验证，更新目录和阶段报告。已记录校验通过的文件通常会直接进入跨文件检查。 |
| `report` | 基于现有记录和磁盘上的核心文件生成全项目目录与报告。重新计算文件校验值请使用 `validate_genomes.py --recheck-files`。 |

下列命令可用于有针对性的操作。

```powershell
# 只重新校验并质控拟南芥的核心文件
python scripts/validate_genomes.py --species At --recheck-files
python scripts/phase01.py report

# 普通小麦四类注释试验，写入注释试验表和 ID 映射
python scripts/validate_genomes.py --species Ta --annotation-only

# 仅为两个物种查找并下载补充 ncRNA
python scripts/discover_genome_sources.py --species At Os --types ncrna
python scripts/download_genomes.py resume --species At Os --types ncrna
python scripts/phase01.py report

# 获取或补齐同一组装号的报告
python scripts/fetch_assembly_reports.py --species Ta Aet
python scripts/phase01.py report
```

组装报告脚本优先获取 ENA 的组装 XML 和序列报告。ENA 序列报告不可用时会尝试 NCBI 的序列报告接口。获取来源、文件路径、状态和本地 SHA-256 记录在 [assembly_reports.tsv](database/metadata/assembly_reports.tsv)。跨文件质控读取本地 ENA `sequence_report.txt` 来比对主要染色体长度。

## 质量控制与验收

### 单文件校验

1. 核对官方来源、组装号、文件大小或官方 **1024 字节块数**。远端缺少精确大小时，清单可以记录官方块数，用于大小校验和磁盘估算。
2. 流式读取压缩文件，检查 gzip 完整性及 FASTA 或 GFF3 文件头。
3. 官方 `CHECKSUMS` 提供 BSD 校验值时，校验通过后标记为 `file_verified_official`。缺少官方值时，按实际完成的本地检查标记为 `file_verified_local`。
4. 记录实际读到的字节数和本地 SHA-256，用于追踪文件和比较迁移前后的内容。

### 跨文件质控

- 基因组 FASTA 统计序列数、总长度、GC、N、重复 ID 和主要染色体。若有 ENA 序列报告，则比对主要染色体名称和长度。
- GFF3 检查组装信息、序列名、坐标范围、特征格式以及父子关系。注释质控同时核对 cDNA、CDS、蛋白与 GFF3 的 ID 关联和 CDS 翻译。
- 结果保留原始 GFF3 和 FASTA ID，记录观察到的差异。部分末端不完整密码子、可解释的起始密码子差异，以及 GFF3 非编码转录本未出现在 cDNA 集合中的情况，在质控表中单独记录。
- 四类注释的试跑状态为 `annotation_checked`。正式验收还需要基因组与注释的坐标和组装一致性检查。映射表保留全部原始注释异构体。

| 层级 | 状态 | 判定 |
|---|---|---|
| 跨文件质控 | `passed` | 核心数据通过跨文件检查。 |
| 跨文件质控 | `review` / `incomplete` | 需要核对差异，或者存在文件缺失或读取失败。详见质控表的 `notes` 和对应统计列。 |
| 物种 | `READY` | 五类经校验的核心文件均存在，且跨文件质控为 `passed`。 |
| 全项目 | `COMPLETE` | 九个配置物种全部达到 `READY`。 |
| 全项目 | `PARTIAL` | 至少一个配置物种尚未达到 `READY`。 |

## 目录与产物

```text
wheatfamily-agent/
├── config/                   # 物种、组装、下载与网络参数
├── database/
│   ├── checksums/            # 官方 CHECKSUMS，按物种和文件类型保存
│   ├── genomes/
│   │   └── <物种缩写>/
│   │       ├── raw/          # 官方原始压缩文件及下载片段，本地保存
│   │       ├── metadata/     # 官方 README、组装报告和序列报告
│   │       └── processed/    # 基因、转录本、蛋白 ID 映射，本地生成
│   └── metadata/             # 物种索引、清单、目录和各项统计
├── logs/                     # 本机 Phase 01 日志与锁文件
├── projects/                 # 后续分析的工作目录，可复用同一数据库
├── reports/                  # Phase 01 交接记录和生成的详细报告
├── scripts/                  # 环境检查、发现、下载、验证、报告脚本
└── tests/                    # 使用临时测试数据的单元测试
```

| 文件 | 用途 |
|---|---|
| [genome_manifest.tsv](database/metadata/genome_manifest.tsv) | 逐文件来源、组装号、注释版本、发布版本、路径、字节数、官方校验值和本地 SHA-256。 |
| [download_status.tsv](database/metadata/download_status.tsv) | 五类核心文件的下载、校验和临时片段状态。 |
| [genome_catalog.json](database/metadata/genome_catalog.json) | 下游入口，按物种提供可用核心文件相对路径、版本、质控结果和可选 `ncrna_fasta`。 |
| [genome_statistics.tsv](database/metadata/genome_statistics.tsv) | 基因组实测统计与 ENA 主要染色体比对结果。 |
| [annotation_statistics.tsv](database/metadata/annotation_statistics.tsv) | 蛋白、CDS、cDNA 和 GFF3 的实测统计。 |
| [cross_file_consistency.tsv](database/metadata/cross_file_consistency.tsv) | 跨文件状态、组装和坐标检查、关联数、翻译差异与备注。 |
| [annotation_pilot.tsv](database/metadata/annotation_pilot.tsv) | 注释试验的结果，通常用于先检查普通小麦注释。 |
| `database/genomes/<物种>/processed/gene_transcript_protein.tsv` | 基因、转录本、蛋白 ID 及原始 GFF3、FASTA ID 对应关系，含序列名、生物类型和翻译状态。 |
| [Phase01_Handoff.md](reports/Phase01_Handoff.md) | 当前生成的阶段交接，包含本地实际验收状态和待核对事项。 |
| `reports/Phase01_Genome_Data_Report.md` | 本地详细报告，包含运行环境、组装、文件和统计。运行 `phase01.py report` 生成。 |
| `logs/phase01.log` | 本地阶段日志，记录检索、下载、重试和质控信息。 |

### 下游读取方式

下游分析从目录的 `species` 读取缩写对应的记录。先检查记录为 `READY`，再把 `files.protein` 等路径相对于**项目根目录**解析并确认文件存在。需要注释回溯时，按该物种的 `gene_transcript_protein.tsv` 查询原始 ID。多个物种合并处理时，建议同时保留物种缩写和原始 ID。

例如，在 PowerShell 中查看普通小麦的蛋白 FASTA 路径。

```powershell
$catalog = Get-Content -Raw -Encoding utf8 database/metadata/genome_catalog.json | ConvertFrom-Json
$wheat = $catalog.species.Ta
if ($wheat.status -ne 'READY' -or -not $wheat.files.protein) {
    throw '普通小麦尚未达到 Phase 01 验收标准。'
}
$proteinPath = Join-Path (Get-Location).Path $wheat.files.protein
if (-not (Test-Path -LiteralPath $proteinPath -PathType Leaf)) {
    throw '本地缺少普通小麦蛋白 FASTA，请恢复数据后再使用。'
}
$proteinPath
```

表达量数据的 ID 兼容性应按具体数据集核对。关联前检查该数据集的物种、材料、组装、注释版本和 ID 层级，并记录无法匹配或需要转换的 ID。

## 迁移和复用

1. 保留目录结构，将已有 `database/genomes/<物种>/raw/` 及其原始压缩文件带到新位置。可以一并复制 `processed/`、官方校验表、组装报告、数据清单和质控结果。迁移进行中的下载时，保留对应的 `.part` 及原文件名。
2. 在新机器运行环境检查。文件路径以项目根目录为基准，因此整个项目换位置后，原相对路径仍可使用。
3. 重验迁入文件时，先保留原 `genome_manifest.tsv`，以便比较 `local_sha256`。`--recheck-files` 会重新读取文件并更新当前清单和质控表。以下示例先验证拟南芥，去掉 `--species At` 可重验全部核心文件。
4. 刷新目录后检查五类核心文件是否都在新位置，以及对应物种是否为 `READY`。缺少文件时运行 `resume`，缺少映射时运行 `validate`。

```powershell
python scripts/check_environment.py --network
python scripts/validate_genomes.py --species At --recheck-files
python scripts/phase01.py report
```

[.gitignore](.gitignore) 将原始序列、派生映射、日志、本机环境信息及三份较大的 ENA 序列报告保留在本地。全新克隆后可以运行 `fetch_assembly_reports.py` 补齐这些报告。归档原始数据时维持官方压缩文件和原始命名。多个后续项目可以从这一套已验证数据库共享输入，将各自的分析输出放在 `projects/` 内。

## 常见问题

| 现象 | 查看位置与处理方式 |
|---|---|
| 刚克隆就看到 `COMPLETE`，本地却找不到 FASTA | 这是仓库里的验收快照。先迁入原始文件或执行下载，再运行 `validate` 和 `report` 刷新本地状态。 |
| `dry-run` 显示没有待写入数据，仍想确认文件完整 | 计划基于文件是否存在及已有记录。运行 `validate_genomes.py --recheck-files` 重新读取文件，随后刷新报告。 |
| 网络超时或反复中断 | 查看 `logs/phase01.log`，保留 `.part` 后执行 `resume`。可用 `--parallel 1` 降低本次并行数。 |
| 网络必须走代理 | 在 [download_settings.yaml](config/download_settings.yaml) 中将 `no_proxy_hosts` 设为 `""`，让脚本启动的 curl 使用当前环境的代理配置。随后重跑 `check_environment.py --network`。 |
| ncRNA 检索返回 404 | 查阅 `genome_manifest.tsv` 中该物种的 `ncrna` 条目和日志。ncRNA 是可选补充，核心验收仍按五类核心文件判定。 |
| 校验失败或出现 `.invalid` | 先查看清单和日志中的具体错误。`.invalid` 是被隔离的无效下载片段。如果正式文件经重验确认损坏，先将该文件移到 `raw/` 之外留档，再执行 `resume` 从锁定来源补齐。 |
| 跨文件状态为 `review` | 对照 `cross_file_consistency.tsv` 和 `genome_statistics.tsv` 查看组装、坐标、ID 或翻译差异。修正来源或补齐文件后重新验证。 |
| 命令提示已有 Phase 01 任务在运行 | 检查是否有其他进程正在使用同一项目目录。等待该任务结束后再继续。 |

## Phase 02B SDR 方法完善

Phase 02B 在独立目录保留参考扩充、逐成员审计、局部争议分析与方法比较。状态为 **PARTIAL**。本地复现和阶段验收见 [Phase 02B 交接](projects/SDR/phase02b/reports/Phase02B_Handoff.md)。
