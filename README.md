# WheatFamily-Agent

Phase 01 为麦族比较基因组研究建立可移植的原始文件库。核心来源为 Ensembl Plants Release 63。所有下载片段、原始文件、统计、日志和索引均写入项目内。默认同时下载三个文件。

## 运行

运行需要 Python 3.11 或更新版本和 PyYAML，下载需要 curl。也可以用 `conda env create -f environment.yml` 创建项目环境。官方 BSD 校验优先使用 `PATH` 中的 `sum`。Windows 下也会查找配置中的 `windows_bsd_sum` 或 Git for Windows 自带的 `sum.exe`。实际软件版本见 `database/metadata/environment.json`。

当前项目通过 `config/download_settings.yaml` 的 `no_proxy_hosts` 对 EMBL-EBI 下载站使用直连。此选项只影响本项目启动的 curl。若所在网络需要通过代理连接，可清除此配置项的值。

在包含 `README.md` 的项目根目录打开 PowerShell，再运行所需命令。

```powershell
python scripts/check_environment.py --network
python scripts/phase01.py discover
python scripts/phase01.py dry-run
python scripts/phase01.py download
python scripts/phase01.py resume
python scripts/phase01.py validate
python scripts/phase01.py report
python scripts/fetch_assembly_reports.py
```

可使用 `--species At Ta` 指定物种。实际下载优先试跑拟南芥，再处理普通小麦注释，随后补齐其他物种与大体积基因组。已发布的原始文件跳过重复下载。中断时保留 `.part`，已有文件可用 `python scripts/validate_genomes.py --recheck-files` 重新校验。

## 产物

- `database/genomes/<物种>/raw/` 保存官方原始压缩文件。
- `database/checksums/` 和各物种 `metadata/` 保存官方校验表和说明。
- `database/metadata/genome_manifest.tsv` 保存来源、版本、文件大小和校验结果。
- `database/metadata/genome_catalog.json` 保存供下游使用的基因组目录。
- `database/metadata/download_status.tsv` 记录核心文件状态，阶段报告及交接见 `reports/`。
- `database/genomes/<物种>/processed/gene_transcript_protein.tsv` 保存原始基因、转录本与蛋白质 ID 的映射。

测试命令为 `python -m unittest discover -s tests -v`。
