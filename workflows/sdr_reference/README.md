# Phase 02 SDR 基准复现

从项目根目录运行。先准备可读取的 Phase 01 原始基因组和 ID 映射，保持项目相对目录。使用独立环境 [phase02.yml](../../environments/phase02.yml)。Windows 运行采用 Python 3.13.13、PyHMMER 0.12.3、BLAST+ 2.17.0+、MAFFT 7.526 和 Biopython 1.88。WSL 可用时，也可在独立 Linux 环境把 BLAST+ 和 MAFFT 放入 PATH。

```powershell
python -m venv .venv/phase02
.venv/phase02/Scripts/python.exe -m pip install PyYAML==6.0.4 pyhmmer==0.12.3 biopython==1.88 xlrd==2.0.2 psutil==7.2.2
```

Windows 可在 PATH 使用已安装的 BLAST+ 和 MAFFT，或解压到项目内 .venv/phase02/blast 与 .venv/phase02/mafft，使子目录分别提供 bin/blastp.exe、bin/makeblastdb.exe 和 mafft.bat。采用 NCBI 的 x64-win64 tar.gz，实测下载 MD5 与官方记录一致，值为 dcd973097407a2910061ff4fb51b09fb。该归档本地 SHA-256 为 ccde8788641e8f4137536aaadedfeac2f3599dbbc6166e701b5d89d19fa79038。MAFFT 归档本地 SHA-256 为 7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7。 [NCBI BLAST+ 发布目录](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/) · [MAFFT Windows 发布页](https://mafft.cbrc.jp/alignment/software/windows_without_cygwin.html)

```powershell
$phase02 = '.venv/phase02/Scripts/python.exe'
& $phase02 scripts/phase02.py check --network
& $phase02 scripts/phase02.py literature
& $phase02 scripts/phase02.py reference
& $phase02 scripts/phase02.py benchmark --species At
& $phase02 scripts/phase02.py benchmark --species Os
& $phase02 scripts/phase02.py validate
& $phase02 scripts/phase02.py report
& $phase02 -m unittest discover -s tests -v
```

reference 复用校验通过的本地参考，下载中断时尝试续传。每次基准由输入、规则、软件和代码哈希生成运行目录。重复命令会验证并复用已有搜索步骤或完整结果。更改参数时会生成独立目录。validate 检查原始来源和运行产物哈希以及代表序列对应关系。报告包含当前指向的两条运行记录，历次运行可按 ID 读取。项目大规模文件保留在本地，主要结果的项目状态见交接报告。
