# Phase 03C 交接与复现

成员来源为 Phase 03B-2 冻结目录，加上独立 Phase 03B-2.3 裁决的边界样本。各树目录的成员表映射原始 ID、选择证据、版本及序列摘要。阶段保留所有官方历史归档。裁决为自动化证据整理。

从仓库根目录运行。MAFFT 使用 Phase 02 归档版本。IQ-TREE 2 路径可通过 `SDR_IQTREE2` 指定，或将官方 Windows 2.4.0 发行包解压到 `.venv/phase02/iqtree2`。官方 Windows 发行包本地 SHA-256 为 `93f488a6cfef96ef664b23fefe5be97c2c80ebcae9cd2031c0cac92b467278be`。图件依赖 matplotlib 3.11.2，PDF 标签测试依赖 pypdf 7.3.1，预览使用 Poppler。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
& $py -B -X utf8 projects/SDR/phase03b23/splice_models.py
& $py -B -X utf8 projects/SDR/phase03b23/adjudicate.py
& $py -B -X utf8 projects/SDR/phase03c/run_phylogeny.py prepare
& $py -B -X utf8 projects/SDR/phase03c/run_phylogeny.py infer --workers 6 --threads 2
& $py -B -X utf8 projects/SDR/phase03c/analyze_trees.py
& $py -B -X utf8 projects/SDR/phase03c/plot_families.py --render-pdf
& $py -B -X utf8 projects/SDR/phase03c/verify_phase.py
& $py -B -X utf8 projects/SDR/phase03c/publish.py
& $py -B -X utf8 projects/SDR/phase03c/verify_phase.py --hash-only
```

同一输入和参数可读取 IQ-TREE 检查点。不同参数的实验单独建目录。树为无根 ML 结果，图用矩形布局。分支支持阈值仅用于结果摘要，原 v0.3 规则保持原样。共有核心场景提供原始列映射。各图同时交付 PDF、SVG、PNG。输入清单记录实际校验值。输出清单逐文件记录 SHA-256。

[主报告](Phase03C_Report.md) · [输入清单](input_manifest.tsv) · [输出清单](run_manifest.json) · [IQ-TREE 2 官方版本](https://github.com/iqtree/iqtree2/releases/tag/v2.4.0)
