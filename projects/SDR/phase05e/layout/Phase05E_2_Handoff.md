# Phase 05E-3 交接

## 审读次序

1. 先看 [英文审阅稿](manuscript/manuscript_review.pdf) 的研究主张和第 11 页材料目录。修订以 [Word](manuscript/manuscript_review.docx) 或 [Markdown](manuscript/manuscript_review.md) 的新副本开始。原始版本见 [05E-1 初稿](../manuscript.md)。
2. 对照 [论点追溯表](../claim_traceability.tsv)、[逐图验收](Validation_Report.md) 和 [补充数据](supplement/README.md) 审查可用分母、版本与纳排条件。审查表 S3 的 04A/04D 差异，表 S4 和 S5 的关系及簇级统计，表 S6 的独立组装证据。优先核查图 4 的相对年代措辞与低 dS 排除边界。
3. 模拟同行评审时检查物种与单组装代表性的界限、家族分类与功能标签的证据依赖、表 S7 的种质及 ID 兼容性，以及完整组与表达三元组的不同定义。S8 和 S9 的校正族不能合并。保持原有 BLOCKED 边界。
4. 作者给出目标期刊及投稿元数据后，再适配尺寸、数字引用顺序、作者贡献、基金和利益冲突声明，确认外部数据的再分发要求及正式数据存档地址。

## 可复现入口

从仓库根目录在 PowerShell 7 运行。验证命令只读，不启动 Word 或重新分析。

~~~powershell
$runtime = "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies"
$layout = 'projects/SDR/phase05e/layout'
& "$runtime/python/python.exe" -B -X utf8 -W ignore "$layout/scripts/audit.py"
~~~

全量重建会重写本目录组版交付物及清单。需要 Windows 桌面 Word、项目已有 .venv/phase02、Codex Python 和 Node 运行时，以及 spreadsheets 技能的 container_tools。版本见 [运行记录](run_manifest.json)。可通过 -Runtime 和 -SheetTools 指定安装目录。

~~~powershell
& "$layout/scripts/reproduce.ps1"
~~~

仅重绘指定图件的示例见下。重绘后如需更新 Word、PDF、总览和清单，执行完整重建。

~~~powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 "$layout/scripts/figures.py" 4 S2 S6
~~~

- [绘图](scripts/figures.py) 从仓库历史结果读取并复制实际图源至 figure_data。各图 JSON 将本地副本映射到根目录相对路径。最终图号和旧图号对照见 [分面索引](figure_index_final.tsv)。
- [审阅稿组装](scripts/review.py) 调用 python-docx 生成 Word 与 Markdown，随后 [导出脚本](scripts/export.ps1) 用独立隐藏 Word 实例只读打开 DOCX 并导出 PDF。
- [归档](scripts/package_data.py) 按上一阶段来源清单无损封装并生成字段映射。[工作簿](scripts/workbook.mjs) 将同源字段写入九个工作表。Windows 缺少 POSIX fchmod，格式检查脚本运行时仅略过临时文件的 POSIX 模式复制，不修改技能源码。保存后运行样式和公式检查。
- [预览](scripts/render.py) 渲染全部页面和总览。[验收](scripts/audit.py) 调用上阶段只读审计函数。旧版整目录枚举会把本目录当作额外输出，因此勿对上级目录运行旧版封存。输出清单排除自身及临时缓存。跨环境如更改换行符、字体或 Word 版本，应再次检查文件哈希和分页。
