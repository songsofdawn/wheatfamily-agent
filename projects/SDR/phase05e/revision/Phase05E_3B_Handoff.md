# Phase 05E-3B 交接

本轮起点为 4b1274f5015ec7d5e0c25594757f9f21b65897e7。大修稿是本地 05E-3B-local-r1，尚无发布提交号。分析、组版和独立审查三个基线不要互换。上游只读。建议从 [阶段报告](Phase05E_3B_Report.md)、[逐条回复](Response_to_Reviewers.md) 和 [图4](figures/main/Figure_4.pdf) 开始。

## 阅读口径

- 图 S2B 的叶显示行从 1 开始。50–51 和 54–57 是源表零基次序。以 leaf_key.tsv 和实际高亮行 51–52、55–58 为准。
- 核心暂定集包含严格集，两个跨染色体关系保留历史标签但不作为已定旁系事件。补表解释见 [交叉映射](supplement/revision/README.md)。原工作簿是九个选列视图，不包括新解释层。
- 旧 FAR 对应仍为开放问题，见 [记录](references/README.md)。若获得可追溯旧表再增加跨版、全同和非唯一匹配对照。保留暂定叠加和未确认表达的边界。
- 修改英文稿后应同步 scripts/manuscript.py 的生成源、图注和行号锚点，再刷新对应的本阶段回复与清单。不要运行带写入的历史阶段封存命令。

## 复核入口

从仓库根目录用 PowerShell 执行。常规检查只读取当前修订版并交叉核对上游表格。最后一条单独测试指定 Git 输入的便携指纹。

~~~powershell
$p = "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
$v = ".venv/phase02/Scripts/python.exe"
$u = "projects/SDR/phase05e/revision"
& $p -B -X utf8 "$u/scripts/validate.py"
python -B -X utf8 "$u/scripts/release_test.py" .
~~~

validate.py --inputs 额外要求现场 869 个路径可用且工作区原字节一致。若只验证历史快照的跨平台文本换行，请使用 release_test.py 加指定副本根目录。无参数的 release_test.py 会创建独立测试副本、生成本阶段指纹并回收测试目录，只在原始验证环境内重做。validate.py --seal 也只用于第 26 次提交上的本阶段首次封存，不应在其他分支刷新历史值。

完整执行顺序见 [运行清单](run_manifest.json)。论文由英文生成源输出，组版沿用原 Word 样式，依赖 Windows Word 16、Poppler 和所列 Python 环境。重绘时需取回上游输入。运行 figures.py 的默认参数生成修改的图组，其余 1、2、5、S1、S3、S5、S7 从 layout/figures 按同路径自动复制。不要求二进制导出文件在另一个 Word 版本中逐字节一致，已发布文件本身按 SHA-256 核验。

下一阶段先做作者主张复审与投稿准备，不推断真实录用概率。署名、单位、通讯、资助、贡献、利益披露和期刊格式尚需确认。
