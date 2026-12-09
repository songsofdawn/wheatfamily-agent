# Phase 03B-T 交接

在仓库根目录使用原 Phase 02 环境。新产物全部位于本阶段目录。生成的较大 TSV、FASTA 和运行缓存保留在本机，按下列命令可以重建。保留已经生成的 `input_manifest.tsv` 可直接核对历史文件。运行清单记录本次验收时 445 个历史输入文件的 SHA-256 保持一致。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
& $py -B -X utf8 projects/SDR/phase03bt/audit.py
& $py -B -X utf8 projects/SDR/phase03bt/inventory_run.py
& $py -B -X utf8 projects/SDR/phase03bt/near_similarity.py
& $py -B -X utf8 projects/SDR/phase03bt/screening_run.py
& $py -B -X utf8 projects/SDR/phase03bt/compare.py
& $py -B -X utf8 -m unittest discover -s projects/SDR/phase03bt/tests -v
& $py -B -X utf8 projects/SDR/phase03bt/publish.py
```

通用入口在 `transcripts.py`。用 `read_gff`、`read_proteins`、`read_links` 和 `translation` 建立独立输入，以 `choose` 和 `deduplicate` 输出代表和完整序列映射。`inventory_run.py` 将通用函数绑定到这三套 Phase 01 文件。SDR 依赖从 `screening_run.py` 开始，按发布代码重放或运行 v0.3。

处理其它物种时可运行 `inventory_run.py --species <物种代码> --gff3 <注释> --cds <CDS FASTA> --protein <蛋白 FASTA> --output <输出目录>`。可用 `--config` 指定官方 Canonical 标签、编码类型、起止密码子以及描述性质量指标。

优先从人工队列检查接纳遗漏与家族冲突。利用逐座索引进入候选蛋白证据，查看 Pfam 域及模型覆盖、正负 BLAST 同源、家族 HMM、FAR、代表与异构体全局比对。待核对的争议证据保留状态。正式冻结需独立验证潜在遗漏及新物种救援成本。

[输入校验清单](../input_manifest.tsv) · [运行清单](../run_manifest.json) · [人工复核队列](../comparison/manual_review_queue.tsv)
