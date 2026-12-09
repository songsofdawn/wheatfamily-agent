"""用交付 TSV 与运行回执生成中文报告和交接。"""
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from audit import OUT, SPECIES, dump, read_json, relative, sha256, tsv, verify
from compare import ABSENT, ADMITTED, COMPARISON, SCREEN, NAMES


LABEL = {"Aet": "粗山羊草 AL8/78", "Tdic": "野生二粒小麦 Zavitan", "Hv": "大麦 Morex"}
REPORTS = OUT / "reports"


def md(headers, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |"
                     for row in (headers, ["---"] * len(headers), *rows))


def get(row, key):
    return int(row.get(key, 0))


def count(row, key):
    return f"{get(row, key):,}"


def pct(a, b):
    return f"{a/b:.2%}" if b else "NA"


def report(name, contents):
    (REPORTS / f"{name}.md").write_text(contents.rstrip() + "\n", encoding="utf-8")


def inventory_reports():
    records = {r["species"]: r for r in tsv(OUT / "inventory/transcript_inventory.tsv")}
    dedup = {r["species"]: r for r in tsv(OUT / "inventory/dedup_summary.tsv")}
    entries = [(LABEL[s], records[s], dedup[s]) for s in SPECIES]
    table = md(("物种", "GFF3 转录本", "官方蛋白", "编码座", "每编码座蛋白均值", "中位数", "P90", "P95", "最大值"),
               [(label, count(r, "gff_transcripts"), count(r, "protein_records"), count(r, "coding_genes"),
                 f"{float(r['coding_genes_proteins_mean']):.2f}", *[r[f"coding_genes_proteins_{k}"]
                   for k in ("median", "p90", "p95", "max")]) for label, r, _ in entries])
    tx = md(("物种", "无蛋白的非编码转录本", "无蛋白的编码转录本", "未关联蛋白", "重复蛋白 ID", "翻译不符", "极短蛋白",
             "CDS 内部终止", "非 ATG 起始", "无同框终止", "CDS 末端非整密码子", "含不确定残基"),
            [(label, *(count(r, key) for key in ("noncoding_without_protein", "coding_without_protein", "orphan_proteins",
                     "duplicate_protein_ids", "mismatch", "short_proteins", "cds_with_internal_stops", "cds_without_atg",
                     "cds_without_in_frame_stop", "cds_with_remainder", "proteins_with_uncertain_residues")))
             for label, r, _ in entries])
    same = md(("物种", "唯一序列", "重复序列组", "同座重复组／多余条数", "跨座重复组／可共享条数",
               "合计可减少", "相差一处的同座蛋白对／比较对数"),
              [(label, count(d, "unique_sequences"), count(d, "duplicate_groups"), (
                  f"{count(d,'within_gene_groups')}／{count(d,'within_gene_redundant')}"), (
                  f"{count(d,'cross_gene_groups')}／{count(d,'cross_gene_redundant')}"),
                  f"{count(d, 'redundant_proteins')}（{pct(get(d,'redundant_proteins'),get(r,'protein_ids'))}）",
                 f"{count(d,'near_within_gene_distinct_pairs')}／{count(d,'compared_within_gene_distinct_pairs')}")
               for label, r, d in entries])
    near = md(("物种", "相差一处的序列对", "单残基替换", "单残基插入或缺失", "涉及不同基因座"),
              [(LABEL[r["species"]], *(count(r, k) for k in ("one_edit_pairs", "substitution", "indel", "cross_gene_pair")))
               for r in tsv(OUT / "inventory/near_sequence_summary.tsv")])
    max_loci = md(("物种", "最大蛋白异构体数", "官方基因 ID"), [(label, r["coding_genes_proteins_max"],
                  r["max_protein_gene_ids"]) for label, r, _ in entries])
    report("Transcript_Quality_Audit", f"""# 转录本质量审计

{table}

野生二粒小麦的编码座比粗山羊草多，粗山羊草的每座异构体负担更高。大麦的中位数与 P95 均为 1。异构体总数差异可分解为注释的编码座数和每座模型数。相应 GFF3 的主要 mRNA 来源为 PGSB、wewseq 和 IPK。三个材料来自独立注释体系，现有数据不足以将每座模型数差异归因于生物学剪接频率或倍性。分布包括零计数并按最近秩法取分位数。见[转录本清单](../inventory/transcript_inventory.tsv)、[特征和生物类型](../inventory/transcript_biotypes.tsv)和[数目分布](../inventory/isoform_count_distribution.tsv)。

{max_loci}

最大值对应同一 GFF3 基因下的官方转录本节点，每个节点关联各自的蛋白 ID，并可与 FASTA 和 Phase 01 关系对账。质量审计保留这些模型。粗山羊草有 231 条带 `mRNA` 特征但标注为 `nontranslating_CDS` 的记录，大麦有 1 条。野生二粒小麦还保留 693 条 `pseudogenic_transcript`。这些记录均保留原生物类型与基因关系。

{tx}

蛋白 ID 同时核对 GFF3 的 CDS ID、FASTA 转录本和基因字段。大麦的肽 ID 可含 `.CDS1`，以正式关联处理。三种材料现有蛋白和 CDS 均对上 Phase 01。无蛋白的 GFF3 记录保留，编码缺配、非编码与 ID 冲突分别留列。翻译对账允许末端星号记法差异、完全对上的整密码子和 Phase 01 已认可的可解释替代起始，后两类仍按实际边界审核完整性。极短定义为少于 30 aa。不确定残基统计 X、B、Z、J。 [关系表](../inventory/gene_transcript_mapping.tsv) · [翻译表](../inventory/translation_consistency.tsv)

{same}

对官方蛋白序列的标准化只做大写和去 FASTA 换行，保留末端星号。SHA-256 组内逐序列核对，先计算同座内多余拷贝，再计算跨座共享，二者之和对应理论可减少的目标条数。一组可同时出现在同座和跨座两列。 [去重映射](../inventory/protein_sequence_dedup.tsv) · [唯一蛋白](../inventory/unique_proteins.fasta)

{near}

对每个物种的唯一序列，报告恰好相差一次残基替换、插入或缺失的序列对。用半段精确索引定位待比较序列后逐字符核对。同座的第一张表按基因座计对，第二张表按唯一序列对计数。同一近似对可同时涉及同座和跨座。此项仅描述序列差异，保留每条序列及其对应关系。 [近似序列统计](../inventory/near_sequence_summary.tsv)
""")
    selection = md(("物种", "选择成功／编码座", "官方 Canonical", "最长完整 CDS", "暂定最长有效 CDS",
                    "无有效代表", "代表蛋白序列去重后"),
                   [(label, f"{get(r,'coding_genes')-get(r,'no_valid_representative'):,}／{count(r,'coding_genes')}",
                     *[count(r, k) for k in ("official_canonical","longest_complete_cds","longest_valid_cds","no_valid_representative")],
                     count(d, "representative_unique_sequences")) for label, r, d in entries])
    report("Representative_Selection_Report", f"""# 代表蛋白选择

{selection}

先选通过完整性审核的官方 `Ensembl_canonical`。否则以 CDS 长度选完整模型，同长用稳定 ID 排序。若只有可对账的部分 CDS，按有效 CDS 长度选暂定代表，同长时考虑官方标记。无法选出的编码座保留 `no_valid_representative`。完整模型要求 ATG、同框终止、整密码子、无内部终止、翻译一致、无未确认残基，并遵循 GFF3 的不完整标记和首 CDS 相位。代表选择入口只读取注释和序列。

部分模型允许末端不齐或已知可解释的替代起始，前提是整密码子翻译与官方蛋白相符且无内部终止。暂定代表只说明当前 CDS 边界未满足完整性条件。GFF3 内的官方 Canonical 状态和替代原因均可追踪。

[选择逐座 TSV](../representative/representative_transcripts.tsv) · [备选及淘汰原因](../representative/representative_selection_audit.tsv) · [代表蛋白 FASTA](../representative/representative_proteins.fasta)
""")
    return records, dedup


def strategy_reports(records, dedup):
    summary = {(r["species"], r["strategy"]): r for r in tsv(COMPARISON / "strategy_summary.tsv")}
    queue = defaultdict(list)
    for r in tsv(COMPARISON / "manual_review_queue.tsv"):
        queue[r["species"]].append(r)
    conflicts = defaultdict(list)
    for r in tsv(COMPARISON / "family_assignment_discordance.tsv"):
        conflicts[r["species"]].append(r)
    all_rows = defaultdict(list)
    for r in tsv(COMPARISON / "gene_level_strategy_comparison.tsv"):
        all_rows[r["species"]].append(r)
    comparison = read_json(COMPARISON / "comparison_receipt.json")
    combined = []
    for sid in SPECIES:
        a, b, c = (summary[sid, code] for code in "ABC")
        loss = [r for r in queue[sid] if r["a_status"] in ADMITTED and r["b_status"] not in ADMITTED]
        rescued = [r for r in loss if r["admitted_alternative_proteins"]]
        confident = sum(r["a_status"] == "high_confidence" for r in rescued)
        structural = sum(r["any_alternative_full_core"] == "True" or r["any_alternative_far_pair"] == "True" for r in rescued)
        far = sum(r["any_alternative_far_pair"] == "True" for r in rescued)
        full = sum(r["any_alternative_full_core"] == "True" for r in rescued)
        state_gains = sum(r["projected_b_status"] != ABSENT and r["b_status"] == ABSENT for r in all_rows[sid])
        scope_gains = sum(r["projected_b_status"] == ABSENT and r["b_status"] != ABSENT for r in all_rows[sid])
        type3 = {r["gene_id"] for r in tsv(COMPARISON / "isoform_discordance.tsv")
                 if r["species"] == sid and r["representative_protein"]}
        type3 &= {r["gene_id"] for r in all_rows[sid] if r["b_status"] != ABSENT}
        common_a = int(b["a_candidates_covered"])
        possible_only = sum(r["b_status"] == ABSENT and bool(r["admitted_alternative_proteins"]) for r in rescued)
        both_assigned = get(b, "shared_admitted_both_assigned")
        combined.append((LABEL[sid], count(a, "searched_proteins"), count(b, "searched_proteins"),
                         pct(get(b,"a_to_b_sequence_reduction"), get(a,"searched_proteins")),
                         pct(common_a, get(a,"candidate_loci")), b["a_only_candidates"], b["b_only_candidates"],
                         len(rescued), get(c, "rescued_admitted_loci"), count(b, "raw_to_unique_sequence_reduction")))
        metric_fields = [("输入蛋白", "input_protein_ids"), ("每个搜索所用目标序列", "searched_proteins"),
                         ("本轮新增引擎搜索蛋白", "new_search_proteins"), ("SDR 候选座", "candidate_loci"),
                         ("High confidence", "high_confidence"), ("Probable", "probable"), ("Ambiguous", "ambiguous"),
                         ("Rejected", "rejected"), ("仅非代表异构体检出的候选座", "nonrepresentative_only_detected"),
                         ("异构体间已接纳家族冲突座", "family_conflict_loci"), ("接纳证据含竞争家族座", "competing_assignment_loci"),
                         ("与 A 有家族标签的接纳座完全一致", "exact_family_matches_among_a_assigned")]
        metrics = [(title, *(count(row, k) for row in (a, b, c))) for title, k in metric_fields]
        metrics += [("本轮实际搜索秒数", "NA", b["this_run_search_seconds"], "复用 B"),
                    ("历史搜索秒数", a["historical_search_seconds"], "NA", f"复用 A 的 {a['historical_search_seconds']}"),
                    ("本轮 0.1 秒采样进程树 RSS 峰值 MiB", "NA",
                     f"{int(b['sampled_peak_tree_rss_bytes'])/2**20:.1f}", "复用 B")]
        review = md(("基因座", "A／B", "代表蛋白", "优先核查的非代表蛋白", "非代表家族", "域覆盖达标／FAR",
                     "证据复核"), [(r["gene_id"], f"{r['a_status']}／{r['b_status']}", r["representative_protein"],
                                     r["lead_protein_id"], r["lead_family_call"], (
                                     f"{r['any_alternative_full_core']}／{r['any_alternative_far_pair']}"), r["evidence_review"])
                                    for r in loss])
        family_table = md(("策略", "基因座", "蛋白与家族一", "蛋白与家族二", "整体比对一致比例"),
                          [(r["strategy"], r["gene_id"], f"{r['left_protein_id']} {r['left_family_call']}",
                            f"{r['right_protein_id']} {r['right_family_call']}", r["alignment_identity"]) for r in conflicts[sid]])
        candidate_coverage = pct(common_a, get(a, "candidate_loci"))
        report(f"Strategy_Comparison_{sid}", f"""# {LABEL[sid]} 转录本策略对照

{md(("指标", "A 全部异构体", "B 代表蛋白", "C 代表蛋白与救援"), metrics)}

B 覆盖 A 的 {common_a}/{a['candidate_loci']} 个候选座（{candidate_coverage}）。同范围历史代表投影到独立 B，存在 {scope_gains} 个新增报告候选座和 {state_gains} 个丢失报告候选座。B 中有 {len(type3)} 个候选座在历史搜索范围内同时出现异构体身份、域或模型差异。A 的 {a['a_assigned_denominator']} 个有标签接纳座用于计算家族一致数。A 与 B 均已接纳且均有标签的 {both_assigned} 座中，{b['exact_family_matches_among_a_assigned']} 座标签相同。C 证据整合和差异检查实测 {comparison['by_species_seconds'][sid]} 秒，其中包括文件读取和全局序列比对。

A 接纳而 B 未接纳的 {len(loss)} 座中，{len(rescued)} 座有非代表蛋白通过原 v0.3 证据重放（A 为 high confidence {confident} 座、probable {len(rescued)-confident} 座）。其中 {possible_only} 座在 B 连候选并集也未进入。非代表蛋白在 {full} 座具有 v0.3 核心域覆盖达标的 GA 命中，{far} 座有合规 FAR 配对，两类并集 {structural} 座。核心域达标为原规程的覆盖条件，仍可有未覆盖的残基。可信度来自多证据判定及竞争信号审计。蛋白完整性、家族身份及实验功能分别解释。

{review if loss else '没有出现 A 接纳而 B 未接纳的基因座。'}

## 具有多个已接纳异构体家族的基因座

{family_table if conflicts[sid] else '本物种未发现两个已接纳异构体落入不同家族的基因座。'}

原 v0.3 家族标签为暂定。同座冲突保留各蛋白标签且基因座家族留空。逐蛋白审核记录 BLAST 的双向覆盖、竞争同源、Pfam 与 HMM 得分和域坐标、FAR 配对、模型异常及和代表蛋白的全局比对。比对只解释序列差异，沿用原身份判定。人工独立复核状态留在队列。

[候选队列](../comparison/manual_review_queue.tsv) · [救援蛋白证据](../comparison/isoform_rescue_candidates.tsv) · [家族冲突及比对证据](../comparison/family_assignment_discordance.tsv)
""")
    table = md(("物种", "A 搜索序列", "B 搜索序列", "B 序列减少", "B 对 A 候选覆盖",
                "仅 A 候选", "仅 B 候选", "A 接纳且有非代表证据的 B 遗漏", "C 恢复的接纳座", "全异构体精确去重可省"),
               combined)
    report("Strategy_Comparison_Report", f"""# 三种转录本策略的实测对照

{table}

候选包括通过历史候选并集入队的 ambiguous 等状态。接纳指 v0.3 的 high confidence 与 probable。候选覆盖分母为 A 的基因座数。所有比较使用一座一行，并保留来源蛋白。期望检出率与独立实验准确性尚待验证。

A 重用历史搜索和局部树评估回执，全部三种材料的逐异构体证据及座级分类重放均对账通过。B 对代表蛋白独立执行同版 v0.3，参考队列、域和家族模型及生物学阈值与 Phase 03B-1 相同。部分候选受目标库大小影响，支持度相同的局部树规则也可能因争议蛋白队列缩小覆盖到其它蛋白。同范围代表投影提供附加对照，并保留历史局部树评估范围。

C 以 B 为起点，合并按原 v0.3 重放的历史非代表候选，再用原规程汇总基因座。弱证据保留争议身份。候选覆盖和 C 的救援数依赖已经完成的 A 搜索。实际秒数来自各运行回执。B 的峰值内存是每 0.1 秒采样进程树 RSS 之和的最高值，包含子进程且可能重复计入共享内存。历史 A 未记录峰值内存。完全相同序列节约的是理论目标条数，尚无去重后全量计时，也需处理报告搜索空间差异。

[粗山羊草](Strategy_Comparison_Aet.md) · [野生二粒小麦](Strategy_Comparison_Tdic.md) · [大麦](Strategy_Comparison_Hv.md) · [三策略统计](../comparison/strategy_summary.tsv)
""")
    return table


def main():
    verified = verify()
    records, dedup = inventory_reports()
    table = strategy_reports(records, dedup)
    report("Phase03BT_Report", f"""# Phase 03B-T 转录本标准化与代表蛋白策略验证

**PARTIAL。建议未来麦族正式筛查继续覆盖全部异构体。** 已完成三种材料的本地注释审计、代表蛋白独立筛查及原 v0.3 救援对照。代表蛋白适合初筛和展示。本轮救援已能利用历史数据恢复非代表异构体支持的候选，尚待验证新物种的低成本救援与其它麦族注释上的可迁移性。

{table}

大麦每座注释的异构体接近一条，代表选择减少 5.63% 的搜索序列，三种方案的座级检出和家族标签均一致。粗山羊草和野生二粒小麦节省的目标更多，但代表搜索遗漏了部分可被暂定 v0.3 接纳的成员，其中一些异构体保留了核心域或 FAR 成对架构。

## 逐座证据中的典型差异

- 粗山羊草 `AET1Gv20528300` 的代表蛋白 `.33` 未进入候选并集。`.8` 命中 PF00106 和 PF13561，模型覆盖分别为 0.749 和 0.958，并有 SDR7C 同源证据，原规程判为 high confidence。
- `AET4Gv20014300` 的代表 `.3` 只通过 FAR 配对中的 PF03015。`.5` 另有 PF07993，满足 FAR 双域条件。野生二粒小麦 `TRIDC1AG001520` 的代表 `.3` 只通过 PF07993，`.4` 恢复 PF03015 与配对。两座均由 ambiguous 恢复为 high confidence。
- 野生二粒小麦 `TRIDC5BG010120.2` 的 PF00106 模型覆盖达到 0.687，但仍有相对参考的截短预警。保留 v0.3 的 high confidence 身份，蛋白模型仍待复核。
- `TRIDC2BG043370` 的 `.9` 与 `.4` 分别归入 SDR152C 与 SDR65C。两个蛋白的全局比对一致比例为 0.417，`.9` 的两项核心域覆盖均超过 0.98，`.4` 分别约为 0.36、0.50。原注释与搜索支持存在模型差异，真实家族功能仍需独立证据。

[救援证据与坐标](../comparison/isoform_rescue_candidates.tsv) · [家族冲突](../comparison/family_assignment_discordance.tsv) · [人工复核队列](../comparison/manual_review_queue.tsv)

完全相同的蛋白可作为下一步全异构体输入优化，结果须广播回每个原蛋白、转录本和基因座。建议先在原 v0.3 报告空间或与基线等价的条件下验证去重重放，再采用去重搜索。通用转录本模块只依赖官方 GFF3、CDS 和 Protein FASTA，可独立供其它植物家族使用。需按新注释提供者验证标记和 ID 关系。

[输入审计](Phase03BT_Input_Audit.md) · [转录本质量](Transcript_Quality_Audit.md) · [代表选择](Representative_Selection_Report.md) · [策略详表](Strategy_Comparison_Report.md) · [复现与交接](Phase03BT_Handoff.md)
""")
    report("Phase03BT_Handoff", f"""# Phase 03B-T 交接

在仓库根目录使用原 Phase 02 环境。新产物全部位于本阶段目录。生成的较大 TSV、FASTA 和运行缓存保留在本机，按下列命令可以重建。保留已经生成的 `input_manifest.tsv` 可直接核对历史文件。运行清单记录本次验收时 {verified} 个历史输入文件的 SHA-256 保持一致。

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
""")
    artifacts = {}
    for p in OUT.rglob("*"):
        if p.is_file() and p.name != "run_manifest.json" and "__pycache__" not in p.parts:
            artifacts[relative(p)] = dict(bytes=p.stat().st_size, sha256=sha256(p))
    dump(OUT / "run_manifest.json", dict(status="PARTIAL", execution_status="completed",
         generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
         species=list(SPECIES), snapshot_sha256=sha256(OUT / "config/v03_execution_snapshot.yaml"),
         historical_inputs_verified=verified, input_manifest_sha256=sha256(OUT / "input_manifest.tsv"),
         environment=read_json(OUT / "audit_environment.json"), search={s: read_json(
             SCREEN / NAMES[s] / "strategy_b_search/search_status.json") for s in SPECIES},
         comparison=read_json(COMPARISON / "comparison_receipt.json"), artifacts=artifacts))
    print(f"报告完成，复验 {verified} 个历史输入文件", flush=True)


if __name__ == "__main__":
    main()
