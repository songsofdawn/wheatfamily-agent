"""汇总已核验的筛查、审计、数据集与运行凭证。"""
from datetime import datetime, timedelta, timezone

from stage import (A, B1, NEW, OUT, ROOT, SPECIES, SNAPSHOT, dump, emit, fasta_records, git, indexed, read_json,
                   relative, report, require, sha256, tsv, verify_inputs)
from evidence import STATUSES, yes
from integrate import AUDIT, COMPARISON, DATASETS, INTEGRATION
from benchmark_dedup import BENCH


DISPLAY = {"Ta":"普通小麦","Td":"硬粒小麦","Tdic":"野生二粒小麦","Tu":"乌拉尔图小麦","Aet":"粗山羊草","Hv":"大麦","Sc":"黑麦"}


def md(headers,rows):
    return "\n".join("| "+" | ".join(str(v) for v in row)+" |" for row in (headers,["---"]*len(headers),*rows))


def fmt(value):
    return f"{int(value):,}"


def baseline_reference_comparison():
    rows = []
    for a,b in (("expanded_blast","expanded_positive"),("negative_blast","v03_negative"),("hard_negative","supplemental_negative")):
        old = dict((h[0],s) for h,s in fasta_records(A/"runs"/a/"blast_queries.fasta"))
        new = dict((h[0],s) for h,s in fasta_records(OUT/"config"/f"{b}.fasta"))
        common = old.keys()&new.keys()
        rows.append(dict(ta_cohort=a,other_species_cohort=b,ta_queries=len(old),other_queries=len(new),
                         shared_ids=len(common),shared_ids_with_exact_sequence=sum(old[p]==new[p] for p in common),
                         only_ta=";".join(sorted(old.keys()-new.keys())) or "NA",
                         only_other_species=";".join(sorted(new.keys()-old.keys())) or "NA"))
    emit(COMPARISON/"historical_reference_panel_comparison.tsv",rows)
    return rows


def field_dictionary():
    spec = [
        ("stable_locus_key","物种|组装 accession|官方基因 ID","基因座及异构体"),
        ("cross_species_sequence_id","物种|组装 accession|官方蛋白 ID，CDS 输出另加 |CDS","异构体及 FASTA"),
        ("representative_protein_id","Phase 03B-T 注释优先级选出的通用代表","基因座"),
        ("original_evidence_protein","原 v0.3 基因座汇总的来源蛋白","基因座"),
        ("evidence_protein_id","与家族标签一致的接纳异构体优先，再按 v0.3 身份、家族和模型证据选择","基因座"),
        ("exact_sequence_group","按官方大写氨基酸序列计算的物种内 SHA-256 组，保留所有星号","异构体"),
        ("shared_search_id","实际搜索目标 ID。采用原始全异构体时等于原蛋白 ID","异构体"),
        ("original_identity_status","来源阶段的原 v0.3 身份调用","基因座"),
        ("audited_identity_status","同口径困难阴性叠加后的身份","基因座"),
        ("phase03a1_identity_status","普通小麦历史审计结论","基因座"),
        ("identity_status","原单异构体 v0.3 判定。审计身份另存于座级字段","异构体"),
        ("SDR_family","可报告的正式编号家族。座级冲突留 NA，原调用及争议候选另存","基因座及异构体"),
        ("family_confidence","家族证据层级，独立于 SDR 身份","基因座及异构体"),
        ("historical_family_group","保留原命名的历史参考分组","基因座及异构体"),
        ("isoform_conflict","同座已接纳异构体存在不同家族调用","基因座"),
        ("model_integrity","结构域覆盖、截短、融合或注释模型完整性类别","基因座及异构体"),
        ("pfam_evidence","模型:目标起止:模型覆盖:域分数:通过门槛","异构体"),
        ("hmm_evidence","模型:目标起止:序列分数:域分数:通过门槛","异构体"),
        ("blast_sdr","最佳正参考:百分比一致性:参考覆盖:目标覆盖:位分:期望值:目标起止","异构体"),
        ("blast_v03_negative","同一格式的 v0.3 阴性 HSP","异构体"),
        ("blast_supplemental_negative","同一格式的困难阴性 HSP","异构体"),
        ("source_record_id","精确关联来源证据表的蛋白 ID","异构体"),
        ("non_SDR_conflict","至少一个异构体具有非 SDR 竞争域或优势竞争性参考","基因座及异构体"),
        ("bounded_comparison","有额外家族复核或相符的 v0.3 局部树证据，且归属和模型无主要冲突","基因座"),
        ("evidence_fasta_eligible","身份已接纳、家族有标签、CDS 完整且无重要竞争或模型异常","基因座"),
    ]
    emit(INTEGRATION/"field_dictionary.tsv",[dict(field=k,meaning=v,scope=s) for k,v,s in spec])


def handoff(figs):
    report("Phase03B2_Handoff",f"""# Phase 03B-2 交接

新增 Td、Tu、Sc 使用原 Phase 03B-1 冻结配置。Ta、Aet、Tdic、Hv 复用归档证据。困难阴性及异构体冲突保留审计来源。未完成的独立验证和家族争议留在人工复核队列。

## 数据入口

- [基因座名录](../integration/Triticeae_SDR_gene_catalog.tsv)和[异构体证据](../integration/Triticeae_SDR_isoform_evidence.tsv)
- [严格比较](../datasets/strict_comparison_set.tsv)、[暂定接纳](../datasets/provisional_accepted_set.tsv)、[争议与待补漏](../datasets/unresolved_candidate_set.tsv)和[纳入原因](../datasets/dataset_membership_audit.tsv)
- [家族成员矩阵](../comparison/family_provisional_accepted_matrix.tsv)、[家族存在状态](../comparison/family_presence_status_matrix.tsv)和[亚基因组分布](../comparison/subgenome_family_distribution.tsv)
- [证据 FASTA](../integration/sequences/Triticeae_SDR_evidence_proteins.fasta)、[证据 CDS](../integration/sequences/Triticeae_SDR_evidence_CDS.fasta)和[跨物种序列 ID](../integration/sequences/sequence_id_mapping.tsv)
- [人工复核队列](../audit/remaining_manual_review_queue.tsv)和[外群基准入口](../integration/outgroup_benchmark_index.tsv)

## 重放

从仓库根目录调用原 Phase 02 Windows Python 环境。搜索回执和大文件保留在本机，完整的本阶段引擎输出按目标和快照摘要复用。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$stage = 'projects/SDR/phase03b2'
& $py -B -X utf8 "$stage/stage.py" freeze
& $py -B -X utf8 "$stage/benchmark_dedup.py"
& $py -B -X utf8 "$stage/stage.py" preflight
& $py -B -X utf8 "$stage/stage.py" screen
& $py -B -X utf8 "$stage/audit_members.py"
& $py -B -X utf8 "$stage/integrate.py"
& $py -m pip install --target "$stage/runs/plot_deps" "matplotlib=={figs['matplotlib']}"
& $py -B -X utf8 "$stage/figures/plot.py"
& $py -B -X utf8 "$stage/test_runner.py" base phase02c phase03b1 phase03bt phase03b2
& $py -B -X utf8 "$stage/publish.py"
```

优先使用严格集合的稳定 ID 对应证据蛋白及 CDS，再按每个家族的证据状态扩大工作集。普通小麦的历史参考差异、SDR108E/SDR115E、SDR93E、蛋白边界不完整的模型和未定位座应带入后续分析。若进一步评估精确去重，需控制搜索报告空间并核对原始同分 HSP、域与分类。

[输入摘要](../input_manifest.tsv) · [执行快照](../config/v03_execution_snapshot.yaml) · [阶段运行清单](../run_manifest.json) · [测试结果](../test_results.json)
""")


def publish():
    ref_diff = baseline_reference_comparison()
    field_dictionary()
    by_sid = indexed(tsv(COMPARISON/"species_SDR_summary.tsv"),"species")
    datasets = read_json(DATASETS/"dataset_manifest.json")["datasets"]
    test = read_json(OUT/"test_results.json")
    figures = read_json(OUT/"figures/figure_manifest.json")
    require(test["all_suites_run"] and all(r["exit_code"]==0 for r in test["suites"]),"存在未通过的回归测试")
    require(len(figures["files"])==24,"图表及对应 TSV 尚未完整生成")
    n_inputs = verify_inputs()
    require(all(by_sid[s]["searched_proteins"]==by_sid[s]["official_protein_isoforms"] for s in SPECIES),"搜索覆盖未通过")
    coverage = {r["species"]:r for r in tsv(OUT/"search_coverage.tsv")}
    gate = read_json(BENCH/"production_decision.json")
    stages = dict(screening_status="COMPLETE",integration_status="COMPLETE",
                  dedup_equivalence_status=gate["dedup_equivalence_status"],
                  biological_validation_status="PARTIAL",family_catalog_status="PROVISIONAL")
    genes = list(tsv(INTEGRATION/"Triticeae_SDR_gene_catalog.tsv"))
    iso = list(tsv(INTEGRATION/"Triticeae_SDR_isoform_evidence.tsv"))
    require(len(genes)==sum(int(r["candidate_loci"]) for r in by_sid.values())
            and len({r["cross_species_sequence_id"] for r in iso})==len(iso),"整合计数不一致")
    presence = list(tsv(COMPARISON/"family_presence_status_matrix.tsv"))
    confident = [r["family"] for r in presence if all(r[s]=="confident_detected" for s in SPECIES)]
    only_provisional = [r["family"] for r in presence if "provisionally_detected" in [r[s] for s in SPECIES] and
                        "confident_detected" not in [r[s] for s in SPECIES]]
    conflict = {(r["species"],r["gene_id"]) for r in tsv(AUDIT/"isoform_family_conflict_audit.tsv")}
    rescue = {(r["species"],r["gene_id"]) for r in tsv(AUDIT/"isoform_specific_member_audit.tsv")}
    negative = list(tsv(AUDIT/"hard_negative_audit.tsv"))
    changes = sum(1 for _ in tsv(AUDIT/"classification_changes.tsv"))
    unresolved = len({(r["species"],r["gene_id"]) for r in tsv(AUDIT/"remaining_manual_review_queue.tsv")})
    basic = md(("物种","编码基因座","搜索蛋白","候选座","高置信","可能","争议","排除","有暂定成员的正式编号家族"),
               [(f"{DISPLAY[s]} {s}",*(fmt(by_sid[s][f]) for f in ("coding_genes","searched_proteins","candidate_loci",
                  *STATUSES,"formal_numbered_families"))) for s in SPECIES])
    new_table = md(("新增物种","原高置信","原可能","原争议","原排除","统一审计排除","非代表接纳证据座","异构体家族冲突座","模型预警"),
        [(s,*[fmt(by_sid[s][k]) for k in ("original_high_confidence","original_probable","original_ambiguous","original_rejected","rejected")],
          sum(sp==s for sp,_ in rescue),sum(sp==s for sp,_ in conflict),fmt(by_sid[s]["model_anomaly_loci"])) for s in NEW])
    common_table = md(("队列","Ta 查询","其余六种查询","相同 ID 且序列相同","Ta 独有","其余六种独有"),
                      [(r["other_species_cohort"],r["ta_queries"],r["other_queries"],r["shared_ids_with_exact_sequence"],
                        r["only_ta"],r["only_other_species"]) for r in ref_diff])
    normalized = md(("物种","每千编码座候选","每千座暂定接纳","每千座高置信","平均蛋白异构体","P95"),
                    [(s,*[f"{float(by_sid[s][k]):.2f}" for k in ("candidate_per_1000","accepted_per_1000",
                      "high_confidence_per_1000","coding_protein_isoform_mean")],by_sid[s]["coding_protein_isoform_p95"])
                     for s in SPECIES])
    strict, provisional, disputed = (datasets[k]["loci"] for k in
                                      ("strict_comparison_set","provisional_accepted_set","unresolved_candidate_set"))
    report("Triticeae_Integration_Report",f"""# 七物种麦族 SDR 数据库

{basic}

候选座用物种、官方组装及基因 ID 唯一索引。基因表 {len(genes):,} 行，异构体表 {len(iso):,} 行，覆盖这些候选座全部关联蛋白。原始身份、统一审计身份、家族证据和模型完整性分别登记。普通小麦的历史审计叠加另存一列。拟南芥和水稻只建立历史基准索引。

## 原始运行的参考查询

{common_table}

六种材料使用 Phase 03B-1 同一参考集合。普通小麦沿用 Phase 03A 全蛋白组原始分类，正参考队列有一条交换，两个阴性队列序列一致。普通小麦补充阴性的目标为全体候选座异构体，其余六种使用全蛋白组。比较时保留报告搜索空间及注释体系差异。

## 家族证据与分母

{normalized}

七种均达到高置信身份与充分家族证据的编号为 **{'、'.join(confident)}**。仅获得暂定归属的家族为 **{'、'.join(only_provisional)}**。SDR108E/SDR115E 的参考竞争与异构体分歧仍存在。SDR93E 保留校准限制。注释深度和模型长度差异应随比较结果一并解释。

正式家族矩阵同座只计一次。争议矩阵可按多个家族假设计数。限定比较矩阵使用 Phase 03A.1 已留存的额外家族复核或相符的 v0.3 局部树证据。亚基因组按各组装的主染色体映射，未定位座单列。未检出状态仅描述当前输入及流程。

## 下游集合

| 集合 | 基因座 | 用途 |
|---|---:|---|
| A 严格比较 | {strict:,} | 高置信、家族有充分支持、蛋白与 CDS 完整，适于限定家族比较。 |
| B 暂定接纳 | {provisional:,} | v0.3 高置信与可能座，适于描述和敏感性分析。 |
| C 争议与待补漏 | {disputed:,} | 争议座及 B 中需要复核异构体、家族、非 SDR 竞争或模型的座。 |

序列集合独立保存接纳异构体、按异构体置信层级拆分的序列、争议及排除队列的直接检出蛋白、注释代表、证据蛋白及配套 CDS。严格集合属于暂定接纳集合，部分暂定座同时进入待补漏队列。具有重要家族竞争的座保留逐异构体标签，排除在证据分析 FASTA 之外。

[基因座名录](../integration/Triticeae_SDR_gene_catalog.tsv) · [异构体证据](../integration/Triticeae_SDR_isoform_evidence.tsv) · [字段字典](../integration/field_dictionary.tsv) · [序列映射](../integration/sequences/sequence_id_mapping.tsv) · [家族存在矩阵](../comparison/family_presence_status_matrix.tsv) · [108E/115E 边界](../comparison/SDR108E_SDR115E_boundary_evidence.tsv) · [数据集清单](../datasets/dataset_manifest.json)
""")
    trials = indexed(tsv(BENCH/"dedup_equivalence_summary.tsv"),"species")
    delta_hsp = sum(int(r["new_hits"])-int(r["missing_hits"]) for r in tsv(BENCH/"dedup_module_comparison.tsv")
                    if r["module"] in {"expanded_positive","v03_negative","supplemental_negative"})
    ae,hv = trials["Aet"],trials["Hv"]
    report("Phase03B2_Report",f"""# Phase 03B-2 七物种统一筛查与数据库交付

**筛查与整合 COMPLETE。生物学验证 PARTIAL，家族名录 PROVISIONAL。** 七种麦族材料的全异构体证据已归并为 **{len(genes):,} 个候选基因座**，其中暂定接纳 **{provisional:,} 座**，严格比较 **{strict:,} 座**。

{basic}

## 精确去重与正式搜索

大麦全蛋白试验由 {fmt(hv['a_targets'])} 条折叠为 {fmt(hv['b_targets'])} 条，粗山羊草专项面板由 {ae['a_targets']} 条折叠为 {ae['b_targets']} 条。所有原始异构体与基因座关联均可恢复。两个试验的候选和座级分类一致，但在原生统计空间，BLAST 报告 HSP 合计净增 {delta_hsp} 条，HMM 的报告域和 E-value 有变化。大麦有一个异构体的最佳 SDR 参考变化。所有模块正式搜索仍采用原始全异构体。

粗山羊草配对试验的搜索耗时为 {ae['a_seconds']} 和 {ae['b_seconds']} 秒。大麦全量历史为 {hv['a_seconds']} 秒，去重实测为 {hv['b_seconds']} 秒。大麦基线为历史计时。

## 新增物种与统一审计

{new_table}

新物种的代表缺口来自同一全异构体检索结果内的代表蛋白子集。Phase 03B-T 的 72 座非代表接纳证据和 7 座家族冲突已重新对回原始序列与注释。七物种共 {len(conflict)} 座保留已接纳异构体家族冲突。统一困难阴性审计考察 {len(negative)} 座，改变 {changes} 座的身份。普通小麦历史 32 座困难阴性结论全部重现。人工复核队列包含 {unresolved} 个独立座。

七物种均有高置信身份与足够家族证据的是 {'、'.join(confident)}。家族边界与蛋白模型仍有未决证据。三个明确定义的数据集可分别用于限定家族比较、全局描述和争议复核。自动证据复核已经执行，独立专家及实验验证仍待开展。

## 验收

共 {test['passed']} 项测试通过，{test['failed']} 项失败，{test['errors']} 项错误。复验 {n_inputs:,} 个历史输入文件。生成 8 组 SVG、PNG 及绘图 TSV。

[去重实测](Dedup_Equivalence_Report.md) · [物种质控](Species_Input_QC_Report.md) · [困难阴性审计](Cross_Species_Negative_Audit_Report.md) · [数据库口径](Triticeae_Integration_Report.md) · [图表](Figure_Index.md) · [后续交接](Phase03B2_Handoff.md)
""")
    handoff(figures)
    plots = sorted(p for p in (OUT/"figures").glob("0*.svg"))
    report("Figure_Index","\n".join(["# 描述性图表","",*(f"- [{p.stem} 矢量图](../figures/{p.name}) · "
           f"[PNG 预览](../figures/{p.stem}.png) · [绘图数据](../figures/{p.stem}.tsv)" for p in plots)]))
    receipts = {s:read_json(ROOT/r["command_receipt"]) for s,r in coverage.items()}
    for sid in ("Aet","Tdic","Hv"):
        receipts[sid] = read_json(B1/"runs"/sid/"search_status.json")
    receipts["Ta"] = {"source":relative(A/"run_manifest.json"),"scope":"historical_full_proteome_v03",
                      "target_proteins":int(by_sid["Ta"]["searched_proteins"]),"reference_comparison":ref_diff}
    environment = read_json(OUT/"environment.json")
    artifacts = {}
    for p in OUT.rglob("*"):
        parts=p.relative_to(OUT).parts
        if not p.is_file() or {"runs","work","__pycache__"} & set(parts) or p.name=="run_manifest.json":
            continue
        artifacts[relative(p)]=dict(bytes=p.stat().st_size,sha256=sha256(p))
    manifest = dict(**stages,overall_status="PARTIAL",execution_status="completed",protocol="v0.3_provisional",
         generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
         initial_commit=environment["commit"],current_commit=git("rev-parse","HEAD"),reference_species=list(SPECIES),
         new_species=list(NEW),snapshot_sha256=sha256(SNAPSHOT),historical_inputs_sha256=sha256(OUT/"input_manifest.tsv"),
         verified_historical_files=n_inputs,engine_versions=environment["versions"],search=receipts,
         figures=figures,tests=test,datasets=datasets,candidate_loci=len(genes),catalog_isoforms=len(iso),artifacts=artifacts)
    dump(OUT/"run_manifest.json",manifest)
    print(f"交付 {len(genes):,} 座，复验 {n_inputs:,} 个历史文件，归档 {len(artifacts):,} 个产物",flush=True)


if __name__=="__main__":
    publish()
