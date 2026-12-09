"""以实际归档和有限比对生成逐座人工审阅卡。"""
from collections import defaultdict
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from search_missing import emit, read_json, relative, require, tsv
from build_evidence import FOCUS, QUEUE
from evidence import present, yes


SHORT={"high_confidence":"高置信","probable":"可能","ambiguous":"争议","rejected":"排除","not_candidate":"无直接候选"}
MODES=("baseline","primary","control")
HIST="historical:783"
MAIN="Q42850"
DIFF_FAMILY=set(FOCUS[:2])


def state(identity,family):
    return f"{SHORT[identity]}／{family if present(family) else '家族未定'}"


def md(headers, rows):
    return "\n".join("| " + " | ".join(str(v).replace("|","\\|") for v in row)+" |"
                     for row in (headers,["---"]*len(headers),*rows))


def write(path,text):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(text.strip()+"\n",encoding="utf-8")


def best(rows):
    return max(rows,key=lambda r:(float(r["bitscore"]),-float(r["evalue"]),r["query_id"]),default={})


def by_locus(path):
    groups=defaultdict(list)
    for row in tsv(path):
        groups[row["species"],row["gene_id"]].append(row)
    return groups


def hsp_text(row):
    if not row:
        return "无达到 v0.3 同源门槛的对应参考 HSP"
    return (f'{row["query_id"]} 一致性 {float(row["pident"]):.1f}%，'
            f'参考／目标覆盖 {float(row["query_coverage"]):.1%}／{float(row["target_coverage"]):.1%}，'
            f'bit score {float(row["bitscore"]):.1f}')


def domains_text(rows, pid):
    scores={}
    for r in rows:
        if r["protein_id"]==pid and yes(r["passed"]) and r["profile_role"] in {"core","broad","confounder","FAR_component"}:
            model=r["model"]
            previous=scores.get(model)
            if not previous or float(previous["hmm_coverage"])<float(r["hmm_coverage"]):
                scores[model]=r
    return "、".join(f'{model} {r["protein_from"]}–{r["protein_to"]} aa，模型覆盖 {float(r["hmm_coverage"]):.1%}'
                   for model,r in sorted(scores.items())) or "无 GA 通过域"


def hmm_text(hmm,pid):
    findings=[]
    for model in ("B41","B43"):
        row=max((r for r in hmm if r["protein_id"]==pid and r["model"]==model),
                key=lambda r:float(r["domain_bits"]),default={})
        if row:
            findings.append(f'{model} 域分数 {float(row["domain_bits"]):.1f}、模型覆盖 {float(row["hmm_coverage"]):.1%}')
    return "。".join(findings) or "B41 和 B43 均无报告"


def recommend(gene, panels, members, hits, domains, hmm, negatives, trees):
    b,p,c=(panels[k] for k in MODES)
    pid=c["evidence_protein"]
    row=next(r for r in members if r["protein_id"]==pid)
    iso_only=all(p[k]==b[k]==c[k] for k in ("audited_identity","formal_family"))
    control_hit=best(r for r in hits if r["panel"]=="control" and r["protein_id"]==pid and
                     r["query_id"]==HIST and yes(r["v03_homology_gate_passed"]))
    main_hit=best(r for r in hits if r["panel"]=="primary" and r["protein_id"]==p["evidence_protein"] and
                  r["query_id"]==MAIN and yes(r["v03_homology_gate_passed"]))
    support=[f"独立对照来源蛋白 {pid}。{hsp_text(control_hit)}", f"归档域 {domains_text(domains,pid)}",
             f"主面板来源蛋白 {p['evidence_protein']}。{hsp_text(main_hit)}"]
    if not negatives:
        support.append("归档 v0.3 单条阴性与困难阴性在该座均无报告")
    for tree in trees:
        if tree["panel"] in ("primary","control") and yes(tree["supported"]):
            support.append(f'{tree["panel"]} 局部树 {tree["protein_id"]} 支持 '
                           f'{tree["candidate_family"]}（{float(tree["support"]):.3f}）')
    opposition=[f"共享面板为 {state(b['audited_identity'],b['formal_family'])}，最佳报告为 {b['best_positive']}",
                f"家族 HMM 仅辅助。{hmm_text(hmm,pid)}"]
    partial=[r["protein_id"] for r in members if r["cds_integrity"]!="complete" or
             r["model_integrity"] in ("suspected_truncated","incomplete_domain","possible_fusion")]
    if partial:
        opposition.append("需核查模型或 CDS 边界的蛋白 " + "、".join(partial))
    if negatives:
        opposition.append(f"归档报告 {len(negatives)} 条竞争同源 HSP，需核查其和 SDR 域的区间关系")
    if gene in DIFF_FAMILY:
        priority="P1_SDR7C_SDR73C"
        suggested_family="SDR73C 暂定，座级改名待审"
        suggested_identity="保留接纳，长异构体高置信"
        records=[f'{r["protein_id"]}（{float(r["support"]):.3f}）' for r in trees
                 if r["panel"]=="baseline" and r["candidate_family"]=="SDR7C" and yes(r["supported"])]
        require(records,f"{gene} 缺少预期的 SDR7C 反向证据")
        opposition.append("基准局部树支持 SDR7C 的蛋白 " + "、".join(records))
        uncertainty="核对长短异构体的同源区段、剪接与模型边界，再用跨簇锚点比较两组拓扑。"
    elif gene==FOCUS[2]:
        priority="P1_Hv_self_match"
        suggested_identity="保守保留可能成员"
        suggested_family="SDR73C 倾向，正式座级标签待审"
        opposition.append("排除 Q42850 精确自匹配后，主面板维持 probable／家族未定")
        uncertainty="异种历史参考提供非自匹配支持，但与 Q42850 同簇。仍需跨簇全长证据。"
    elif iso_only:
        priority="P3_isoform_only"
        suggested_identity="维持高置信 SDR"
        suggested_family="维持暂定 SDR73C"
        opposition.append("座级判定稳定，差异出现在部分异构体身份或家族证据")
        uncertainty="核对发生变化的异构体覆盖和注释完整性，确认模型后再用于家族树。"
    else:
        priority="P2_reference_sensitive"
        suggested_identity="维持接纳，暂列高置信 SDR"
        suggested_family="SDR73C 暂定"
        uncertainty=("确认代表蛋白的部分 CDS 或域边界，比较同座完整异构体及跨簇锚点。"
                      if row["cds_integrity"]!="complete" or row["model_integrity"]!="apparently_intact"
                      else "补齐跨簇全长锚点和校准证据后再确认正式家族。")
    return dict(priority=priority,recommended_identity=suggested_identity,recommended_family=suggested_family,
                supporting_evidence="。".join(support),opposing_evidence="。".join(opposition),
                uncertainty=uncertainty,human_review="pending")


def focus_report(recommendations, isoforms, hmms, align):
    lines=["# 优先复核三座",""]
    for gene,priority_members in (
        (FOCUS[0],("AET1Gv20441900.1","AET1Gv20441900.2","AET1Gv20441900.4","AET1Gv20441900.7")),
        (FOCUS[1],("TuG1812G0100001929.01.T01","TuG1812G0100001929.01.T02","TuG1812G0100001929.01.T03")),
        (FOCUS[2],("HORVU.MOREX.r3.1HG0047060.1",)),
    ):
        row=next(r for r in recommendations if r["gene_id"]==gene)
        info=isoforms[(row["species"],gene)]
        lines.extend([f"## {gene}","",f"**建议**　{row['recommended_identity']}。{row['recommended_family']}。","",
                      f"{row['supporting_evidence']}。","",f"{row['opposing_evidence']}。",""])
        vals=[]
        for pid in priority_members:
            cur=next(r for r in info if r["protein_id"]==pid)
            pair=next(r for r in align[(row["species"],gene)] if r["protein_id"]==pid and r["anchor"]==HIST)
            vals.append((pid,cur["length_aa"],cur["cds_integrity"],
                         f"{float(pair['identity_fraction']):.1%}，{float(pair['anchor_coverage']):.1%}",
                         hmm_text(hmms[(row["species"],gene)],pid)))
        lines.extend([md(("蛋白","长度","CDS","与大豆参考的 MSA 一致性、锚点覆盖","家族模型报告"),vals),""])
        if gene==FOCUS[0]:
            lines.extend([".2 与 .7 报告完整 CDS，共用一条 284 aa 蛋白序列，序列 SHA-256 相同。它们在 291 条基准的 SDR7C 局部树支持度为 1.000。"
                          "先比较 CDS 完整的 428 aa .1 和域更长的 .4，再核查短模式缺失的区段。"
                          ".3 的 74 aa 序列保留在证据包中，Q42850 对它的 HSP 参考覆盖约 12.2%，低于 v0.3 同源门槛。",""])
        elif gene==FOCUS[1]:
            lines.extend([".T02 为 284 aa，291 条面板局部树支持 SDR7C 的比例为 0.975。"
                          ".T01／.T03 为 395／397 aa，均有完整 CDS。两条长模型适合作为后续跨簇放置的起点，"
                          "短模型与长模型的比对留作并行核查。",""])
        else:
            nonself=[r for r in align[(row["species"],gene)] if r["anchor"] in {"P21218","Q8W3D9","historical:785"}]
            lines.extend(["Q42850 精确自匹配单列。原正式历史状态为高置信／SDR73C，本次建议供人工审阅。"
                          "其他非自身参考在本轮描述性比对中的表现如下。","",
                          md(("非自身参考","同源簇","对齐一致性","目标覆盖","参考覆盖"),
                             [(r["anchor"],r["anchor_cluster"],f"{float(r['identity_fraction']):.1%}",
                               f"{float(r['candidate_coverage']):.1%}",f"{float(r['anchor_coverage']):.1%}") for r in nonself]),"",
                          "P21218、Q8W3D9、historical:783 和 Q42850 同属一个簇。historical:785 属另一簇但只覆盖目标的一部分。"
                          "PF00106 提供超家族证据，B41 缺少充分留出校准。",""])
        lines.extend([row["uncertainty"],""])
    lines.extend(["## 保守位点与可比区段", "",
                  "AET1Gv20441900.1 的 TGASSGLG 位于 121–128 aa，大麦 .1 和乌拉尔图小麦 .T01 的同一基序均位于 88–95 aa。"
                  "三处均落在各自的 GA 通过 PF00106.32 域内。对应 YKDSK 分别位于 303–307、270–274 和 270–274 aa，"
                  "均落在该域报告区间之外。序列模式仅作人工检查线索。", ""])
    lines.append("[逐座复核](Phase03B22_Manual_Review_Report.md) · [域证据](pfam_far_domain_hits.tsv) · "
                 "[HMM 分数](family_hmm_hits.tsv) · [锚点比对摘要](alignment_pair_summary.tsv) · "
                 "[保守位点投影](candidate_conserved_site_projection.tsv) · [大麦自匹配回执](hv_exact_match_replay_check.tsv)")
    write(HERE/"Priority_Three_Loci.md","\n".join(lines))


def report():
    rec=read_json(HERE/"evidence_receipt.json")
    queue=list(tsv(QUEUE))
    panel=defaultdict(dict)
    for r in tsv(HERE/"locus_three_panel_results.tsv"):
        panel[r["stable_locus_key"]][r["panel"]]=r
    key=lambda r:(r["species"],r["gene_id"])
    iso=by_locus(HERE/"isoform_inventory.tsv")
    p_iso=defaultdict(dict)
    for r in tsv(HERE/"isoform_three_panel_results.tsv"):
        p_iso[r["species"],r["protein_id"]][r["panel"]]=r
    hits=by_locus(HERE/"positive_blast_hsps.tsv")
    domains=by_locus(HERE/"pfam_far_domain_hits.tsv")
    hmms=by_locus(HERE/"family_hmm_hits.tsv")
    negatives=by_locus(HERE/"competing_blast_hsps.tsv")
    trees=by_locus(HERE/"archived_local_tree_evidence.tsv")
    align=by_locus(HERE/"alignment_pair_summary.tsv")
    entries=[]
    for q in queue:
        k=key(q)
        group=panel[q["stable_locus_key"]]
        z=group["primary"]
        advice=recommend(q["gene_id"],group,iso[k],hits[k],domains[k],hmms[k],negatives[k],trees[k])
        base=dict(species=q["species"],gene_id=q["gene_id"],stable_locus_key=q["stable_locus_key"],
                  scientific_name=z["scientific_name"],cultivar=z["cultivar"],assembly_version=z["assembly_version"],
                  annotation_version=z["annotation_version"],chromosome=z["chromosome"],start=z["start"],end=z["end"],
                  strand=z["strand"],protein_ids="|".join(r["protein_id"] for r in iso[k]),
                  transcript_ids="|".join(r["transcript_id"] for r in iso[k]),isoform_count=len(iso[k]),
                  **{f"{m}_{field}":r[field] for m,r in group.items() for field in ("audited_identity","formal_family",
                   "family_confidence","evidence_protein","best_positive","best_supplemental")})
        path=HERE/"loci"/f"{q['species']}_{q['gene_id']}.md"
        base["review_card"]=relative(path)
        entries.append(base|advice)
        panel_table=md(("面板","SDR 身份／家族","证据蛋白","最佳阳性报告","困难阴性","异构体家族冲突"),
            [(mode,state(group[mode]["audited_identity"],group[mode]["formal_family"]),
              group[mode]["evidence_protein"],group[mode]["best_positive"],group[mode]["best_supplemental"],
              "有" if yes(group[mode]["isoform_family_conflict"]) else "无") for mode in MODES])
        iso_table=md(("原始蛋白 ID","转录本","长度","CDS 状态","基准","主面板","独立对照"),
            [(r["protein_id"],r["transcript_id"],r["length_aa"],r["cds_integrity"],*
              [state(p_iso[r["species"],r["protein_id"]][m]["identity_status"],
                     p_iso[r["species"],r["protein_id"]][m]["family_call"]) for m in MODES]) for r in iso[k]])
        write(path,f"""# {q['gene_id']} · {z['scientific_name']}

组装 {z['assembly_version']}。注释 {z['annotation_version']}。坐标 {z['chromosome']}:{z['start']}–{z['end']} ({z['strand']})。材料 {z['cultivar']}。

{panel_table}

## 现有异构体

{iso_table}

## 人工复核建议

**身份及家族**　{advice['recommended_identity']}。{advice['recommended_family']}。

**支持证据**　{advice['supporting_evidence']}。

**限制与反证**　{advice['opposing_evidence']}。

**待确认**　{advice['uncertainty']}

[三面板异构体](../isoform_three_panel_results.tsv) · [域覆盖](../pfam_far_domain_hits.tsv) · [HMM 分数](../family_hmm_hits.tsv) · [阳性 HSP](../positive_blast_hsps.tsv) · [竞争 HSP](../competing_blast_hsps.tsv) · [现有局部树](../archived_local_tree_evidence.tsv) · [比对与原 ID](../alignments/phylogeny_input_manifest.tsv) · [保守位点](../candidate_conserved_site_projection.tsv)
""")
    entries.sort(key=lambda r:(0 if r["gene_id"] in DIFF_FAMILY else 1,r["priority"],r["species"],r["gene_id"]))
    emit(HERE/"locus_review_recommendations.tsv",entries)
    focus_report(entries,iso,hmms,align)
    historical=list(tsv(HERE/"historical_17_locus_audit.tsv"))
    hist_table=md(("基因座","原变化原因","在 22 座内","复现身份","复现家族","复现最佳命中"),
       [(r["gene_id"],"阳性查询互换" if yes(r["prior_positive_reference_changed"]) else "困难阴性报告空间改变",
         "是" if yes(r["in_queue"]) else "否","一致" if yes(r["control_reproduces_prior_identity"]) else "有差异",
         "一致" if yes(r["control_reproduces_prior_family"]) else "有差异",
         "一致" if yes(r["control_reproduces_prior_positive_best"]) and yes(r["control_reproduces_prior_supplemental_best"]) else "有差异")
         for r in historical])
    write(HERE/"Historical_17_Review.md",f"""# Phase 03B-2.1 的 17 个变化座

7 座的变化源于阳性参考由 Q42850 换至 historical:783。10 座的变化源于普通小麦困难阴性报告空间由候选库调整为全蛋白组统计量。两类分别涉及 10 与 11 条异构体。逐条回查原始 HSP 的 query ID、位分与 E-value。17 座均重现 Phase 03B-2.1 对照所得身份和家族。

这 17 座有 {rec['historical_overlap']} 座已包含于 22 座人工队列。其余结果单列，保留历史变化原因与三套面板实际判定。

{hist_table}

[逐座历史结果](historical_17_locus_audit.tsv) · [逐异构体 HSP 对账](historical_17_isoform_causes.tsv)
""")
    rows=md(("物种","基因座复核卡","异构体","基准","主面板","独立对照","建议"),
        [(r["species"],f"[{r['gene_id']}](loci/{Path(r['review_card']).name})",r["isoform_count"],
          state(r["baseline_audited_identity"],r["baseline_formal_family"]),
          state(r["primary_audited_identity"],r["primary_formal_family"]),
          state(r["control_audited_identity"],r["control_formal_family"]),r["recommended_family"]) for r in entries])
    write(HERE/"Phase03B22_Manual_Review_Report.md", f"""# Phase 03B-2.2 人工复核证据包

**22 座复核准备完成，待人工确认。** 证据包包括 {rec['isoforms']} 条官方蛋白异构体及三套面板的逐异构体判定。两处 SDR7C → SDR73C 改判及大麦精确自匹配座置于队列首位。

{rows}

## 首要结论

- **AET1Gv20441900 和 TuG1812G0100001929.01** 的长异构体有同区段核心域和通过 v0.3 门槛的 SDR73C 参考同源。部分短异构体保留基准局部树支持 SDR7C 的反向证据。建议保留 SDR 接纳，长异构体暂列 SDR73C，座级正式标签待审。
- **HORVU.MOREX.r3.1HG0047060** 排除精确自匹配后，大豆 historical:783 在既有 BLAST 输出中与其官方蛋白 74.25% 一致，两侧覆盖均为 100%。描述性比对中水稻 Q8W3D9 与拟南芥 P21218 也支持非自身相似性；二者与 historical:783、Q42850 同一历史簇。跨簇参考 historical:785 只覆盖部分目标。建议保守保留为可能成员，SDR73C 作为待审家族假设。
- SDR73C B41 缺少充分留出校准，SDR7C B43 的留出得分重叠。域分数和覆盖保留作辅助证据。22 座的统一口径负向 HSP 表为空，部分蛋白仍有模型或 CDS 边界预警。

除这三座外，17 座在扩展面板中由可能／家族未定变为高置信／SDR73C，建议保留接纳并暂列 SDR73C。TRITD1Av1G110120 和 TRITD1Bv1G108510 三套面板的座级身份与家族一致，仅有异构体层面的变化。三条低于原同源门槛的 Q42850 命中保留原始证据，建议不采纳为身份或家族升级依据。

## 比对、保守位点与树输入

交付官方原始 FASTA、原始 ID 与对齐标识映射、一次 {rec['alignment']['alignment_sequences']} 条序列的限定 MAFFT 比对，以及 {rec['alignment']['tree_ready_sequences']} 条代表蛋白和参考锚点的对齐输入。序列清单单列 CDS 完整性、模型状态和参考簇。Q42850 原序列用于精确匹配追踪，树准备集合以大麦候选序列保留一次。

保守列按小参考面板、同源簇去冗余及已有观察方法统计，提供对齐列与官方蛋白位点映射。辅因子样和 YxxxK 样基序同时记录原坐标及 GA 域包含关系。这些是序列区段证据，家族边界与酶活仍需独立证据。新增计算限于已知序列的局部比对。

## 17 个历史变化座

7 座为阳性参考互换，10 座为困难阴性统计空间变化。全部对回原始 HSP 最佳命中，并重现独立对照的历史记录。{rec['historical_overlap']} 座与 22 座人工队列重叠。

[优先三座深查](Priority_Three_Loci.md) · [历史 17 座复核](Historical_17_Review.md) · [逐座建议 TSV](locus_review_recommendations.tsv) · [三条弱命中](three_unqualified_hits_review.tsv) · [代表蛋白与锚点对齐](alignments/phylogeny_alignment.fasta) · [比对 ID 清单](alignments/phylogeny_input_manifest.tsv) · [使用说明](README.md)
""")
    write(HERE/"README.md","""# 人工复核证据包使用说明

从逐座报告进入 22 张复核卡。每张卡包括物种、组装、基因及异构体关系、三面板、建议身份与家族、反向证据和剩余问题。17 个历史变化座以另一张索引逐条核对。

- [原始异构体映射](isoform_inventory.tsv)、[基因座三面板](locus_three_panel_results.tsv)、[异构体三面板](isoform_three_panel_results.tsv)
- [阳性 HSP](positive_blast_hsps.tsv)、[竞争 HSP](competing_blast_hsps.tsv)、[Pfam／FAR](pfam_far_domain_hits.tsv)、[家族 HMM](family_hmm_hits.tsv)、[B41 与 B43 校准](SDR73C_SDR7C_model_calibration.tsv)
- [现有局部树](archived_local_tree_evidence.tsv)、[限定比对](alignments/bounded_alignment.fasta)、[锚点比对摘要](alignment_pair_summary.tsv)、[簇去冗余保守位点](reference_conserved_columns.tsv)、[候选位点映射](candidate_conserved_site_projection.tsv)、[基序模式](motif_observations.tsv)
- [官方蛋白 FASTA](alignments/review_proteins_official.fasta)、[参考来源与版本](alignments/reference_anchor_manifest.tsv)、[树输入序列](alignments/phylogeny_sequences.fasta)、[树输入 ID 及状态](alignments/phylogeny_input_manifest.tsv)

从仓库根目录使用原 Phase 02 解释器。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$d = 'projects/SDR/phase03b22/manual_review'
& $py -B -X utf8 "$d/build_evidence.py"
& $py -B -X utf8 "$d/review_report.py"
& $py -B -X utf8 "$d/verify_package.py"
```

官方 FASTA 保留原序列和 ID。对齐输入只移除末尾终止符，内部星号在比对时用 X 表示。保守列从 1 开始，以 bounded_alignment.fasta 为坐标。树准备比对从同一 MSA 选列并剔除全空列，树输入和保守位点表的列号各自独立。局部树结果来自已有重放回执。建议列等待人工接受、修订或驳回。

[输入摘要](input_manifest.tsv) · [测试和输出校验](run_manifest.json)
""")
    print(f"输出 {len(entries)} 张逐座卡片、17 座历史说明和优先 3 座报告",flush=True)


if __name__=="__main__":
    report()
