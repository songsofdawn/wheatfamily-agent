"""从结果表写正式英文 Results 和阶段交接。"""

from formal_compute import *


def write(name,content):
    (HERE/name).write_text(content.strip()+"\n",encoding="utf8")


def fmt(x,n=3):
    return f"{float(x):.{n}f}" if x not in ("",NA,None) else "NA"


def main():
    coverage = {(r["analysis_batch"],r["family"]):r for r in load("rate_coverage_summary")}
    a,b,rev,c,p = [coverage[k,"all"] for k in ("A_priority","B","A_review","C","P_sensitivity")]
    cv = {r["cohort"]:r for r in load("cohort_sensitivity_summary")}
    vr = {(r["cohort"],r["version"],r["history_relationship_group"]):r for r in load("version_sensitivity_summary")}
    slots = next(r for r in load("copy_retention_summary") if (r["family"],r["target_species"])==("all","all"))
    dup = {r["family"]:r for r in load("duplication_family_summary") if r["species"]=="all"}
    gs = {(r["family"],r["metric"]):r for r in load("family_rate_summary") if r["unit"]=="group_median"}
    bio = {(r["relationship"],r["metric"]):r for r in load("relationship_rate_summary") if r["unit"]=="group_or_cluster"}
    method = {(r["method"],r["analysis_batch"],r["metric"]):r for r in load("rate_method_summary")}
    yn = method["PAML_YN00","A_priority_formal","Ka_Ks"]
    ys = method["PAML_YN00","A_priority_formal","dS"]
    cluster_n = sum(int(r["rate_pairs"])>0 for r in load("duplication_cluster_summary"))
    focal = {(r["focal_id"],r["scenario"]):r for r in load("focal_SDR117E_integrated_evidence")
             if r["evidence_kind"]=="rate" and r["method"]=="CODEML_F3x4"}
    codon = [r for r in load("focal_Td7A_common_codon_audit") if r["E_T_synonymous_change"]=="True"]
    filters = [int(r["rates"]) for r in load("rate_filter_sensitivity") if r["analysis_batch"]=="A_priority" and r["family"]=="all"]
    lineup = [r for r in load("species_lineage_rate_summary") if r["metric"]=="Ka_Ks"]
    family_rows = "\n".join(f"| {f} | {coverage['A_priority',f]['formal_qualified']} / {coverage['A_priority',f]['model_QC']} | "
        f"{gs[f,'dS']['n']} | {fmt(gs[f,'dN']['median'],4)} | {fmt(gs[f,'dS']['median'],4)} | {fmt(gs[f,'Ka_Ks']['median'],4)} |"
        for f in FAMILIES)
    b_rows = []
    for k,label in (("tandem_paralog_candidate","Tandem"),("proximal_paralog_candidate","Proximal"),
                    ("segmental_paralog_candidate","Segmental")):
        r = bio[k,"Ka_Ks"]
        b_rows.append(f"| {label} | {r['qualified_pairs']} / {r['estimated_pairs']} | {r['qualified_units']} | "
                      f"{fmt(bio[k,'dN']['median'],4)} | {fmt(bio[k,'dS']['median'],4)} | {fmt(r['median'],4)} |")
    b_table = "\n".join(b_rows)
    stats = "\n".join(f"| {r['analysis_batch']} | {r['model_QC']} | {r['alignment_completed']} | {r['main_alignment']} | "
                     f"{r['estimate_run']} | {r['finite_ratio']} | {r['formal_qualified']} |" for r in (a,b,rev,c,p))
    changes = "\n".join(f"- 共同区第 {r['common_codon_index']} 列：Ta 7A 第 {r['partner_aa_position']} 位 {r['Ta7A']}，"
                f"Td .8 第 {r['evidence_aa_position']} 位 {r['Td7A_E']}，Td .1 第 {r['alternate_aa_position']} 位 {r['Td7A_T']}。" for r in codon)
    write("Manuscript_Results_Phase05C.md",f"""
# Results

## Duplication candidates across the four SDR families

The strict cohort contained 125 candidate duplication edges (40 tandem, 83 proximal and two segmental), involving {dup['all']['unique_participating_loci']} of {dup['all']['strict_denominator']} loci. Local edges formed 44 connected clusters. SDR114C accounted for {dup['SDR114C']['candidate_pairs']} edges and involved {dup['SDR114C']['unique_participating_loci']} of {dup['SDR114C']['strict_denominator']} strict loci in {dup['SDR114C']['local_clusters']} local clusters. SDR117E accounted for {dup['SDR117E']['candidate_pairs']} edges and {dup['SDR117E']['local_clusters']} clusters. Both segmental candidate edges occurred in SDR117E. Historical event counts remain unresolved, including the extent to which the focal segments in bread and durum wheat reflect shared ancestry. [Figure A](figures/Figure_A_duplication.svg) · [Family counts](duplication_family_summary.tsv) · [Clusters](duplication_cluster_summary.tsv)

## Homoeologous copy representation

Complete A/B/D representation in bread wheat occurred in 12 strict and 15 provisional candidate groups. The A/B counts were 7 and 12 in durum wheat and 5 and 15 in wild emmer. Across seven references, {slots['raw_source_rows']} historical and overlay records were reconciled into {slots['evidence_units']} audit units, including records without a resolved physical target. Among {slots['comparable_detected_slots']} verified reciprocal detected slots, {slots['strict_detected']} had a strict detection and {slots['provisional_only_detected']} had a provisional-only detection. Separately, {slots['searched_no_detection_unconfirmed_slot']} searched units lacked a detected target and a verified reciprocal slot. These observations describe representation in the sampled reference assemblies. The ancestral-copy retention fraction remains undetermined. [Figure B](figures/Figure_B_homoeolog_representation.svg) · [Detection audit](copy_slot_detection_audit.tsv)

## Coding-sequence divergence

Of 394 priority homology pairs, {a['main_alignment']} passed the main alignment criteria and {a['formal_qualified']} met the formal rate criteria, representing {a['formal_qualified_groups']} of {a['initial_candidate_groups']} candidate orthogroups. Family medians of the within-group ratios were consistent with average constraint in the compared coding regions. The comparison is descriptive because groups contributed unequally, families contained only two to eight informative groups and the retained estimates span {len({r['species_pair'] for r in lineup})} material-pair combinations and {len({r['lineage_pair'] for r in lineup})} lineage-pair strata. [Figure C](figures/Figure_C_coding_divergence.svg) · [Group medians](family_rate_summary.tsv) · [Lineage strata](species_lineage_rate_summary.tsv)

| Family | Rate-qualified / priority pairs | Orthogroups | dN | dS | dN/dS |
| --- | ---: | ---: | ---: | ---: | ---: |
{family_rows}

Of 125 strict duplication candidates, {b['estimate_run']} were estimated and {b['formal_qualified']} met the formal rate criteria. Qualified local edges occupied {cluster_n} connected clusters. Local rates below are medians across relation-specific cluster medians; segmental comparisons retain the candidate pair as the unit. Different relation classes sample overlapping evolutionary histories and different divergence ranges. [Relationship summaries](relationship_rate_summary.tsv)

| Relationship | Qualified / estimated | Contributing units | dN | dS | dN/dS |
| --- | ---: | ---: | ---: | ---: | ---: |
{b_table}

## Sensitivity to detection, relationship definition and rate filtering

The priority set contained {a['comparable_CDS_equal']} pairs with identical compared CDS segments and {a['low_dS']} estimated pairs with positive dS below 0.01. Historical protein identity had a median of {a['retained_median_identity']}% in the formal-rate subset and {a['excluded_median_identity']}% in the estimated pairs that did not pass the formal filters. Thus the formal rate distribution is conditional on sequence comparability and recoverable synonymous variation. Within the qualified priority set, {yn['ratio_within_twofold']}/{yn['both_finite_ratio']} comparable YN00 and CODEML ratios agreed within a factor of two. Pair-level rank correlations between methods were {fmt(yn['spearman_rho'])} for dN/dS and {fmt(ys['spearman_rho'])} for dS. [Method comparison](rate_method_summary.tsv) · [Filter bias](shallow_divergence_and_filtering.tsv)

Under the same numerical criteria, historical strict A-type relations yielded {vr['strict','04A','A']['formal_pairs']} rate-qualified edges in 04A and {vr['strict','04D','A']['formal_pairs']} in 04D, including review candidates outside the prespecified priority set. Of the model-eligible pairs exclusive to the provisional pair set, {cv['provisional_only_endpoint']['model_QC']} involved at least one provisional-only locus and {cv['provisional_strict_endpoints']['model_QC']} had two strict endpoints. The rate-qualified priority yield ranged from {min(filters)} to {max(filters)} across the threshold grid. [Version summary](version_sensitivity_summary.tsv) · [Cohort summary](cohort_sensitivity_summary.tsv) · [Figure S1](figures/Figure_S1_filter_sensitivity.svg)

## SDR117E 4A/7A in the AABB lineage

The 4A and 7A focal relationships retained the same-chromosome splits across the archived, single-isoform, paired-mask and family-wide replacement analyses. Bilateral local collinearity and the independent assembly evidence support coexistence of the configurations by the AABB stage. Within-material CODEML dN/dS was {fmt(focal['Ta_4A_7A','E']['Ka_Ks'])} in bread wheat and {fmt(focal['Td_4A_7A','E']['Ka_Ks'])} in durum wheat, consistent with average constraint in the compared coding regions. Shared ancestry may underlie both comparisons. The compared Ta/Td 4A CDS segments were identical, leaving the ratio undefined. Cross-material 7A dS was {fmt(focal['Ta_Td_7A','E']['dS'],5)} for Td isoform .8 and {fmt(focal['Ta_Td_7A','T']['dS'],5)} for .1. On the common 478-codon region, the corresponding ratios were {fmt(focal['Ta_Td_7A','E_common']['Ka_Ks'])} and {fmt(focal['Ta_Td_7A','T_common']['Ka_Ks'])}, both with dS below 0.01. We identified {len(codon)} synonymous codon difference between the Td isoforms in the shared region. The origin, donor, direction, breakpoint and absolute date of the focal configuration remain unresolved. [Figure D](figures/Figure_D_SDR117E_focal.svg) · [Integrated evidence](focal_SDR117E_integrated_evidence.tsv) · [Codon audit](focal_Td7A_common_codon_audit.tsv)
""")
    write("Phase05C_2A_Report.md",f"""
# Phase 05C-2A 全量配对质控及进化速率

394 个优先 A、125 个 B、127 个待复核 A、922 个 C、485 个 P 层模型合格座对分别处理。待复核 A 中 93 对仍有 E 树竞争，34 对仍缺同源组或双侧关系支持，均继续作为诊断层。

| 层 | 模型合格 | 比对完成 | 主比对合格 | 执行估算 | 有限比值 | 正式数值 QC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
{stats}

优先 A 中 {a['low_dS']} 对低 dS、{a['zero_dS']} 对 dS 零值、{a['high_dS']} 对高 dS、{a['comparable_CDS_equal']} 对比较区完全相同。标签允许重叠。正式数值 QC 与历史关系资格分开。

[逐对资格](formal_pair_eligibility.tsv) · [比对QC](codon_alignment_qc.tsv) · [估算](pairwise_rates.tsv) · [异常](rate_estimation_failures.tsv) · [A复核](A_review_decisions.tsv)
""")
    write("Phase05C_2B_Report.md",f"""
# Phase 05C-2B 复制与拷贝检出

复核 40 条串联、83 条近端和 2 条片段候选，含 44 个局部连接簇，共涉及 {dup['all']['unique_participating_loci']} 个严格座。{cluster_n} 个局部连接簇具有正式质量合格速率。

3939 条来源归并为 {slots['evidence_units']} 个核查单元。{slots['comparable_detected_slots']} 个槽通过唯一目标、双侧证据、同号及互惠检出验证，其中 {slots['strict_detected']} 个严格检出，{slots['provisional_only_detected']} 个仅暂定检出。{slots['searched_no_detection_unconfirmed_slot']} 个已搜索未检出的单元缺确证的互惠物理槽。候选组共现见图 B，真实祖先拷贝保留率仍不可判定。

[复制边](duplication_pair_registry.tsv) · [复制簇](duplication_cluster_summary.tsv) · [槽位检测](copy_slot_detection_audit.tsv) · [来源核对](copy_slot_reconciliation.tsv)
""")
    write("Phase05C_2C_Report.md",f"""
# Phase 05C-2C 组级统计和敏感性

优先 A 质控后 {a['formal_qualified']} 对来自 {a['formal_qualified_groups']} 个组。先求组内中位数，再按家族比较；分开保留每个材料对和谱系组合。组样本较少，按描述性结果与重采样区间呈现。

| 家族 | 合格/优先座对 | 有效组 | dN | dS | Ka/Ks |
| --- | ---: | ---: | ---: | ---: | ---: |
{family_rows}

过滤网格对应优先对 {min(filters)}–{max(filters)}。保留者与被滤者的历史蛋白身份中位数分别为 {a['retained_median_identity']}% 和 {a['excluded_median_identity']}%。04A/04D 对相同序列复用结果，严格/暂定的重叠配对不作为独立重复。已验证的焦点与高风险异构体诊断沿用先导估算。共同 478 密码子的直接核验如下。

{changes}

[组级统计](family_rate_summary.tsv) · [材料及谱系](species_lineage_rate_summary.tsv) · [方法诊断](rate_method_summary.tsv) · [阈值网格](rate_filter_sensitivity.tsv) · [版本](version_sensitivity_summary.tsv) · [队列](cohort_sensitivity_summary.tsv) · [异构体](isoform_rate_sensitivity.tsv)
""")
    write("Phase05C_2D_Report.md","""
# Phase 05C-2D 投稿材料

英文 Methods 与 Results 对应 4 组正文图和 1 组补充图。图件包括 SVG、320 dpi PNG、英文图注及逐图数据。陈述矩阵附实际样本、证据等级及使用边界。近邻研究采用既有资料和必要的原始文献核对。

[Results](Manuscript_Results_Phase05C.md) · [Methods](Manuscript_Methods_Phase05C.md) · [陈述矩阵](Manuscript_Claim_Evidence_Phase05C.tsv) · [论文定位](Novelty_and_Paper_Positioning.md) · [图表](figure_index.tsv) · [图注](Figure_Legends.md)
""")
    claims = [
        ("FC01","RQ2","SDR114C 的严格复制候选边最多",f"{dup['SDR114C']['candidate_pairs']}/125 边","125 边，44 局部簇","候选关系",
          "duplication_family_summary.tsv","A","同版严格分母","独立事件数未定","正文"),
        ("FC02","RQ3","七参考材料的互惠检出槽及队列组成",f"严格 {slots['strict_detected']}、仅暂定 {slots['provisional_only_detected']}",
          slots["comparable_detected_slots"],"已验证互惠检出","copy_slot_detection_audit.tsv","B","暂定检出单列","祖先保留不可判","正文"),
        ("FC03","RQ1","比较区的组级 dN/dS 与平均约束相容",f"{a['formal_qualified']} 对",
          a["formal_qualified_groups"],"模型与比较区限定","family_rate_summary.tsv","C","家族有效组数不均","不能归因到家族固有选择压力","正文"),
        ("FC04","RQ4","速率筛选影响近期分化的代表性",f"保留蛋白身份中位 {a['retained_median_identity']}%，被滤 {a['excluded_median_identity']}%",
          a["estimate_run"],"描述性条件比较","rate_coverage_summary.tsv","S1","过滤/版本/队列网格","不能外推至全部候选","正文"),
        ("FC05","RQ4","4A/7A 共存获树、共线及组装支持","4A/7A 同号分割保留，7A 模型有低 dS 敏感性",
          "4 个焦点座","多来源计算证据","focal_SDR117E_integrated_evidence.tsv","D","单替换、整组替换及共同密码子",
          "供体、方向、机制和年代未定","正文"),
        ("FC06","RQ3","参考窗口是否支持祖先拷贝丢失","无确认的缺位祖先槽",0,"证据不足",
          "copy_slot_exceptions.tsv","B","04D/04E 叠加","未检出窗不推导真实丢失","仅限制"),
    ]
    fields = ("claim_id","research_question","scientific_claim","observed_result","effective_n","evidence_grade",
              "primary_table","figure","sensitivity","limitation","placement")
    tsv("Manuscript_Claim_Evidence_Phase05C",[dict(zip(fields,r,strict=True)) for r in claims])
    receipt = load_json(HERE/"compute_receipt.json")
    state = "COMPLETE" if receipt["completed_QC"]==2053 and not receipt["exceptions"] else "PARTIAL"
    write("Phase05C_Final_Report.md",f"""
# Phase 05C 总报告

基准 {BASELINE}。05C-2A **{state}**，05C-2B、05C-2C、05C-2D **COMPLETE**。历史基因组、鉴定规则、配对证据及树均为只读。阶段工作结束，项目继续进行表达和整稿。

正式配对处理覆盖 {receipt['completed_QC']} 个模型合格座对。优先 A 有 {a['formal_qualified']} 对/{a['formal_qualified_groups']} 组通过正式速率条件，B 层有 {b['formal_qualified']} 对。敏感性层分别交付。复制候选为 125 条边及 44 个局部连接簇，拷贝证据得到 {slots['comparable_detected_slots']} 个互惠检出槽。SDR117E 4A/7A 形成完整的树、局部共线、结构和速率证据链。

[2A 估算](Phase05C_2A_Report.md) · [2B 复制与拷贝](Phase05C_2B_Report.md) · [2C 统计](Phase05C_2C_Report.md) · [2D 投稿材料](Phase05C_2D_Report.md) · [Phase 05D 启动](Phase05D_Data_Feasibility.md) · [验收](Validation_Report.md)
""")
    write("Phase05C_Final_Handoff.md","""
# Phase 05C 最终交接

Phase 05C 的正式分子进化、复制和拷贝证据已进入论文图表与英文草稿。Phase 05D 已启动 Ta 公共表达和实验功能参照对账。下一步仅补充能可靠接到论文主线的结果，并转入论文撰写与整稿。基因级 TPM 按组织与时期作描述，别名映射和同源拷贝歧义保留。阶段仍未确认的祖先保留率、断点、供体和功能边界随正文和补充材料传递。

## 长期执行原则

目标为严谨、完整、高效地完成麦族 SDR 比较基因组学和分子进化研究，形成符合学术规范、可以投稿的原创论文。优先完成标准而必要的分析，复用已验收的数据和流程，采用成熟方法。新增验证针对影响核心表述的实际问题，保证数据真实且可复现。优先形成科研图表、统计、Methods 和 Results。

质量达到合理要求即结束对应阶段。阴性结果、不确定结果和非核心限制如实登记。研究范围由既定路线与论文问题决定。当前无需扩大创新性论证、文献查新或投稿竞争力评估。05D 完成必要的表达和功能证据后直接推进论文撰写。

[总报告](Phase05C_Final_Report.md) · [规则](Phase05C_2_Analysis_Rules.md) · [英文 Results](Manuscript_Results_Phase05C.md) · [英文 Methods](Manuscript_Methods_Phase05C.md) · [05D 启动](../../phase05d/expression/Phase05D_Entry_Report.md)
""")


if __name__=="__main__":
    main()
