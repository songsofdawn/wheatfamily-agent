"""用验收后的运行表生成中文先导报告。"""

from collections import Counter
from statistics import median
from pilot_common import *


def write(name,doc):
    (OUT/name).write_text(doc.strip()+"\n",encoding="utf8")


def val(value,n=5):
    return f"{float(value):.{n}g}" if value not in (NA,"",None) else "NA"


def report_a():
    evidence = get("pair_source_evidence")
    registry = get("normalized_pair_registry")
    version = get("version_reconciliation")
    tree = get("tree_sensitive_pair_audit")
    strict = [r for r in registry if r["strict_04D"]=="True"]
    summary = Counter(r["relationship_04D"] for r in strict)
    by_family = Counter(r["family"] for r in strict if r["layer"]=="A")
    table_rows = "\n".join(f"| {label} | {n} |" for label,n in summary.items())
    totals = Counter(r["status"] for r in version if r["cohort"]=="strict")
    provisional = {v:[r for r in version if r["cohort"]=="provisional" and r["relationship_"+v]!=NA]
                   for v in ("04D","04A")}
    changed = [r for r in registry if r["relationship_changed"]=="True"]
    p_details = "\n".join(f"| {v} | {len(recs)} | {sum(r['both_models_qc']=='True' for r in recs)} |" for v,recs in provisional.items())
    changed_rows = "\n".join(f"| {r['pair_id']} | {r['gene_id_a']} × {r['gene_id_b']} | "
                             f"{r['relationship_04A_strict']} | {r['relationship_04D']} |" for r in changed)
    qty = Counter(r["pair_eligibility"] for r in strict if r["layer"]=="A")
    write("Phase05C_1A_Report.md",f"""
# Phase 05C-1A 配对证据整合

**COMPLETE。** 第 20 次提交 {BASE}。从 04A/04D 的配对、复制、A/B/D 配对表重建 {len(evidence)} 条证据记录，与 05B 交接表逐端点及分类一致。无方向 stable_locus_key 去重得到 {len(registry)} 个唯一生物学候选座对，其中 {sum(r['both_models_qc']=='True' for r in registry)} 对两端模型 QC 通过。原始行号、方向、队列、组装和历史分类在[证据表](pair_source_evidence.tsv)，按座对连接至[登记表](normalized_pair_registry.tsv)。

| 核心暂定主表 | 座对 | 两端模型通过 |
| --- | ---: | ---: |
{p_details}

04D 严格主表有 {len(strict)} 对且两端模型 QC 全部通过。04A 严格主表 {totals['shared_stable']+totals['classification_change']} 对均存在于 04D。04D 独有 {totals['04D_only']} 对，{totals['classification_change']} 个共有座对分类变化。

| 座对 | 原始座 ID | 04A | 04D |
| --- | --- | --- | --- |
{changed_rows}

## 04D 严格三层

| 原关系 | 唯一座对 |
| --- | ---: |
{table_rows}

A 层四家族双侧候选按 SDR114C、SDR117E、SDR119C、SDR368C 分别有 {', '.join(str(by_family[f]) for f in FAMILIES)} 对。根据同谱系更近拷贝与 80/95 双高支持分割复算，有 {qty['E_tree_competitor_review']} 对需 E 树竞争复核；{qty['group_or_bilateral_evidence_review']} 对需组或双侧证据复核；{qty['homology_candidate_pair_QC_pending']} 对进入配对级 QC 候选。E 树关系复核单列，保留历史分类。

27 个树敏感座对包括多拷贝复核 13、树不一致 4、共线正交候选 8、亚基因组同源候选 1、近端候选 1。历史 T 与 E、直接双叶状态、支持度、距离、竞争成员和锚点均已连接。9 个 A 层保持候选，1 个 B 层保留为复制候选，17 个 C 层保留复核。已对全部 1,568 对复算 E 树竞争状态，SDR368C 使用 E/T 序列一致的归档树。[27 对证据](tree_sensitive_pair_audit.tsv) · [审计状态](pair_eligibility.tsv)

## 复制与拷贝保留入口

04D 严格的 40 条串联和 83 条近端候选形成 44 个同染色体连接簇。2 条 SDR117E 片段候选保留成对证据。串联要求同谱系基因顺序距离为 1，近端为 2–10；超出局部规则且有双侧锚点的同谱系记录可进入片段候选。各边保留碱基距离、锚点、染色体和组装。连接簇及边数用于证据登记，事件次数仍未判定。[复制登记](duplication_candidate_registry.tsv) · [连接簇](duplication_cluster_evidence.tsv)

04A 槽位保留检出或暂定检出、窗口未检出、缺注释候选、多拷贝、不可判定和不适用。04D 区域复核与 04E 独立坐标和侧翼锚点作叠加层。当前为投影来源记录，正式分母要按可交叉核验的候选组及目标谱系窗口去重，并核查检测充分性。[槽位证据](copy_slot_evidence.tsv) · [槽位描述计数](copy_slot_state_summary.tsv)
""")


def report_b():
    pairs = get("pilot_pair_selection")
    seq = get("sequence_mapping_audit")
    qc = get("codon_alignment_qc")
    e = [r for r in qc if r["scenario"]=="E"]
    status = Counter(r["pair_codon_qc"] for r in e)
    families = Counter(r["family"] for r in pairs)
    qmap = {r["pair_id"]:r for r in e}
    listed = "\n".join(f"| {r['pair_id']} | {r['family']} | {r['gene_id_a']} × {r['gene_id_b']} | "
                       f"{r['selection_reasons']} | {qmap[r['pair_id']]['effective_codons']} | "
                       f"{min(float(qmap[r['pair_id']][k]) for k in ('coverage_A','coverage_B')):.3f} |" for r in pairs)
    write("Phase05C_1B_Report.md",f"""
# Phase 05C-1B 密码子比对先导

**COMPLETE。** 24 个唯一座对在估算前固定，四家族样本数分别为 {', '.join(str(families[f]) for f in FAMILIES)}。目的性抽样覆盖跨种、Ta 三种亚基因组组合、硬粒小麦 A/B、串联、近端、两条片段、四个焦点关系、三条版本变更、树变化、高相似及低相似和暂定独有诊断。抽样只使用既有关系、座级模型和历史序列证据。[名单](pilot_pair_selection.tsv) · [抽样规则](pilot_selection_rules.md) · [冻结指纹](selection_freeze.json)

{len(seq)} 个官方模型逐一核对组装、蛋白、CDS、transcript、原始序列与 05B 指纹。38 个 E 模型中 37 个同时与冻结 FASTA 一致。暂定独有的 TRITD4Av1G208900.1 缺冻结 FASTA 记录，从同版官方文件提取并用 05B-3 指纹、CDS 重建和翻译对账。另有两个 R 和一个 T 模型。完整 CDS 原样保留，仅在分析副本中去掉已核查的末端终止密码子。[序列对账](sequence_mapping_audit.tsv)

MAFFT v7.526 使用蛋白全局迭代比对、单线程。36/36 场景回译通过，缺口为 3 nt，去缺口 CDS 恢复原处理序列，翻译恢复同一官方蛋白。E 场景中 {status['main_grid_pass']} 个达到 150 密码子及双端 0.80；{status['diagnostic_grid_only']} 个只达到诊断下限；{status['below_grid']} 个低于预设下限。R/T 和共享区域的 12 个附加场景中有 10 个达到对应估算下限。P1572 的 E 最小覆盖 0.647，两个共同区间低于 0.70，完整 R 可作技术诊断。共同区域需在三序列及两套配对的同一残基坐标同时支持。[逐场景 QC](codon_alignment_qc.tsv) · [九档门槛](codon_filter_sensitivity.tsv)

| 编号 | 家族 | 原始座 ID | 选择依据 | E 有效密码子 | E 最小覆盖 |
| --- | --- | --- | --- | ---: | ---: |
{listed}
""")


def report_c():
    rates = get("pairwise_rates")
    all_starts = get("codeml_all_initializations")
    e = [r for r in rates if r["scenario"]=="E"]
    focal = [r for r in e if r["focal_id"]!=NA]
    methods = ("CODEML_F3x4","PAML_YN00","Biopython_NG86")
    stat = get("rate_method_comparison")
    agreement = {m:Counter(r["ratio_agreement"] for r in stat if r["scenario"]=="E" and r["method"]==m)
                 for m in methods[1:]}
    comparing = "\n".join(f"| {m} | {agreement[m]['within_twofold']} | {agreement[m]['more_than_twofold']} | "
                           f"{agreement[m]['unavailable']} |" for m in methods[1:])
    totals = "\n".join(f"| {m} | {sum(r['method']==m for r in e)} | "
                        f"{sum(r['method']==m and r['Ka_Ks']!=NA for r in e)} | "
                        f"{sum(r['method']==m and r['scientific_rate_qc']=='usable_pilot_rate' for r in e)} |" for m in methods)
    focal_e = "\n".join(f"| {r['focal_id']} | {r['method']} | {val(r['dN'])} | {val(r['dS'])} | {val(r['Ka_Ks'])} |"
                        for r in focal)
    focal_t = "\n".join(f"| {r['focal_id']} | {r['scenario']} | {r['effective_codons']} | {val(r['dN'])} | "
                        f"{val(r['dS'])} | {val(r['Ka_Ks'])} |"
                        for r in get("focal_SDR117E_rates") if r["scenario"]!="E" and r["method"]==methods[0])
    inspected = [r for r in get("rate_uncertainty") if r["type"]=="codon_column_resample"]
    boot = "\n".join(f"| {r['pair_id']} | {r['ratio_estimable']}/{r['replications']} | {val(r['dS_q025'])}–{val(r['dS_q975'])} | "
                     f"{val(r['Ka_Ks_q025'])}–{val(r['Ka_Ks_q975'])} |" for r in inspected)
    a_rates = [r for r in e if r["layer"]=="A" and r["method"]==methods[0]]
    report = f"""
# Phase 05C-1C Ka/Ks 方法先导

**COMPLETE。** 33 个比对场景（23 个 E、10 个异构体或共同比对场景）各运行 3 个方法，保存 99 个方法级结果。CODEML 共 {len(all_starts)} 次运行（含 {sum(r['getSE']=='0' for r in all_starts)} 次边界重试），按同一比对的最高似然选记录，同时登记初值跨度。程序版本为 PAML 4.10.10。CODEML 使用 runmode=-2、CodonFreq=2、自由 κ/ω，YN00 使用标准遗传密码、各对独立频率、无额外路径加权。NG86 使用 Biopython 1.88。CODEML 有 method 2 输出时取较高精度 dN、dS 和近似 SE。对标准误阶段遇边界退出的初值，在独立目录关闭 SE 重试，保留失败日志。完全相同序列的比值仍不可估。[PAML 官方版本](https://github.com/abacus-gene/paml/releases/tag/v4.10.10) · [YN00 手册](https://github.com/abacus-gene/paml/wiki/yn00) · [Biopython 方法说明](https://biopython.org/docs/1.88/api/Bio.Align.analysis.html)

## 23 个 E 场景

| 方法 | 实际估算对 | 可输出比值 | 无本轮诊断标记 |
| --- | ---: | ---: | ---: |
{totals}

A 层 11 个先导均进入估算，{sum(r['scientific_rate_qc']=='usable_pilot_rate' for r in a_rates)} 个 CODEML 结果无诊断标记。其余层选入了重复 CDS 和深分化等技术诊断。进入估算说明比对已合格，率的可解释性另行判断。

7 对可比较 CDS 完全一致，保留原估算值而比值记 NA。CODEML 可在这类场景返回极小正 dS 的参数下界，YN00 和 NG86 返回零。Ta/Td 7A 一对非零但低 dS。P1192、P2031 的 CODEML dS 分别为 5.844 和 10.352，YN00 同样触发高 dS，P2031 的 NG86 给出饱和哨兵。高 dS 为诊断风险指标，受密码子信息、模型和比对共同影响。

| 对照 CODEML | 比值差不超过 2 倍 | 超过 2 倍 | 至少一法无比值 |
| --- | ---: | ---: | ---: |
{comparing}

逐对表保留 dN、dS 和 Ka/Ks 的实际差值。PAML YN00 在 16 对共有比值中 15 对与 CODEML 相差不超过 2 倍。NG86 在部分低分化和高分化对更敏感，作为诊断对照。结果为目的性样本，不能外推四家族选择压力分布。[逐对方法结果](pairwise_rates.tsv) · [差值](rate_method_comparison.tsv) · [边界和失败](estimation_failures.tsv) · [候选 dS 阈值](rate_threshold_sensitivity.tsv)

## SDR117E 四焦点 E 结果

| 关系 | 方法 | dN | dS | Ka/Ks |
| --- | --- | ---: | ---: | ---: |
{focal_e}

| 关系 | 异构体场景 | 有效密码子 | CODEML dN | CODEML dS | CODEML Ka/Ks |
| --- | --- | ---: | ---: | ---: | ---: |
{focal_t}

Td 7A 完整 T 为 .1，完整 E 为 .8。对比双方共同的 478 个密码子后，Ta/Td 7A 的 dS 和比值仍对模型敏感，两种模型的 dS 均低于 0.01。Td 内部 4A/7A 的差值较小。Ta/Td 4A 比较区 CDS 完全一致，比值不可估计。AABB 共存证据继续来自历史树、局部共线和独立组装证据。Ka/Ks 或树枝长度不足以确定绝对复制年代、正选择、方向与供体。

## 不确定度与下一轮判断

对四个焦点 E 比对用固定种子 31523、100 次密码子列重抽样做 NG86 方法诊断。以下为经验 2.5%–97.5% 分位，Ka/Ks 区间用可估计重采样项。CODEML 和 YN00 的 SE、初值似然跨度及失败比例均保留。

| 座对 | 可估计重采样 | dS 区间 | Ka/Ks 区间 |
| --- | ---: | ---: | ---: |
{boot}

技术结果支持下一轮分批配对 QC 及估算，先筛关系和比对再确定有效分母。候选口径使用 ≥150 有效密码子、两端 ≥0.80、0.01≤dS<2 并核查可辨同义信息、参数边界与方法差异。正式估算等待新阶段授权，分析规则见[拟冻结方案](Phase05C_Full_Analysis_Protocol.md)。

[SDR117E 全部场景](focal_SDR117E_rates.tsv) · [异构体配对](isoform_rate_sensitivity.tsv) · [不确定度](rate_uncertainty.tsv) · [逐次初值](codeml_all_initializations.tsv)
"""
    write("Phase05C_1C_Report.md",report)


def main():
    report_a()
    report_b()
    report_c()
    write("Phase05C_Pilot_Report.md","""
# Phase 05C-1 先导总报告

**05C-1A COMPLETE，05C-1B COMPLETE，05C-1C COMPLETE。** 本地与远端均以第 20 次提交 841b60782436e04251279076e69dc25051db9d4f 为基准。阶段科研整体仍为 PARTIAL。

从 04A/04D 重建 9,720 条证据、2,690 个唯一座对，2,053 对两端模型合格。04D 严格候选 1,568 对按同源、复制、复核分为 521/125/922 对。27 个已有树直接分割变化的候选均完成独立证据对账。进一步审计逐一检查了 04D 严格配对的 E 树近邻和竞争分割。

24 对完成 E 密码子比对。23 对进入 E 速率先导，10 个补充场景用于异构体诊断。CODEML、YN00、NG86 都已实际执行。E 场景中，7 对因可比较 CDS 相同保留不可估比值；Ta/Td 7A 的 E dS 为 0.00895；两条深分化诊断边显示高 dS。Ta、Td 内部 4A/7A 两条片段候选的 E 模型 CODEML dN/dS 为 0.194、0.164。可用结论限于对应模型与比对，AABB 共存继续引用历史树和邻域证据。

[1A 配对证据](Phase05C_1A_Report.md) · [1B 比对先导和完整名单](Phase05C_1B_Report.md) · [1C 速率估算](Phase05C_1C_Report.md) · [三组图及逐图数据](figure_index.tsv) · [方法和 05C-2 交接](Phase05C_Handoff.md) · [验收](Validation_Report.md)
""")
    write("Phase05C_Handoff.md","""
# Phase 05C-2 交接

本轮完成 04D/04A 版本对账、24 对目的性先导和三种率估算方法复核。技术上可为下一阶段分批启动配对级 QC。全量速率估算等待新增授权和主分析集合、过滤口径的确认。

- [A/B/C 和暂定补充登记](normalized_pair_registry.tsv)保留完整座键、组装、模型 ID 和哈希。A 层 394 对优先进入配对 QC，其余待 E 树竞争或组/双侧证据复核。B 层按复制类别、局部连接簇与独立片段候选报告。C 层保留为关系敏感性。04A 比较使用同一组装、队列与配对过滤。
- [复制簇](duplication_cluster_evidence.tsv)和[槽位原始证据](copy_slot_evidence.tsv)可用于核对历史事件候选及可比较保留分母。正式槽位分析需处理同组重复投影、目标谱系多拷贝与版本独立证据。七种单参考组装的检出及未检出限定于样本。
- [序列及配对资格](pair_eligibility.tsv)、[异常](estimation_failures.tsv)和[速率阈值网格](rate_threshold_sensitivity.tsv)明确分开模型级资格、两端回译、关系可信度与速率可估计。后续按同源组或局部复制簇汇总，报告不同档位及方法的一致性。低 dS、饱和与候选正选择线索保持诊断层。Td 7A 的 .8 主结果和 .1 诊断及共同区间同时保留。

[拟冻结规则](Phase05C_Full_Analysis_Protocol.md) · [先导总报告](Phase05C_Pilot_Report.md)
""")


if __name__=="__main__":
    main()
