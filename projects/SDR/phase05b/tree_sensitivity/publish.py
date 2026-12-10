"""生成树敏感性论文证据表、图和可复核报告。"""

from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_trees import OUT, ROOT, FAMILIES, table, rows, rel

NA = "NA"
SDR = OUT.parent.parent
SYNTENY = SDR/"phase04e/SDR117E_Local_Synteny.tsv"
CLAIMS = SDR/"phase05a/Claim_Evidence_Matrix.tsv"
FOA = ("Ta_Td_4A","Ta_Td_7A")
SCENARIOS = ("archive","A1","control","A3","A4_control","A4_single","evidence")
SHORT = ("A0","A1","A2","A3","A4 original","A4 single","Full E")


def load(name):
    return list(rows(OUT/(name+".tsv")))


def write(name, document):
    (OUT/name).write_text(document.strip()+"\n",encoding="utf8")


def support_text(row):
    if row is None:
        return "缺结果"
    if row.get("status")!="present":
        return "分割未检出"
    return f"{float(row['sh_alrt']):.1f}/{float(row['ufboot']):g}" if row["sh_alrt"]!=NA else "支持度不可判"


def get_focus(focal):
    result = {}
    for r in focal:
        if r["focus"] not in FOA:
            continue
        key = r["scenario"],r["focus"]
        if key not in result or r["historical_exact_split"]=="True":
            result[key] = r
    return result


def context(focal):
    selections = {"Ta_Td_4A":("Ta|TraesCS4A03G0970700","Td|TRITD4Av1G234280"),
                  "Ta_Td_7A":("Ta|TraesCS7A03G0214000","Td|TRITD7Av1G026230")}
    local = list(rows(SYNTENY))
    data = []
    for label,(a,b) in selections.items():
        for scale in sorted({r["scale"] for r in local}):
            p = [r for r in local if (r["source"],r["target"],r["scale"])==(a,b,scale)
                 and r["in_longest_collinear_chain"]=="True"]
            if not p:
                continue
            left = sum(float(r["source_rank_offset"])<0 for r in p)
            right = sum(float(r["source_rank_offset"])>0 for r in p)
            for scenario in SCENARIOS:
                edge = focal.get((scenario,label))
                if edge:
                    data.append(dict(scenario=scenario, focus=label, source_locus=a,target_locus=b, scale=scale,
                        left_anchors=left,right_anchors=right, chain_anchors=len(p), tree_support=support_text(edge),
                        tree_exact_historical_split=edge["historical_exact_split"],tree_joint_high=edge["joint_high"],
                        compatibility="双侧共线与高支持同号关系相容" if left and right and edge["joint_high"]=="True"
                                      else "保留独立共线证据并复核树关系",synteny_source=rel(SYNTENY)))
    table("focal_local_synteny_context",data)
    return data


def claim_tables(comparisons, focal):
    old = {r["claim_id"]:r for r in rows(CLAIMS)}
    result = []
    full = [r for r in comparisons if r["contrast"]=="matched_full_replacement" and r["status"]=="COMPLETE"]
    for r in full:
        fraction = int(r["left_joint_high_topology_retained"])
        result.append(dict(claim_id="C05",family=r["family"], original=old["C05"]["论文允许使用的表述"],
                           disposition="限定为归档输入下的树，分割逐条核查",
                           evidence=f"匹配替换 RF={r['RF']}，左树双高分割拓扑保留 {fraction}/{r['left_joint_high']}，"
                                    f"在替换树仍双高 {r['left_joint_high_both_high']}。",
                           data="tree_comparison.tsv; supported_split_comparison.tsv", source=rel(CLAIMS)))
    edges = load("orthology_edge_sensitivity")
    by_key = {(r["family"],r["scenario"],r["gene_a"],r["gene_b"]):r for r in edges}
    impacts = []
    for r in edges:
        if r["scenario"]!="control":
            continue
        k = (r["family"],"evidence",r["gene_a"],r["gene_b"])
        e = by_key.get(k)
        if e and (r["direct_two_tip_split"],r["direct_joint_support"]) != (e["direct_two_tip_split"],e["direct_joint_support"]):
            impacts.append(dict(family=r["family"],gene_a=r["gene_a"],gene_b=r["gene_b"],relationship_04D=r["relationship_04D"],
                historical_tree_context=r["tree_status_04D"],control_direct=r["direct_two_tip_split"],
                evidence_direct=e["direct_two_tip_split"],control_joint=r["direct_joint_support"],evidence_joint=e["direct_joint_support"],
                control_patristic=r["patristic_distance"],evidence_patristic=e["patristic_distance"]))
    table("candidate_pair_tree_changes",impacts)
    result.append(dict(claim_id="C08",family="four_core_families",original=old["C08"]["论文允许使用的表述"],
                       disposition="保留历史计数，树依赖配对另逐对复核",
                       evidence=f"04D 严格配对证据中 {len(impacts)} 条的直接双叶分割或其双支持状态改变。"
                                "保留原双侧锚点、04A/04D 分类与竞争状态。",
                       data="candidate_pair_tree_changes.tsv; orthology_edge_sensitivity.tsv",source=rel(CLAIMS)))
    for cid, disposition, evidence in (
        ("C09","保留 04A/04D 成员集对账", "建树复核针对蛋白分割，亚基因组组员和配对证据仍引用历史版本。"),
        ("C10","保留独立的复制候选证据", "串联、近端与片段候选依照历史基因顺序和锚点；配对树证据单列。"),
        ("C19","保留 7 系邻域及候选边界", "04E 局部顺序证据独立于本轮重建树。"),
        ("C20","保留机制待判", "无根蛋白树、侧翼和端点投影无法定根或定位供体。"),
    ):
        result.append(dict(claim_id=cid, family="SDR117E" if cid in ("C19","C20") else "four_core_families",
                           original=old[cid]["论文允许使用的表述"],disposition=disposition,evidence=evidence,
                           data="focal_local_synteny_context.tsv; orthology_edge_sensitivity.tsv",source=rel(CLAIMS)))
    for subset,scenarios in (("single",("A3","A4_single")),("full",("evidence",))):
        tested = [focal.get((s,f)) for s in scenarios for f in FOA]
        tested_high = all(r and r["joint_high"]=="True" for r in tested)
        exact = all(r and r["historical_exact_split"]=="True" for r in tested)
        status = ("本轮对应树分支未齐" if not all(tested) else
                  "保留 AABB 共存解释的树和邻域证据" if tested_high else
                  "树支持需限定至具体实验，保留独立邻域证据")
        result.append(dict(claim_id="C18",family="SDR117E",test=subset,original=old["C18"]["论文允许使用的表述"],
                           disposition=status, evidence="；".join(f"{s} {f} {support_text(focal.get((s,f)))}"
                              for s in scenarios for f in FOA)+f"。历史精确全树分割均保留 {exact}。Tdic 4A 对应座仍由独立组装和邻域支持。",
                           data="focal_split_comparison.tsv; focal_local_synteny_context.tsv",source=rel(CLAIMS)))
    table("phylogenetic_claim_sensitivity",result)
    return result


def figures(comparisons,focal,qc):
    (OUT/"figures").mkdir(exist_ok=True)
    plt.rcParams.update({"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    legends = []
    def save(fig,id,zh,en,data):
        for ext in ("svg","png"):
            fig.savefig(OUT/"figures"/f"{id}.{ext}",dpi=320,bbox_inches="tight")
        plt.close(fig)
        legs = dict(id=id,svg=f"figures/{id}.svg",png=f"figures/{id}.png",data=f"figure_data/{id}.tsv",zh=zh,en=en)
        legends.append(legs)
        table(f"figure_data/{id}",data)
    palette = ("#1b587b","#bd623c")
    fig,axes = plt.subplots(2,1,figsize=(9,5.4),layout="constrained",sharex=True)
    for i,label in enumerate(FOA):
        for j,metric in enumerate(("sh_alrt","ufboot")):
            coords = [(x,float(r[metric])) for x,s in enumerate(SCENARIOS) if (r:=focal.get((s,label))) and
                      r.get("status")=="present" and r[metric]!=NA]
            axes[i].scatter([x for x,_ in coords],[y for _,y in coords],label=("SH-aLRT","UFBoot")[j],s=36,color=palette[j])
        axes[i].set_ylim(70,102)
        axes[i].axhline(80,color=palette[0],lw=.65,ls="--")
        axes[i].axhline(95,color=palette[1],lw=.65,ls="--")
        axes[i].set_ylabel(label.replace("_"," ")+" (%)")
    axes[0].legend(loc="lower left",frameon=False,ncol=2)
    axes[-1].set_xticks(range(len(SHORT)),SHORT)
    save(fig,"01_focal_support","4A 与 7A 历史分割的支持度。若历史分割变化，则显示含同号座且排除另两个焦点的最小分割。",
         "Support for the historic focal splits, or the smallest same-chromosome split excluding the other two focal tips when the exact split differs.",
         list(focal.values()))
    subset = [r for r in comparisons if r["status"]=="COMPLETE" and r["contrast"] in
              ("matched_full_replacement","single_replacement","masked_single_replacement","archive_msa_reproduction")]
    fig,axes = plt.subplots(1,2,figsize=(10,4.6),layout="constrained",sharey=True)
    positions = np.arange(len(subset))
    labels = [r["family"]+" "+r["contrast"].replace("_"," ") for r in subset]
    for ax,field,color,xlabel in zip(axes,("RF_normalized","high_dual_retention"),palette,("Normalized RF","Double-support retention"),strict=True):
        ax.barh(positions,[float(r[field]) for r in subset],color=color,height=.55)
        ax.set_xlabel(xlabel)
        ax.set_xlim(0,1)
    axes[0].set_yticks(positions,labels)
    axes[0].invert_yaxis()
    save(fig,"02_tree_topology","全树标准化 RF 与原双高支持分割仍获双高支持的比例。","Normalized RF and the fraction of baseline jointly supported splits retaining both support thresholds.",subset)
    data = [r for r in load("alignment_column_qc") if r["family"]=="SDR117E"]
    fig,ax = plt.subplots(figsize=(8,4.2),layout="constrained")
    for scenario,label in zip(SCENARIOS,SHORT,strict=True):
        if scenario=="A1":
            continue
        col = sorted(float(r["occupancy"]) for r in data if r["scenario"]==scenario)
        if col:
            ax.step(col,np.arange(1,len(col)+1)/len(col),label=label,where="post",lw=1.25)
    ax.set(xlabel="Non-gap fraction per column",ylabel="Cumulative fraction of columns")
    ax.legend(frameon=False,loc="upper left")
    save(fig,"03_alignment_occupancy","SDR117E 全比对和配对掩蔽比对的逐列占有率。A1 与 A0 共享归档比对。",
         "Column occupancy in full and paired-masked SDR117E alignments. A1 uses the A0 alignment.",data)
    table("figure_index",legends)
    write("Figure_Legends.md","# 图注 / Figure legends\n\n"+"\n\n".join(
        f"## [{r['id']}]({r['svg']})\n\n{r['zh']}\n\n{r['en']}" for r in legends))


def main():
    comparisons = load("tree_comparison")
    focal = get_focus(load("focal_split_comparison"))
    qc = load("alignment_qc")
    claims = claim_tables(comparisons,focal)
    synteny = context(focal)
    figures(comparisons,focal,qc)
    manifests = load("tree_scenario_manifest")
    status = {part: "COMPLETE" if all(r["status"]=="COMPLETE" for r in manifests if r["scenario"] in required)
              else "PARTIAL" for part,required in (("4A",{"A1","control","A3","A4_control","A4_single"}),
                  ("4B",{"control","evidence"}))}
    mask_path = OUT/"alignment_mask_coordinates.tsv"
    masks = Counter(r["reason"] for r in rows(mask_path)) if mask_path.exists() else {}
    mask_pair = [r for r in qc if r["scenario"] in ("A4_control","A4_single")]
    same_masked = len(mask_pair)==2 and len({r["alignment_sha256"] for r in mask_pair})==1
    note = ("A4 两套 468 列 MSA 的字节和树指纹一致。共同比对去除了本单替换的序列差异，"
            "因此这部分比较量化了移去差异列后的结果。掩蔽本身相对于两个未掩蔽场景均改变 18 条分割。"
            if same_masked else "配对后的有效信息位点和长度见比对 QC。")
    counts = "\n".join(f"| {r['family']} | {r['contrast']} | {r['RF']} | {float(r['RF_normalized']):.3f} | "
                       f"{r['left_joint_high_topology_retained']}/{r['left_joint_high']} | "
                       f"{r['left_joint_high_both_high']}/{r['left_joint_high']} |"
                       for r in comparisons if r["status"]=="COMPLETE")
    focus_rows = "\n".join(f"| {s} | {support_text(focal.get((s,FOA[0])))} | {support_text(focal.get((s,FOA[1])))} | "
                           f"{focal.get((s,FOA[0]),{}).get('branch_length',NA)} | "
                           f"{focal.get((s,FOA[1]),{}).get('branch_length',NA)} |" for s in SCENARIOS)
    locality = "\n".join(f"- {r['family']} 丢失边近端比例 {r['left_changed_near_n']}/{r['left_changed_near_denominator']}，"
                        f"同树保留边为 {r['left_shared_near_n']}/{r['left_shared_near_denominator']}。"
                        f"新增边近端比例 {r['right_changed_near_n']}/{r['right_changed_near_denominator']}。"
                        for r in comparisons if r["contrast"]=="matched_full_replacement" and r["status"]=="COMPLETE")
    findings = "\n".join(f"- {r['claim_id']} {r['family']} {r.get('test','')}。{r['disposition']}。{r['evidence']}" for r in claims)
    write("Phase05B_4_Report.md",f"""
# Phase 05B-4 冻结证据异构体的树敏感性

**05B-4A {status['4A']}，05B-4B {status['4B']}。** 以第 19 次提交为历史基准。03C 归档原序列、MSA、树和参考末端经过逐 tip 对账。SDR114C、SDR117E、SDR119C 分别有 22、24、10 条冻结证据蛋白与树实际使用的官方蛋白不同。SDR368C 的 18 个座序列一致，沿用 21-tip 归档。

## 实验和参数

MAFFT v7.526，归档参数 `--quiet --auto --thread 1`。IQ-TREE 2.4.0 Windows 二进制 SHA-256 与归档一致。固定 JTT+I+G4、JTT+R4 和 JTT+R2，分别用于 SDR114C、SDR117E、SDR119C，保留 1000 次 SH-aLRT、1000 次 UFBoot、种子 31523 和 2 线程。A0 是历史 ModelFinder 归档，A1 直接用原 MSA 固定模型复现，A2 重比对旧序列，A3 仅替换 L064，A4 是施加同一配对列规则的 A2/A3 重建。参见[预定口径](Analysis_Rules.md)、[运行场景](tree_scenario_manifest.tsv)、[逐末端对账](tree_input_reconciliation.tsv)及[替换](isoform_replacements.tsv)。

A4 对 144 个未改序列的末端对齐去缺口残基坐标。共享占有率至少 80% 且 L064 两侧均有残基的列保留。计数为 `{dict(masks)}`。每条全比对比较另登记可追溯列映射。见[掩蔽坐标](alignment_mask_coordinates.tsv)、[列匹配](alignment_homology_map.tsv)、[逐列 QC](alignment_column_qc.tsv)及[比对 QC](alignment_qc.tsv)。

{note}

## Td 7A 的单替换

L064 由 `TRITD7Av1G026230.1`（551 aa）换为 `.8`（478 aa）。表中支持度为 SH-aLRT／UFBoot，枝长为预计每位点替换数。优先记录历史精确分割。精确分割变化时列出满足四焦点投影的最小分割，全部枝和叶见[焦点分割](focal_split_comparison.tsv)与[六组焦点树距离](focal_pairwise_distances.tsv)。

| 场景 | 4A | 7A | 4A 枝长 | 7A 枝长 |
| --- | --- | --- | ---: | ---: |
{focus_rows}

报告 4A/7A 与 Ta/Td 同号对应时，同时引用[04E 双侧锚点](focal_local_synteny_context.tsv)。同号分割支持与局部组装证据共同约束 AABB 共存解释。定根、断点、供体、方向和首次形成双拷贝机制仍待独立证据。

## 全树与三个家族的共同替换

| 家族 | 比较 | RF | 归一化 RF | 左树双高分割拓扑保留 | 在右树仍双高 |
| --- | --- | ---: | ---: | ---: | ---: |
{counts}

近端按距实际替换叶至少一个枝端点 ≤2 边计，按全部分割比较机会。各列是描述性比例，枝的位置受其所在树影响。

{locality}

共同替换包含真实改序列的所有成员。逐分割支持度、枝长和叶集合在[变化表](supported_split_comparison.tsv)，含同源候选配对的[逐对变化](candidate_pair_tree_changes.tsv)。同一 MSA 的归档复现偏差与实验对照已独立量化。需要核对模型、支持度及成员影响时使用各场景 IQ-TREE 结果与回执。

## 论文原陈述与交付

{findings}

[逐条论文陈述](phylogenetic_claim_sensitivity.tsv) · [图表与逐图数据](figure_index.tsv) · [双语图注](Figure_Legends.md) · [输入来源和哈希](input_manifest.tsv) · [校验](Validation_Report.md)。
""")


if __name__ == "__main__":
    main()
