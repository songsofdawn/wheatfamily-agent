"""绘制队列、模型及同源组描述性科研图。"""

from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Rectangle

from analyze_cohorts import load
from compute_structure import FAMILIES, NA, OUT, SPECIES, table

COLORS = ("#1b587b", "#ca6837", "#78884d", "#826484")
LEGENDS = []


def save(fig, number, title, zh, en, data):
    name = f"{number:02}_{title}"
    for kind in ("svg","png"):
        fig.savefig(OUT/"figures"/f"{name}.{kind}",dpi=320,bbox_inches="tight")
    plt.close(fig)
    table(f"figure_data/{name}",data)
    LEGENDS.append(dict(id=number, title=title, svg=f"figures/{name}.svg", png=f"figures/{name}.png",
                        data=f"figure_data/{name}.tsv", zh=zh, en=en))


def axes():
    return plt.subplots(1,2,figsize=(10,3.8),layout="constrained",sharey=True)


def composition(data, metric, ylabel, number, title, zh, en):
    fig, ax = axes()
    index = {(r["cohort"],r["species_id"],r["family"]):float(r[metric]) for r in data}
    for i,cohort in enumerate(("S","P")):
        base = np.zeros(len(SPECIES))
        for family,color in zip(FAMILIES,COLORS,strict=True):
            values = np.array([index[cohort,s,family] for s in SPECIES])
            ax[i].bar(SPECIES, values, bottom=base,color=color,label=family)
            base += values
        ax[i].set_title(f"{cohort}  |  {'Strict' if i==0 else 'Core provisional'}")
    ax[0].set_ylabel(ylabel)
    handles,labels = ax[1].get_legend_handles_labels()
    fig.legend(handles,labels,loc="outside upper center",ncol=4,fontsize=8,frameon=False)
    save(fig,number,title,zh,en,[r for r in data if r["cohort"] in ("S","P")])


def exclusions():
    data = load("strict_exclusion_reasons")
    reasons = sorted({k for r in data for k in r["reasons"].split(";")})
    counts = Counter((r["species_id"],k) for r in data for k in r["reasons"].split(";"))
    fig, ax = plt.subplots(figsize=(9,4.3),layout="constrained")
    values = [[counts[s,k] for s in SPECIES] for k in reasons]
    mesh = ax.imshow(values,cmap="Blues",aspect="auto")
    for i,line in enumerate(values):
        for j,n in enumerate(line):
            ax.text(j,i,n,ha="center",va="center",color="white" if n>max(map(max,values))*.55 else "#19313e")
    ax.set_xticks(range(len(SPECIES)),SPECIES)
    ax.set_yticks(range(len(reasons)),[x.replace("_"," ") for x in reasons])
    fig.colorbar(mesh,ax=ax,label="P-only loci")
    save(fig,3,"strict_exclusions","77 个暂定独有座的冻结严格排除原因。每座可有多个标签。",
         "Frozen strict exclusion labels of 77 provisional-only loci. Labels can overlap.",
         [dict(species=s,reason=k,n=counts[s,k]) for k in reasons for s in SPECIES])


def structure():
    data = load("locus_trait_data")
    traits = (("exon_count","Exons"),("cds_nt","CDS (nt)"),("protein_aa","Protein (aa)"),
              ("official_transcript_count","Official transcripts"))
    fig, ax = plt.subplots(2,2,figsize=(10,7),layout="constrained")
    for panel,(key,label) in zip(ax.flat,traits,strict=True):
        for i,family in enumerate(FAMILIES):
            for j,cohort in enumerate(("S","P","P-only")):
                values = [int(r[key]) for r in data if r["SDR_family"]==family and r[key]!=NA and
                          (cohort=="P" or (r["in_S"]=="True")== (cohort=="S"))]
                if values:
                    pos = i + (j-1)*.24
                    box = panel.boxplot(values,positions=[pos],widths=.18,patch_artist=True,manage_ticks=False,
                                        flierprops=dict(markersize=2),medianprops=dict(color="#1e2e38"))
                    box["boxes"][0].set_facecolor(COLORS[j])
        panel.set_xticks(range(4),FAMILIES)
        panel.set_ylabel(label)
    ax[0,1].legend(handles=[Patch(color=COLORS[i],label=c) for i,c in enumerate(("S","P","P-only"))],frameon=False)
    save(fig,4,"structure_distributions","按家族比较三个嵌套队列的可判性状。箱线图为中位数和四分位数，须为 1.5 倍四分位距。",
         "Evaluable traits in nested cohorts by family. Boxes show medians and quartiles; whiskers use 1.5 IQR.",data)


def isoforms():
    data = [r for r in load("isoform_pair_sensitivity") if r["pair"]=="E-R" and r["in_S"]=="True"]
    fig,ax = axes()
    for i,family in enumerate(FAMILIES):
        subset = [r for r in data if r["SDR_family"]==family]
        for j,field in enumerate(("exon_count","protein_aa")):
            counts = Counter(int(r[f"delta_R_minus_E_{field}"]) for r in subset if r[f"delta_R_minus_E_{field}"]!=NA)
            ax[j].scatter(list(counts),[i]*len(counts),s=[9+7*np.sqrt(x) for x in counts.values()],alpha=.65,
                          color=COLORS[i],edgecolors="#254358",linewidths=.25)
            ax[j].axvline(0,color="#9aa6ad",lw=.6,zorder=0)
    ax[0].set_yticks(range(4),FAMILIES)
    ax[0].set_xlabel("R − E exon count")
    ax[1].set_xlabel("R − E protein length (aa)")
    save(fig,5,"paired_isoforms","316 个严格座的代表异构体减证据异构体。点大小随相同差值的座数增加。",
         "Representative minus evidence isoform across 316 strict loci. Marker area increases with locus count per difference.",data)


def extremes():
    data = load("extreme_isoform_audit")
    fig,ax = plt.subplots(len(data),2,figsize=(11,9),layout="constrained")
    domain_palette = ("#279391","#aa6279","#b57529","#546cad","#758842","#946237","#92979c")
    accessions = sorted({item.split(":")[0] for r in data for side in ("left","right")
                         for item in r[f"{side}_ga_domains"].split(";") if item!=NA})
    domain_colors = {key:domain_palette[i%len(domain_palette)] for i,key in enumerate(accessions)}
    for i,r in enumerate(data):
        ends = [int(end) for k in ("left","right") for item in r[f"{k}_exon_coordinates"].split(";")
                for end in item.split("-")]
        origin = min(ends)
        for y,k in enumerate(("left","right")):
            parts = [tuple(map(int,v.split("-"))) for v in r[f"{k}_exon_coordinates"].split(";")]
            ax[i,0].plot([min(s for s,_ in parts)-origin,max(e for _,e in parts)-origin],[y,y],color="#8ea2af",lw=.8)
            for s,e in parts:
                ax[i,0].add_patch(Rectangle((s-origin,y-.17),e-s+1,.34,color=COLORS[y],lw=0))
            for item in r[f"{k}_cds_coordinates_phase"].split(";"):
                coord,_ = item.split(":")
                s,e = map(int,coord.split("-"))
                ax[i,0].add_patch(Rectangle((s-origin,y-.24),e-s+1,.48,color=COLORS[y],lw=0))
            ax[i,1].plot([1,int(r[f"{k}_protein_aa"])],[y,y],color="#8ea2af",lw=1.3)
            for item in r[f"{k}_ga_domains"].split(";"):
                if item==NA:
                    continue
                domain,coord = item.split(":")
                s,e = map(int,coord.split("-"))
                ax[i,1].add_patch(Rectangle((s,y-.15),e-s+1,.30,color=domain_colors[domain],alpha=.68,lw=0))
        for panel in ax[i]:
            panel.set_ylim(1.5,-.5)
            panel.set_yticks([0,1],list(r["contrast"].split("-")))
            panel.tick_params(labelsize=7)
        ax[i,0].set_title(r["gene_id"],loc="left",fontsize=9)
        ax[i,1].set_xlim(0,max(int(r[f"{k}_protein_aa"]) for k in ("left","right"))*1.03)
    ax[-1,0].set_xlabel("Genomic offset within locus (bp)")
    ax[-1,1].set_xlabel("Protein coordinate (aa)")
    fig.legend(handles=[Patch(color=v,label=k) for k,v in domain_colors.items()],loc="outside lower center",ncol=4,fontsize=7,frameon=False)
    save(fig,6,"extreme_models","六座显著差异模型的外显子、编码区与归档 Pfam GA 命中。基因组坐标按低端起算，蛋白坐标各自计数。",
         "Exons, coding segments and archived Pfam GA hits for six focal models. Genomic offsets start at the lower coordinate; protein axes are model-specific.",data)


def orthology():
    data = load("orthogroup_structure_comparison")
    fig,ax = plt.subplots(1,2,figsize=(10,4),layout="constrained")
    group_types = sorted({r["group_class"] for r in data})
    labels = [g.replace("_"," ") for g in group_types]
    for i,cohort in enumerate(("strict","provisional")):
        subset = [r for r in data if r["cohort"]==cohort]
        count = Counter(r["group_class"] for r in subset)
        ax[0].barh(np.arange(len(count))+(i-.5)*.3,[count[g] for g in group_types],height=.28,color=COLORS[i],label=cohort)
        values = [int(r["exon_count_range"]) for r in subset if r["exon_count_range"]!=NA]
        ax[1].hist(values,bins=np.arange(max(values)+2)-.5,histtype="step",linewidth=2,color=COLORS[i],label=cohort)
    ax[0].set_yticks(range(len(labels)),labels)
    ax[0].set_xlabel("Candidate orthogroups")
    ax[1].set_xlabel("Within-group exon-count range")
    ax[1].set_ylabel("Evaluable groups")
    ax[1].legend(frameon=False)
    save(fig,7,"orthogroup_structure","04D 候选同源组分型和组内外显子数差异，每个候选组只计一次。",
         "04D candidate orthogroup classes and within-group exon-count range. Each orthogroup is counted once.",data)


def claims():
    data = load("claim_robustness")
    labels = ("SDR117E exon maximum","SDR368C exon minimum","SDR117E protein-length maximum","SDR117E CDS-length maximum",
              "SDR368C median exon count = 1","SDR117E universal FAR pass","SDR117E TG…G.G absent","SDR368C TG…G.G absent",
              "Tdic SDR368C zero","Aet SDR368C zero","Unplaced fraction < 10%")
    state = {"两个队列均支持":"Both cohorts", "方向一致但幅度敏感":"Magnitude sensitive",
             "对队列定义明显敏感":"Cohort sensitive","数据不足或不可判定":"Insufficient"}
    fig,ax = plt.subplots(figsize=(8,4.8),layout="constrained")
    ax.axis("off")
    for i,(r,label) in enumerate(zip(data,labels,strict=True)):
        ax.text(.01,1-i*.087,label,transform=ax.transAxes,va="top",fontsize=10)
        result = state[r["status"]]
        color = COLORS[list(state.values()).index(result)]
        ax.text(.68,1-i*.087,result,transform=ax.transAxes,va="top",fontsize=10,color=color,weight="bold")
    save(fig,8,"claim_robustness","按预先登记的判断口径总结描述性结论。各项数据和阈值见稳健性表及分析口径。",
         "Descriptive claim robustness under the prespecified rules. Values and decision criteria are available in the accompanying tables.",data)


def main():
    (OUT/"figures").mkdir(exist_ok=True)
    plt.rcParams.update({"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    data = load("cohort_comparison")
    composition(data,"frozen_species_family_loci","Frozen loci",1,"cohort_composition",
                "七种材料四个核心家族的 316 严格座与 393 暂定座组成。","Four-family composition for the 316 strict and 393 core provisional loci.")
    composition(data,"per_1000_coding","Loci per 1,000 coding loci",2,"normalized_abundance",
                "按同版编码座分母计算每千座丰度。","Abundance per 1,000 protein-coding loci using the same release denominator.")
    exclusions()
    structure()
    isoforms()
    extremes()
    orthology()
    claims()
    table("figure_index",LEGENDS)
    (OUT/"Figure_Legends.md").write_text("# 图注 / Figure legends\n\n"+"\n\n".join(
        f"## {r['id']:02} [{r['title']}]({r['svg']})\n\n{r['zh']}\n\n{r['en']}" for r in LEGENDS)+"\n",encoding="utf8")


if __name__ == "__main__":
    main()
