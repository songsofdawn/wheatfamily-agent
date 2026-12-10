"""绘制先导质控、跨方法差异与焦点异构体诊断。"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pilot_common import *

COLORS = dict(A="#285f84",B="#a04f33",C="#725591",P_sensitivity="#4b7859")
FIGS = OUT/"figures"


def save(fig,name,rows_,zh,en):
    for ext in ("svg","png"):
        fig.savefig(FIGS/f"{name}.{ext}",dpi=320,bbox_inches="tight")
    plt.close(fig)
    table(f"figure_data/{name}",rows_)
    return dict(name=name,svg=f"figures/{name}.svg",png=f"figures/{name}.png",data=f"figure_data/{name}.tsv",
                legend_zh=zh,legend_en=en)


def coverage():
    data = [r for r in get("codon_alignment_qc") if r["scenario"]=="E"]
    fig,ax = plt.subplots(figsize=(7,4.2),layout="constrained")
    for layer,color in COLORS.items():
        section = [r for r in data if r["layer"]==layer]
        ax.scatter([min(float(r["coverage_A"]),float(r["coverage_B"])) for r in section],
                   [int(r["effective_codons"]) for r in section],label=layer,color=color,s=36,alpha=.78)
    for x in GRID_COVERAGE:
        ax.axvline(x,ls="--" if x==.8 else ":",lw=.8,color="#8a929a")
    for y in GRID_CODONS:
        ax.axhline(y,ls="--" if y==150 else ":",lw=.8,color="#8a929a")
    ax.set(xlabel="Minimum coverage of the two CDS models",ylabel="Comparable codons",xlim=(.59,1.02),ylim=(80,545))
    ax.legend(frameon=False,loc="lower left",ncol=2)
    return save(fig,"01_codon_coverage",data,"24 对 E 模型密码子比对的最低双端覆盖与有效密码子数。虚线为主要诊断门槛。",
                "Minimum two-end coverage and comparable codons for the 24 E-model pairs. Dashed lines mark the main diagnostic thresholds.")


def compare_methods():
    data = [r for r in get("rate_method_comparison") if r["scenario"]=="E" and r["CODEML_dS"]!=NA and r["alternative_dS"]!=NA]
    upper = max(float(r[k]) for r in data for k in ("CODEML_dS","alternative_dS"))*1.15
    fig,plots = plt.subplots(1,2,figsize=(9,4),layout="constrained")
    for ax,method,title in zip(plots,("PAML_YN00","Biopython_NG86"),("PAML YN00","Biopython NG86"),strict=True):
        items = [r for r in data if r["method"]==method and float(r["CODEML_dS"])>0 and float(r["alternative_dS"])>0
                 and "identical_0_over_0" not in r["CODEML_flags"]]
        for layer,color in COLORS.items():
            g = [r for r in items if layer==r["layer"]]
            ax.scatter([float(r["CODEML_dS"]) for r in g],[float(r["alternative_dS"]) for r in g],color=color,s=36,alpha=.8)
        ax.plot([.003,upper],[.003,upper],color="#84919a",ls=":",lw=.9)
        ax.axvline(.01,color="#b38a4b",ls="--",lw=.7)
        ax.axvline(2,color="#b38a4b",ls="--",lw=.7)
        ax.set(xscale="log",yscale="log",xlim=(.003,upper),ylim=(.003,upper),xlabel="CODEML dS",ylabel=title+" dS")
    used = [r for r in data if float(r["CODEML_dS"])>0 and float(r["alternative_dS"])>0
            and "identical_0_over_0" not in r["CODEML_flags"]]
    return save(fig,"02_method_ds_agreement",used,
                "三种方法的 dS 配对比较。对数面板仅显示正值且有序列差异的场景。零值和饱和哨兵保留在原表。",
                "Pairwise dS agreement across three methods. Log panels show positive estimates for non-identical alignments. Zeros and saturation sentinels remain in the tables.")


def focal():
    data = [r for r in get("focal_SDR117E_rates") if r["method"]=="CODEML_F3x4"]
    fig,plots = plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
    labels = ("Ta 4A–7A","Td 4A–7A","Ta/Td 4A","Ta/Td 7A")
    names = ("Ta_4A_7A","Td_4A_7A","Ta_Td_4A","Ta_Td_7A")
    scenarios = ("E","T","E_common","T_common")
    palette = ("#285f84","#a04f33","#5195a1","#cb854b")
    for ax,field,tit in zip(plots,("dS","Ka_Ks"),("CODEML dS","CODEML dN/dS"),strict=True):
        for r in data:
            if r[field]==NA or "identical_0_over_0" in r["rate_flags"]:
                continue
            i,j = names.index(r["focal_id"]),scenarios.index(r["scenario"])
            ax.scatter(float(r[field]),i+(j-1.5)*.15,color=palette[j],s=35,marker="x" if "low_dS" in r["rate_flags"] else "o")
        ax.set_yticks(range(4),labels)
        ax.set_xlabel(tit)
        ax.set_ylim(3.45,-.45)
        ax.set_xlim(left=0)
    handles = [Line2D([0],[0],marker="o",color="none",markerfacecolor=color,markeredgecolor=color,label=name)
               for name,color in zip(("E full","T full","E common","T common"),palette,strict=True)]
    handles.append(Line2D([0],[0],marker="x",color="#505050",linestyle="none",label="Low dS"))
    fig.legend(handles=handles,loc="outside upper center",frameon=False,ncol=5)
    return save(fig,"03_focal_isoforms",data,
                "SDR117E 焦点对的 CODEML dS 和 dN/dS。Ta/Td 4A 的 CDS 相同，无可解释比值。叉号表示低 dS。",
                "CODEML dS and dN/dS for focal SDR117E pairs. Ta/Td 4A has identical CDSs and no interpretable ratio. Crosses mark low dS.")


def main():
    FIGS.mkdir(exist_ok=True)
    plt.rcParams.update({"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    figs = [coverage(),compare_methods(),focal()]
    table("figure_index",figs)
    (OUT/"Figure_Legends.md").write_text("# 图注 / Figure legends\n\n"+"\n\n".join(
        f"## [{r['name']}]({r['svg']})\n\n{r['legend_zh']}\n\n{r['legend_en']}" for r in figs)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
