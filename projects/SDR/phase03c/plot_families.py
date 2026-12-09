"""输出树、物种计数和对齐列统计的科研图。"""
from argparse import ArgumentParser
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from Bio import Phylo

from analyze_trees import support
from run_phylogeny import BOUNDARY, FAMILIES, OUT, SPECIES
from phase23_shared import read_json, tsv

PALETTE=dict(zip(SPECIES,("#3175AE","#AD4B19","#6A5599","#006D5C","#A44F72","#6A671F","#2E6E7D")))
REFERENCE={"SDR73C":"#9B541C","SDR7C":"#35499C"}
matplotlib.rcParams.update({"pdf.fonttype":42,"svg.fonttype":"none","font.family":"DejaVu Sans",
                            "axes.spines.top":False,"axes.spines.right":False,"axes.labelsize":9})


def draw_tree(ax,tree,rows,colored_boundary):
    tree.ladderize()
    tips=tree.get_terminals()
    x=tree.depths()
    y={t:len(tips)-i for i,t in enumerate(tips)}
    for clade in tree.get_nonterminals(order="postorder"):
        y[clade]=(y[clade.clades[0]]+y[clade.clades[-1]])/2
    largest=max(x.values())
    dx=0.009*largest if largest else 0.01
    for clade in tree.get_nonterminals():
        ax.vlines(x[clade],min(y[c] for c in clade.clades),max(y[c] for c in clade.clades),color="#7a8590",lw=.55)
        for child in clade.clades:
            ax.hlines(y[child],x[clade],x[child],color="#536374",lw=.55)
            if not child.is_terminal():
                a,b=support(child)
                if a is not None and a>=80 and b>=95:
                    ax.scatter(x[child],y[child],s=8,c="#32373f",zorder=3,linewidths=0)
    for t in tips:
        r=rows[t.name]
        anchor=r["role"]=="reference"
        color=REFERENCE.get(r["family"],"#474D52") if anchor and colored_boundary else (
            "#474D52" if anchor else PALETTE[r["species"]])
        label=f'{t.name} {r["original_id"]}' if anchor else f'{t.name} {r["species"]}  {r["original_id"]}'
        ax.text(x[t]+dx,y[t],label,color=color,fontsize=6.3,va="center")
    ax.set_xlim(-dx,largest+max(32*dx,0.30*largest))
    ax.set_ylim(0,len(tips)+1)
    ax.set_xlabel("Substitutions per site")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    current=[Line2D([],[],color=color,marker="s",linestyle="None",markersize=5,label=sid) for sid,color in PALETTE.items()
             if sid in {r["species"] for r in rows.values() if r["role"]=="member"}]
    if colored_boundary:
        current.extend(Line2D([],[],color=color,marker="s",linestyle="None",markersize=5,label=family+" ref.")
                       for family,color in REFERENCE.items())
    else:
        current.append(Patch(facecolor="#474D52",label="Reference"))
    current.append(Line2D([],[],color="#32373f",marker="o",linestyle="None",markersize=4,label="SH-aLRT ≥80 / UFBoot ≥95"))
    ax.legend(handles=current,loc="lower left",bbox_to_anchor=(0,1.006),ncols=5,frameon=False,
              columnspacing=1.0,handletextpad=.3,fontsize=8,borderaxespad=0)


def plot(family,scenario,directory):
    data=read_json(directory/"summary.json")
    members={r["tip_id"]:r for r in tsv(directory/"members.tsv")}
    tree=Phylo.read(directory/"ml.treefile","newick")
    columns=list(tsv(directory/"alignment_columns.tsv"))
    height=max(8,data["tips"]*.132+4.1)
    fig=plt.figure(figsize=(12,height),facecolor="white")
    fig.subplots_adjust(left=.064,right=.963,top=1-1.22/height,bottom=.60/height,wspace=.31,hspace=2/(height-1.5))
    grid=fig.add_gridspec(2,2,height_ratios=[height-3.2,1.6])
    treeax=fig.add_subplot(grid[0,:])
    ax=fig.add_subplot(grid[1,0])
    seq=fig.add_subplot(grid[1,1])
    title=family.replace("_"," / ")
    fig.text(.064,1-.35/height,f'{title}  |  {scenario.replace("_"," ")}',size=16,weight="bold",color="#183040")
    label=f'{data["loci"]} loci  ·  {data["tips"]} tips  ·  IQ-TREE 2 {data["model"]}  ·  unrooted tree display'
    fig.text(.064,1-.62/height,label,size=9,color="#3E5668")
    draw_tree(treeax,tree,members,family==BOUNDARY)
    vals=[data["species_counts"][s] for s in SPECIES]
    bars=ax.bar(SPECIES,vals,color=[PALETTE[s] for s in SPECIES],width=.69)
    ax.bar_label(bars,padding=2,fontsize=7)
    ax.set_ylim(0,max(vals)*1.25+1)
    ax.set_ylabel("Loci")
    ax.set_title("Members by species",loc="left",fontsize=10,weight="bold")
    pos=[int(r["alignment_column"]) for r in columns]
    seq.plot(pos,[float(r["occupancy"]) for r in columns],color="#166F86",lw=.9,label="Residue occupancy")
    seq.plot(pos,[float(r["consensus_fraction"]) if r["consensus_fraction"]!="NA" else float("nan") for r in columns],
             color="#73457F",lw=.65,alpha=.83,label="Consensus fraction")
    seq.set_ylim(0,1.055)
    seq.set_xlim(1,len(pos))
    seq.set_xlabel("Alignment column")
    seq.set_title("Alignment conservation",loc="left",fontsize=10,weight="bold")
    seq.legend(loc="lower right",fontsize=7,framealpha=.93)
    for ext in ("pdf","svg","png"):
        fig.savefig(directory/f"overview.{ext}",dpi=160)
    plt.close(fig)


def main(render):
    summary=read_json(OUT/"analysis_summary.json")
    for family in (*FAMILIES,BOUNDARY):
        for scenario,data in summary[family].items():
            if data.get("status")!="estimated":
                continue
            directory=OUT/family/scenario
            plot(family,scenario,directory)
            if render:
                subprocess.run(["pdftoppm","-r","45","-png","-singlefile","overview.pdf","pdf_preview"],cwd=directory,check=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--render-pdf",action="store_true")
    main(p.parse_args().render_pdf)
