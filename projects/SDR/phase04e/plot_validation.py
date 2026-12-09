"""绘制 RNA 候选结构、多尺度局部共线和独立断点区间。"""
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from genome_evidence import OUT, model_exons, tsv

DEST=OUT/"figures"
BLUE="#086c83"
ORANGE="#bd561c"
GRAY="#c3cbd0"
DARK="#203947"


def save(figure,name):
    figure.savefig(DEST/(name+".png"),dpi=180,bbox_inches="tight",facecolor="white")
    plt.close(figure)


def models():
    rows=list(tsv(OUT/"candidate_transcript_evidence.tsv"))
    j=defaultdict(list)
    for r in tsv(OUT/"splice_junction_evidence.tsv"):
        j[r["model_id"]].append(r)
    fig,axes=plt.subplots(3,1,figsize=(10,7.0),layout="constrained")
    for panel,region in zip(axes,("G05","G07","G04"),strict=True):
        rr=[r for r in rows if r["region"]==region]
        base=min(int(x["start_1based"]) for x in rr)
        for i,r in enumerate(rr):
            y=len(rr)-i
            exons=model_exons(dict(cds_features=r["CDS_exon_coordinates_and_phase"]))
            panel.hlines(y,min(a for a,b,p in exons)-base,max(b for a,b,p in exons)-base,lw=1.4,color=GRAY)
            for a,b,_ in exons:
                panel.barh(y,b-a+1,left=a-base,height=.18,color=BLUE)
            for s in j[r["model_id"]]:
                a,b=int(s["intron_start_1based"])-base,int(s["intron_end_1based"])-base
                special=s["donor_acceptor"]!="GT-AG" or (region=="G05" and s["junction_number"]=="1")
                support=s.get("unique_fragments","NA")
                if special:
                    color=ORANGE
                    panel.hlines(y,a,b,lw=2.1,color=color)
                    panel.text((a+b)/2,y+.18,s["donor_acceptor"]+(f" · {support} fragments" if support not in ("","NA") else ""),
                               ha="center",fontsize=8,color=color)
        panel.set(yticks=range(len(rr),0,-1),yticklabels=[r["model_id"] for r in rr],
                  ylim=(.45,len(rr)+.55),xlabel=f"{rr[0]['species']} {rr[0]['chromosome']} position relative to {base:,} (bp)")
        panel.set_title(f"{region} coding models ({rr[0]['strand']} strand)",loc="left",fontsize=11,fontweight="bold")
        panel.spines[["top","right","left"]].set_visible(False)
        panel.tick_params(axis="y",length=0)
    fig.suptitle("Candidate coding structures in the original assemblies",color=DARK,fontsize=14,fontweight="bold")
    save(fig,"candidate_coding_models")


def anchors():
    rows=list(tsv(OUT/"SDR117E_Local_Synteny.tsv"))
    pairs=[
      ("Ta|TraesCS4A03G0970700","Ta|TraesCS7A03G0214000","Chinese Spring"),
      ("Td|TRITD4Av1G234280","Td|TRITD7Av1G026230","Svevo v1"),
      ("Tdic|TRIDC4AG058480","Tdic|TRIDC7AG010200","Zavitan v1"),
    ]
    fig,axes=plt.subplots(1,3,figsize=(10.7,3.75),sharex=True,sharey=True,layout="constrained")
    for ax,(source,target,label) in zip(axes,pairs,strict=True):
        data=[r for r in rows if r["source"]==source and r["target"]==target and r["scale"]=="50genes"]
        ax.axvline(0,color=GRAY,lw=1)
        ax.axhline(0,color=GRAY,lw=1)
        for k,color in [("False",GRAY),("True",BLUE)]:
            select=[r for r in data if r["in_longest_collinear_chain"]==k]
            ax.scatter([int(r["source_rank_offset"]) for r in select],[int(r["target_rank_offset"]) for r in select],
                       c=color,s=18 if k=="True" else 15,label="Collinear chain" if k=="True" else "Other reciprocal hit")
        ax.set_title(label,fontsize=11,fontweight="bold",loc="left")
        ax.set_xlabel("4A gene-rank offset")
        ax.set(xlim=(-53,53),ylim=(-53,53))
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("7A gene-rank offset")
    axes[-1].legend(frameon=False,loc="lower left",fontsize=7)
    fig.suptitle("SDR117E 4A and 7A flanking gene order",color=DARK,fontsize=14,fontweight="bold")
    save(fig,"SDR117E_local_synteny")


def breakpoints():
    data=list(tsv(OUT/"SDR117E_Breakpoint_Evidence.tsv"))
    picks=[("Ta","Aet","7D"),("Td","Aet","4D"),("Tdic","Aet","4D"),("Tdic","Sc","7R")]
    fig,ax=plt.subplots(figsize=(9.5,3.9),layout="constrained")
    for i,(sp,lineage,left) in enumerate(picks):
        row=next(r for r in data if r["source"].startswith(sp+"|") and r["target_lineage"]==lineage and r["left_target_chr"]==left)
        a,b=(int(row[k])/1e6 for k in ("independent_left_anchor_end","independent_right_anchor_start"))
        ax.plot([a,b],[i,i],linestyle="--",color=GRAY,lw=1.2)
        ax.scatter([a],[i],c=BLUE,s=40,zorder=3)
        ax.scatter([b],[i],c=ORANGE,s=40,zorder=3)
    ax.set_yticks(range(len(picks)),[f"{sp} vs {lineage}" for sp,lineage,left in picks])
    ax.set_xlabel("Svevo Rel.2.0 Chr4A coordinate (Mb)")
    ax.axvline(655.9063,color=GRAY,lw=.8,zorder=0)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.set_title("Independently lifted flanking anchor endpoints",loc="left",fontsize=13,fontweight="bold",color=DARK)
    ax.text(.01,-.27,"Dashed intervals connect separately lifted endpoints. Junction-spanning sequence is unresolved.",
            transform=ax.transAxes,fontsize=8,color=DARK)
    save(fig,"SDR117E_breakpoint_brackets")


if __name__=="__main__":
    DEST.mkdir(exist_ok=True)
    models()
    anchors()
    breakpoints()
