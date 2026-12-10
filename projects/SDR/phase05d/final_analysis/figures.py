"""绘制 Phase 05D 的正文及补图，并归档每张图的数据。"""
from collections import Counter
import gzip
import csv
from pathlib import Path
from shutil import copyfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from expression import ORDER, STAGES
from phase_common import KEY, NA, FAMILIES, FOCAL, FAR4, OUT, load, rel, table

PALETTE = dict(zip(FAMILIES,("#36737F","#A55A37","#635CA0","#638449"),strict=True))
SUBGENOMES = {"A":"#416D99","B":"#B3603C","D":"#6D834D","Un":"#89909A","NA":"#89909A"}
FIG = OUT/"figures"
DATA = OUT/"figure_data"
FIG.mkdir(exist_ok=True)
DATA.mkdir(exist_ok=True)
INDEX = []
STAGE_LABELS = [v.split("_")[1] for v in ORDER]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"svg.fonttype":"none","figure.dpi":140})


def value(cell):
    return float(cell) if cell not in (NA,"") else np.nan


def label_stages(ax):
    ax.set_xticks(range(15),STAGE_LABELS,fontsize=8)
    ax.set_xlim(-.5,14.5)
    for i,org in enumerate(STAGES):
        ax.text(1+i*3,-.105,org.title(),ha="center",va="top",transform=ax.get_xaxis_transform(),fontsize=9)
        if i:
            ax.axvline(i*3-.5,color="#a9a9a9",lw=.6,zorder=1)


def save(fig,label,title,source_names):
    for ext in ("svg","png"):
        fig.savefig(FIG/f"{label}.{ext}",dpi=360,bbox_inches="tight",pad_inches=.17,facecolor="white")
    plt.close(fig)
    paths = []
    for name in source_names:
        p = DATA/(name+".tsv")
        original = OUT/(name+".tsv")
        if original.exists():
            copyfile(original,p)
        assert p.is_file()
        paths.append(rel(p))
    INDEX.append(dict(figure=label,title=title,svg=rel(FIG/f"{label}.svg"),png=rel(FIG/f"{label}.png"),
                     dpi=360,data=";".join(paths)))


def heatmap(name,label,is_z):
    source = load(name)
    seq = np.array([[value(r[s]) for s in ORDER] for r in source])
    fig = plt.figure(figsize=(8.4,8.3),layout="constrained")
    grid = fig.add_gridspec(1,4,width_ratios=[.045,.045,1,.055])
    fam,sub,ax,cbar = [fig.add_subplot(grid[0,i]) for i in range(4)]
    for axis,field,colors in ((fam,"family",PALETTE),(sub,"subgenome",SUBGENOMES)):
        labels = list(colors)
        image = np.array([[labels.index(r[field] if r[field] in labels else "NA")] for r in source])
        axis.imshow(image,aspect="auto",cmap=ListedColormap(list(colors.values())),vmin=-.5,vmax=len(colors)-.5)
        axis.set_xticks([])
        axis.set_yticks([])
        for spine in axis.spines.values():
            spine.set_visible(False)
    cmp = matplotlib.colormaps["RdBu_r" if is_z else "viridis"].copy()
    cmp.set_bad("#dadada")
    plot = ax.imshow(seq,aspect="auto",cmap=cmp,vmin=-3 if is_z else 0,vmax=3 if is_z else None,interpolation="nearest")
    for i,r in enumerate(source):
        if i and r["family"]!=source[i-1]["family"]:
            for a in (fam,sub,ax):
                a.axhline(i-.5,color="white",lw=1.25)
    ax.set_yticks([])
    label_stages(ax)
    ax.set_title("Chinese Spring SDR expression across 15 atlas conditions",loc="left",pad=12)
    fig.colorbar(plot,cax=cbar,label="Within-gene Z score" if is_z else "log₂(mean TPM + 1)")
    handles = [Patch(facecolor=c,label=f) for f,c in PALETTE.items()]
    handles += [Patch(facecolor=c,label=s if s!="Un" else "Unplaced") for s,c in SUBGENOMES.items() if s!="NA"]
    if np.isnan(seq).any():
        handles += [Patch(facecolor="#dadada",label="Unavailable / undefined" if is_z else "Unmapped")]
    ax.legend(handles=handles,loc="upper center",bbox_to_anchor=(.48,-.16),ncol=5,frameon=False)
    save(fig,label,"Row-standardized expression" if is_z else "Atlas expression heatmap",[name])


def expression_patterns():
    tissue = load("tissue_expression_preference")
    gene = load("gene_expression_summary")
    fig,(ax,bx) = plt.subplots(1,2,figsize=(10.8,4.1),layout="constrained")
    for index,(f,c) in enumerate(PALETTE.items()):
        data = [next(r for r in tissue if r["family"]==f and r["organ"]==o) for o in STAGES]
        denom = int(data[0]["peak_ge1"])
        y = np.array([int(r["peak_organ_ge1_n"]) for r in data])
        ax.bar(np.arange(5)+(index-1.5)*.19,y/denom if denom else y,width=.18,color=c,label=f"{f} (n={denom})")
        breadth = [int(r["stages_ge1"]) for r in gene if r["family"]==f and r["complete"]=="True"]
        counts = Counter(breadth)
        bx.plot(range(16),[sum(n for stage,n in counts.items() if stage>=k)/len(breadth) for k in range(16)],
                marker="o",ms=3,label=f"{f} (n={len(breadth)})",color=c,lw=1.5)
    ax.set(xticks=range(5),xticklabels=[o.title() for o in STAGES],ylim=(0,1),
           ylabel="Fraction of genes with peak TPM ≥ 1",title="A  Organ of maximum atlas expression")
    bx.set(xlabel="Number of conditions with mean TPM ≥ 1",ylabel="Fraction of complete profiles",
           xlim=(-.3,15.3),ylim=(-.02,1.04),xticks=(0,3,6,9,12,15),title="B  Cumulative expression breadth")
    for a in (ax,bx):
        a.legend(frameon=False,fontsize=8)
    save(fig,"D2_expression_patterns","Expression preference and breadth",["tissue_expression_preference","gene_expression_summary"])


def focal_expression():
    data = load("focal_SDR117E_expression")+load("TaFAR4_expression")
    fig,(ax,bx) = plt.subplots(2,1,figsize=(9.2,5.6),layout="constrained",sharex=True,height_ratios=(1,1))
    for i,(g,lab,col) in enumerate(zip((*FOCAL[:2],FAR4),("4A candidate","7A candidate","TaFAR4"),
                    ("#315A86","#B36436",PALETTE["SDR117E"]),strict=True)):
        own = {r["organ_stage"]:r for r in data if r["gene_id"]==g}
        tpms = [value(own[s]["mean_TPM"]) for s in ORDER]
        sd = [value(own[s]["provider_SD"]) for s in ORDER]
        a = bx if g==FAR4 else ax
        a.errorbar(np.arange(15)+(i-.5)*.12 if g!=FAR4 else np.arange(15),tpms,yerr=sd,fmt="o",
                   capsize=2.4,color=col,ms=4,label=f"{lab} · {g}",lw=1.1)
    for a,title in ((ax,"A  SDR117E 4A and 7A candidate loci"),(bx,"B  Locus encoding the exact TaFAR4 protein match")):
        a.set(ylabel="Mean TPM ± provider SD",title=title,xlim=(-.5,14.5))
        a.legend(frameon=False,loc="upper left",ncol=2 if a==ax else 1,fontsize=8)
    ax.set_ylim(top=3.25)
    ax.tick_params(axis="x",bottom=False,labelbottom=False)
    for i in range(1,5):
        ax.axvline(i*3-.5,color="#a9a9a9",lw=.6)
    label_stages(bx)
    save(fig,"D3_focal_expression","Candidate and TaFAR4 gene-level expression",["focal_SDR117E_expression","TaFAR4_expression"])


def promoters_figure():
    qc,comp = load("promoter_qc"),load("cis_element_summary")
    rows = [r for r in comp if r["window_bp"]=="2000" and r["species_id"]=="all" and r["tf_class"]!="ALL"]
    totals = Counter()
    for r in rows:
        totals[r["tf_class"]] += int(r["hit_n"])
    classes = [c for c,_ in totals.most_common(6)]
    classes += ["All other profiles"]
    decomposition = []
    for f in FAMILIES:
        for w in ("2000","1000"):
            group = [r for r in comp if r["window_bp"]==w and r["family"]==f and r["species_id"]=="all"]
            whole = next(r for r in group if r["tf_class"]=="ALL")
            for tf_class in classes:
                count = sum(int(r["hit_n"]) for r in group if r["tf_class"]==tf_class or
                            tf_class=="All other profiles" and r["tf_class"] not in (*classes,"ALL"))
                decomposition.append(dict(family=f,window_bp=w,tf_class=tf_class,hits=count,loci=whole["loci"],
                                      sequence_loci=whole["sequence_loci"],acgt_bp=int(whole["acgt_bp"]),
                                      hits_per_kb=count*1000/int(whole["acgt_bp"])))
    table("figure_data/promoter_TF_classes",decomposition)
    fig,(ax,bx) = plt.subplots(1,2,figsize=(11.6,4.5),layout="constrained",width_ratios=(.85,1.3))
    for index,(f,color) in enumerate(PALETTE.items()):
        for w,offset in (("2000",-.15),("1000",.15)):
            data = [int(r["clipped_bp"]) for r in qc if r["SDR_family"]==f and r["window_bp"]==w]
            ax.boxplot(data,positions=[index+offset],widths=.24,whis=(0,100),patch_artist=True,showfliers=False,
                      boxprops=dict(facecolor=color,alpha=.8 if w=="2000" else .35),medianprops=dict(color="#232323"))
    ax.set(xticks=range(4),xticklabels=list(FAMILIES),ylabel="Retained window (bp)",title="A  Upstream window length")
    ax.legend(handles=[Patch(facecolor="#585858",label="2 kb target"),Patch(facecolor="#c5c5c5",label="1 kb target")],
              frameon=False,loc="lower right",fontsize=8)
    for index,(f,color) in enumerate(PALETTE.items()):
        group = [r for r in decomposition if r["family"]==f and r["window_bp"]=="2000"]
        bx.barh(np.arange(len(classes))+(index-1.5)*.17,[r["hits_per_kb"] for r in group],height=.16,
                color=color,label=f"{f} (n={group[0]['sequence_loci']})")
    bx.set(yticks=range(len(classes)),yticklabels=classes,xlabel="Retained hit positions per ACGT kb",
           title="B  Candidate motifs in 2 kb target windows")
    bx.invert_yaxis()
    bx.legend(frameon=False,fontsize=7,loc="lower right")
    bx.margins(x=.24)
    save(fig,"D4_promoter_motifs","Retained promoter windows and TF motif composition",["promoter_qc","promoter_TF_classes"])


def focal_motifs():
    sites = []
    raw = OUT/"cis_element_occurrences.tsv.gz"
    with gzip.open(raw,"rt",encoding="utf8",newline="") as fh:
        for r in csv.DictReader(fh,delimiter="\t"):
            if r["window_bp"]=="2000" and r["q_le_0_05"]=="True" and r["gene_id"] in FOCAL:
                sites.append(r)
    coords = [r for r in load("promoter_intervals") if r["window_bp"]=="2000" and r["gene_id"] in FOCAL]
    table("figure_data/focal_motif_sites",sites)
    table("figure_data/focal_promoter_intervals",coords)
    fig,ax = plt.subplots(figsize=(9,3),layout="constrained")
    classes = [x for x,_ in Counter(r["tf_class"] for r in sites).most_common(4)]
    colors = dict(zip(classes,("#476C9B","#BF7552","#6C8D50","#9271A7"),strict=True))
    for i,gene in enumerate(FOCAL):
        r = next(r for r in coords if r["gene_id"]==gene)
        length = int(r["clipped_bp"])
        ax.hlines(i,-length,0,color="#25333c",lw=1.2)
        for x in (r for r in sites if r["gene_id"]==gene):
            col = colors.get(x["tf_class"],"#b2b2b2")
            mid = (int(x["distal_offset_bp"])+int(x["proximal_offset_bp"]))/2
            ax.vlines(mid,i,i+(.20 if x["relative_strand"]=="+" else -.20),color=col,lw=.72,alpha=.7)
    ax.set(xlabel="Position relative to the annotated transcript 5′ end (bp)",yticks=range(4),yticklabels=FOCAL,
           xlim=(-2020,30),ylim=(-.5,3.5),title="Candidate motif positions in SDR117E 4A and 7A upstream regions")
    ax.invert_yaxis()
    ax.legend(handles=[Line2D([0],[0],color=c,label=f) for f,c in colors.items()]+[Line2D([0],[0],color="#b2b2b2",label="Other")],
              loc="upper center",bbox_to_anchor=(.5,-.19),ncol=5,frameon=False,fontsize=8)
    save(fig,"DS2_focal_motifs","Candidate motif positions at focal 4A and 7A windows",["focal_motif_sites","focal_promoter_intervals"])


def enrichment_figure():
    of_interest = {"GO:0080019","GO:0016491","GO:0047928","GO:0006629","GO:0005829"}
    go = [r for r in load("GO_enrichment_results") if r["species"]=="Ta" and r["cohort"]=="ALL" and r["FDR_le_0_05"]=="True"]
    ko = [r for r in load("KEGG_enrichment_results") if r["species"]=="Ta" and r["cohort"]=="ALL" and r["FDR_le_0_05"]=="True"]
    display = go[:3]+[r for r in go if r["term_id"] in of_interest and r not in go[:3]]
    display = sorted(display,key=lambda r:float(r["BH_FDR"]))[:6]
    ko = sorted(ko,key=lambda r:float(r["BH_FDR"]))[:6]
    coverage = load("annotation_coverage_summary")
    gocover = [r for r in coverage if r["family"]=="ALL" and int(r["loci"])>0]
    table("figure_data/Ta_enrichment_display",display+ko)
    table("figure_data/GO_species_coverage",gocover)
    fig = plt.figure(figsize=(11.2,7.3),layout="constrained")
    grid = fig.add_gridspec(2,2,width_ratios=(.64,1.45))
    ax = fig.add_subplot(grid[:,0])
    bx,cx = fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,1])
    counts = [int(r["GO_loci"]) for r in gocover]
    n = [int(r["loci"]) for r in gocover]
    bars = ax.barh(range(len(n)),[k/v for k,v in zip(counts,n,strict=True)],color="#497988")
    ax.bar_label(bars,labels=[f"{k}/{v}" for k,v in zip(counts,n,strict=True)],padding=3,fontsize=8)
    ax.set(yticks=range(len(n)),yticklabels=[r["species"] for r in gocover],xlim=(0,1.27),
           xlabel="Fraction with GO association",title="A  Annotation coverage")
    ax.invert_yaxis()
    for a,values,title,color in ((bx,display,"B  Ta GO over-representation","#497988"),
                                (cx,ko,"C  Ta KEGG pathway over-representation","#A55A37")):
        ys = np.arange(len(values))
        significance = [-np.log10(float(r["BH_FDR"])) for r in values]
        labels = [r["term_name"].split(" - Triticum")[0] for r in values]
        labels = [s.replace("alcohol-forming very long-chain fatty acyl-CoA","Alcohol-forming VLC acyl-CoA") for s in labels]
        a.barh(ys,significance,color=color)
        a.set(yticks=ys,yticklabels=labels,xlabel="−log₁₀(BH FDR)",title=title)
        a.invert_yaxis()
        a.axvline(-np.log10(.05),ls="--",color="#444444",lw=.75)
    save(fig,"D5_annotation","GO coverage and Ta GO/KEGG functional annotation",["GO_species_coverage","Ta_enrichment_display"])


def homoeologs():
    records = load("homoeolog_expression_comparison")
    groups = list(dict.fromkeys(r["group_id"] for r in records))
    fig,ax = plt.subplots(len(groups),1,figsize=(9,1.05*len(groups)+1.5),sharex=True,layout="constrained")
    for a,group in zip(np.atleast_1d(ax),groups,strict=True):
        data = [r for r in records if r["group_id"]==group]
        y = [np.array([value(r[f"{s}_share"]) for r in data]) for s in "ABD"]
        bottom = np.zeros(len(ORDER))
        for s,points in zip("ABD",y,strict=True):
            a.bar(range(len(ORDER)),np.nan_to_num(points),bottom=bottom,color=SUBGENOMES[s],width=.75)
            bottom += np.nan_to_num(points)
        a.set(yticks=[0,1],ylim=(0,1.02))
        a.set_ylabel(group.replace("_strict_Ta_","\n"),fontsize=7,rotation=0,labelpad=34)
    label_stages(np.atleast_1d(ax)[-1])
    np.atleast_1d(ax)[0].legend(handles=[Patch(facecolor=SUBGENOMES[s],label=s) for s in "ABD"],ncol=3,
                               loc="lower left",bbox_to_anchor=(0,1.03),frameon=False,title="A/B/D fraction within strict triads")
    save(fig,"DS3_homoeolog_shares","Stage-specific fractions in historical strict Ta triads",["homoeolog_expression_comparison"])


if __name__=="__main__":
    heatmap("expression_matrix_log2","D1_atlas_heatmap",False)
    heatmap("expression_matrix_z","DS1_row_z_heatmap",True)
    expression_patterns()
    focal_expression()
    promoters_figure()
    focal_motifs()
    enrichment_figure()
    homoeologs()
    table("figure_index",INDEX)
