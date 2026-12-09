"""将归档 ML 树和 Phase 04 局部共线证据绘于同一末端顺序。"""
from collections import defaultdict

from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

from common import C, CORE, OUT, SPECIES, key, tsv

DEST = OUT / "04A"
PALETTE = dict(zip(SPECIES, ("#174870","#315eb0","#784d9a","#00816a","#92601b","#af4a32","#536170")))


def plot(family, cohort, pairs):
    origin = C / family / cohort
    tree = Phylo.read(origin/"ml.treefile","newick")
    tree.ladderize()
    members = {r["tip_id"]:r for r in tsv(origin/"members.tsv")}
    terms = tree.get_terminals()
    y = {node: i for i,node in enumerate(terms)}
    x = tree.depths()
    ymax = len(terms)-1
    counts = defaultdict(lambda:[0,0,0,0])
    for row in pairs:
        state = row["relationship"]
        i = (0 if state=="collinear_orthology_candidate" else 1 if state.startswith("collinear_") else
             2 if state.startswith("homeolog_") else 3 if state.endswith("paralog_candidate") else None)
        if i is not None:
            for gene in [row["gene_a"],row["gene_b"]]:
                counts[gene][i]+=1
    fig, (a,b) = plt.subplots(1,2,figsize=(12,max(6,len(terms)*.133)),
                              gridspec_kw={"width_ratios":[3,2]},sharey=True)
    height = fig.get_figheight()
    fig.subplots_adjust(left=.07,right=.976,top=1-.78/height,bottom=.48/height,wspace=.055)

    def draw(node):
        if not node.clades:
            r = members[node.name]
            color = PALETTE.get(r["species"],"#3b4048")
            a.scatter(x[node],y[node],s=5,color=color)
            a.text(x[node]+.012*max(x.values()),y[node],r["original_id"],fontsize=5.7,va="center",color=color)
            return y[node]
        heights = [draw(c) for c in node.clades]
        for c, cy in zip(node.clades, heights):
            a.plot([x[node],x[c]],[cy,cy],color="#667585",lw=.50)
        a.plot([x[node],x[node]],[min(heights),max(heights)],color="#667585",lw=.55)
        mid = (min(heights)+max(heights))/2
        if node.name and "/" in node.name:
            try:
                sh,uf = map(float,node.name.split("/"))
                if sh>=80 and uf>=95:
                    a.scatter(x[node],mid,marker="o",s=5,color="#122535",zorder=3)
            except ValueError:
                pass
        return mid

    draw(tree.root)
    a.set_xlim(-.02*max(x.values()),1.57*max(x.values()))
    a.set_ylim(ymax+.8,-.8)
    a.set_xlabel("Substitutions per site  •  display root")
    a.set_yticks([])
    for i,node in enumerate(terms):
        cumulative=0
        r = members[node.name]
        for n,color in zip(counts[key(r)],("#216a67","#bc8348","#406a9b","#985b79")):
            if n:
                b.barh(i,n,left=cumulative,height=.67,color=color)
                cumulative+=n
    b.set_xlim(left=0)
    b.grid(axis="x",alpha=.2,lw=.5)
    b.set_axisbelow(True)
    b.set_xlabel("Pairs per locus")
    for ax in (a,b):
        for name in ("top","right","left"):
            ax.spines[name].set_visible(False)
    leg = [Line2D([0],[0],color=color,lw=4,label=label) for color,label in
           zip(("#216a67","#bc8348","#406a9b","#985b79"),
               ("Orthology candidate","Cross-species review","Homeology evidence","Paralog candidate"))]
    fig.legend(handles=leg,loc="upper right",bbox_to_anchor=(.98,1-.36/height),ncol=2,fontsize=7,frameon=False)
    fig.text(.07,1-.27/height,f"{family}  |  {cohort.capitalize()} set",va="top",ha="left",fontsize=17,fontweight="bold")
    fig.text(.07,1-.58/height,"Phase 03C protein tree and Phase 04 candidate relationships",va="top",fontsize=8,color="#4f6173")
    return fig


if __name__ == "__main__":
    rows = defaultdict(list)
    for r in tsv(DEST/"pairwise_evolutionary_evidence.tsv"):
        rows[r["family"],r["cohort"]].append(r)
    figs=DEST/"figures"
    figs.mkdir(exist_ok=True)
    with PdfPages(figs/"phylogeny_collinearity.pdf") as pdf:
        for f in CORE:
            for cohort in ("strict","provisional"):
                fig=plot(f,cohort,rows[f,cohort])
                pdf.savefig(fig)
                if cohort=="strict":
                    fig.savefig(figs/f"{f}_strict.png",dpi=145)
                plt.close(fig)
