"""Generate scientific evidence plots from audited result tables."""
from collections import Counter
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from base import CORE, OUT, tsv

FIG=OUT/"figures"
TEAL="#206c70"
RED="#ad5741"
BLUE="#3e6089"
GREY="#c9ccd4"


def trim(ax):
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.2)


def methods():
    scopes=list(tsv(OUT/"01_methods/diamond_cap_by_database.tsv"))
    table=list(tsv(OUT/"01_methods/relationships_before_after.tsv"))
    values={(r["run"],r["family"],r["cohort"]):int(r["count"]) for r in table
            if r["relationship"]=="collinear_orthology_candidate"}
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    y=np.arange(len(scopes))
    a.barh(y,[int(r["queries"]) for r in scopes],color=GREY,label="Queries")
    a.barh(y,[int(r["saturated"]) for r in scopes],color=TEAL,label="Returned cap")
    a.set_yticks(y,[r["database"] for r in scopes])
    a.invert_yaxis()
    a.set_title("A. DIAMOND query saturation")
    a.set_xlabel("Queries")
    a.legend()
    values_before=[values["commit14",f,"strict"] for f in CORE]
    values_after=[values["uncapped_audit",f,"strict"] for f in CORE]
    x=np.arange(len(CORE))
    b.bar(x-.19,values_before,.38,color=GREY,label="Commit 14")
    b.bar(x+.19,values_after,.38,color=BLUE,label="Uncapped audit")
    for j,(n1,n2) in enumerate(zip(values_before,values_after)):
        b.text(j,max(n1,n2)+4,f"{n1} → {n2}",ha="center",fontsize=8)
    b.set_ylim(0,max(values_before)+25)
    b.set_xticks(x,CORE)
    b.set_ylabel("Strict candidate pairs")
    b.set_title("B. Orthology comparison")
    b.legend()
    for ax in (a,b):
        trim(ax)
    return fig


def duplication():
    table=list(tsv(OUT/"03_duplication/four_locus_context.tsv"))
    keys=list(dict.fromkeys(r["source"] for r in table))
    labels=("Ta 4A","Ta 7A","Td 4A","Td 7A")
    broad=[r for r in tsv(OUT/"03_duplication/broad_chromosome_blocks.tsv")
           if r["rank"]=="1" and r["target_lineage"] in ("Tu","TdicA","Aet","Hv","Sc")]
    fig,(a,b)=plt.subplots(1,2,figsize=(12,4.8),layout="constrained",gridspec_kw={"width_ratios":[1,1.4]})
    n=len(keys)
    x=np.zeros((n,n))
    for r in table:
        m,k=keys.index(r["source"]),keys.index(r["target"])
        x[m,k]=int(r["anchors"])
    image=a.imshow(x,cmap="Blues",vmin=0,vmax=105)
    for i,j in np.ndindex(x.shape):
        if i!=j:
            a.text(j,i,int(x[i,j]),color="white" if x[i,j]>62 else "#16334e",ha="center",va="center")
    a.set_xticks(range(n),labels)
    a.set_yticks(range(n),labels)
    a.set_title("A. Reciprocal anchors in ±100-gene windows")
    fig.colorbar(image,ax=a,shrink=.8,label="Ordered anchors")
    panel=("Tu","TdicA","Aet","Hv","Sc")
    data={(r["source"],r["target_lineage"]):r for r in broad}
    for q,g in enumerate(keys):
        for sp,l in enumerate(panel):
            r=data[g,l]
            color=TEAL if r["target_chromosome"].startswith("7") else RED if l=="TdicA" else BLUE
            b.scatter(sp,q,s=int(r["anchors"])*12,c=color,alpha=.24)
            b.text(sp,q,f'{r["target_chromosome"]}\n{r["anchors"]}',ha="center",va="center",fontsize=9)
    b.set_xlim(-.5,len(panel)-.5)
    b.set_ylim(len(keys)-.5,-.5)
    b.set_xticks(range(len(panel)),panel)
    b.set_yticks(range(n),labels)
    b.set_title("B. Dominant relative blocks")
    return fig


def annotation():
    data=list(tsv(OUT/"02_annotation/region_decisions.tsv"))
    fig,a=plt.subplots(figsize=(9,4.5),layout="constrained")
    x=np.arange(len(data))
    a.bar(x-.20,[int(r["observed_GTH_models"]) for r in data],.4,color=GREY,label="Splice models")
    a.bar(x+.20,[len(r["high_coverage_ORF_models"].split(";")) if r["high_coverage_ORF_models"]!="NA" else 0
                for r in data],.4,color=TEAL,label="Intact ORF candidates")
    a.set_xticks(x,[f'{r["region"]}\n{r["species"]} {r["chromosome"]}' for r in data])
    a.set_ylabel("Models")
    a.set_title("Protein-to-genome validation of merged intervals")
    trim(a)
    a.legend()
    return fig


def calibration():
    data=list(tsv(OUT/"04_calibration/SDR460A_locus_evidence.tsv"))
    groups=["evidence_rich","other_17"]
    fig,(a,b)=plt.subplots(1,2,figsize=(10.5,4.2),layout="constrained")
    cov=[[float(r["B32_model_coverage"]) for r in data if r["cohort"]==g] for g in groups]
    a.boxplot(cov,tick_labels=("Evidence-rich (105)","Other (17)"))
    a.set_ylim(0,1.05)
    a.set_ylabel("B32 model coverage")
    a.set_title("A. Archived coverage")
    types=("PCBER","PLR","LAR")
    q=np.arange(len(types))
    for i,g in enumerate(groups):
        rows=[r for r in data if r["cohort"]==g]
        counts=Counter(r["NJ_assay_branch"] for r in rows)
        b.bar(q+(.18 if i else -.18),[100*counts[t]/len(rows) for t in types],.34,
              color=RED if i else TEAL,label="Other" if i else "Evidence-rich")
    b.set_xticks(q,types)
    b.set_ylim(0,100)
    b.set_ylabel("Members %")
    b.set_title("B. Nearest experimental branch, NJ")
    b.legend()
    for ax in (a,b):
        trim(ax)
    return fig


if __name__=="__main__":
    FIG.mkdir(exist_ok=True)
    with PdfPages(FIG/"Phase04D_evidence.pdf") as pdf:
        for name in (methods,annotation,duplication,calibration):
            fig=name()
            pdf.savefig(fig)
            fig.savefig(FIG/f"{name.__name__}.png",dpi=150)
            plt.close(fig)
