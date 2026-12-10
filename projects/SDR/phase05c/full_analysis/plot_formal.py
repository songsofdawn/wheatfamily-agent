"""正式科研图和逐图数据。"""

from collections import Counter
from itertools import product
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from formal_compute import *

SPECIES = ("Ta","Td","Tdic","Tu","Aet","Hv","Sc")
F_COLORS = dict(zip(FAMILIES,("#276886","#c4683c","#829447","#7a65a0")))
S_COLORS = dict(zip(SPECIES,("#116b8d","#ca702c","#7d5f98","#678241","#c54963","#99673b","#497d73")))
OUT_FIG = HERE/"figures"


def save(fig,n,dataset,description,kind="main"):
    for ext in ("svg","png"):
        fig.savefig(OUT_FIG/f"{n}.{ext}",dpi=320,bbox_inches="tight")
    plt.close(fig)
    tsv(f"figure_data/{n}",dataset)
    return dict(figure=n,usage=kind,svg=f"figures/{n}.svg",png=f"figures/{n}.png",data=f"figure_data/{n}.tsv",legend=description)


def duplication_plot():
    data = load("duplication_family_summary")
    families = {r["family"]:r for r in data if r["species"]=="all" and r["family"] in FAMILIES}
    legend = ("Tandem","Proximal","Segmental")
    keys = ("tandem_paralog_candidate","proximal_paralog_candidate","segmental_paralog_candidate")
    fig,axes = plt.subplots(1,2,figsize=(10.4,4),layout="constrained",gridspec_kw={"width_ratios":[1,1.3]})
    bottom = np.zeros(4)
    palette = ("#326f8a","#86a752","#d97b52")
    for k,label,col in zip(keys,legend,palette,strict=True):
        val = np.array([int(families[f][k]) if families[f][k]!=NA else 0 for f in FAMILIES])
        axes[0].bar(FAMILIES,val,bottom=bottom,label=label,color=col)
        bottom += val
    for i,f in enumerate(FAMILIES):
        cluster = families[f]["local_clusters"]
        axes[0].text(i,bottom[i]+.6,f"{cluster} clusters",ha="center",fontsize=8)
    axes[0].set_ylim(0,max(bottom)*1.24)
    axes[0].tick_params(axis="x",rotation=18)
    axes[0].set(ylabel="Candidate duplication edges")
    axes[0].legend(frameon=False,fontsize=8)
    lookup = {(r["family"],r["species"]):r for r in data}
    matrix = np.array([[100*float(lookup[f,s]["participation_fraction"]) if lookup[f,s]["participation_fraction"]!=NA else np.nan
                        for s in SPECIES] for f in FAMILIES])
    mesh = axes[1].imshow(matrix,cmap="YlGnBu",aspect="auto",vmin=0,vmax=100)
    for i,f in enumerate(FAMILIES):
        for j,s in enumerate(SPECIES):
            row = lookup[f,s]
            text = f"{row['unique_participating_loci']}/{row['strict_denominator']}" if row["strict_denominator"]!="0" else "NA"
            axes[1].text(j,i,text,color="white" if matrix[i,j]>55 else "#142d3b",ha="center",va="center",fontsize=8)
    axes[1].set_xticks(range(7),SPECIES)
    axes[1].set_yticks(range(4),FAMILIES)
    fig.colorbar(mesh,ax=axes[1],label="Strict loci in candidate edges (%)")
    return save(fig,"Figure_A_duplication",data,
        "Candidate duplication edges and local clusters in the four core SDR families. Left, edge counts by historical relation type with numbers of connected tandem/proximal clusters. Right, unique participating loci divided by the number of strict loci in each material and family. Candidate edges and clusters are not counts of historical duplication events.")


def copy_plot():
    data = load("copy_retention_summary")
    cooccurrence = load("homoeolog_cooccurrence")
    all_species = {r["target_species"]:r for r in data if r["family"]=="all" and r["target_species"]!="all"}
    fig,axes = plt.subplots(1,2,figsize=(10.4,3.9),layout="constrained")
    names = ("Ta","Td","Tdic")
    for i,cohort in enumerate(("strict","provisional")):
        subset = {r["species"]:r for r in cooccurrence if r["cohort"]==cohort}
        values = [int(subset[s]["with_all_target_lineages"]) for s in names]
        x = np.arange(3)+(i-.5)*.34
        axes[0].bar(x,values,width=.31,color=("#235a79","#84a9b8")[i],label=cohort.capitalize())
        for j,s in enumerate(names):
            axes[0].text(x[j],values[j]+.25,str(values[j]),ha="center",fontsize=9)
    axes[0].set_xticks(range(3),("Ta A/B/D","Td A/B","Tdic A/B"))
    axes[0].set_ylabel("Candidate groups with all indicated lineages")
    axes[0].set_ylim(0,max(int(r["with_all_target_lineages"]) for r in cooccurrence)*1.25)
    axes[0].legend(frameon=False,fontsize=8)
    a = [int(all_species[s]["strict_detected"]) for s in SPECIES]
    b = [int(all_species[s]["provisional_only_detected"]) for s in SPECIES]
    axes[1].bar(SPECIES,a,color="#235a79",label="Strict detected")
    axes[1].bar(SPECIES,b,bottom=a,color="#d8904c",label="Provisional-only detected")
    axes[1].set_ylabel("Verified reciprocal detected slots")
    axes[1].legend(frameon=False,fontsize=8)
    return save(fig,"Figure_B_homoeolog_representation",
        [r|dict(panel="candidate_group_cooccurrence") for r in cooccurrence]+
        [r|dict(panel="verified_detected_slots") for r in all_species.values()],
        "Homoeologous copy representation in the sampled reference assemblies. Left, candidate groups containing all indicated lineages in the strict or provisional cohort. Right, independently reconciled reciprocal detection slots with one resolved target locus, by target material and strict membership. Window non-detections lacking reciprocal target verification are excluded from this panel. Counts describe reference-assembly observations.")


def rate_plot():
    agg = load("orthogroup_rate_summary")
    rel_order = ("collinear_orthology_candidate","homeolog_phase03a_supported","homeolog_collinear_candidate",
                 "tandem_paralog_candidate","proximal_paralog_candidate","segmental_paralog_candidate")
    short_label = ("Orthology","Homoeology (03A)","Homoeology (collinear)","Tandem","Proximal","Segmental")
    rel_stats = [r for r in load("relationship_rate_summary") if r["unit"]=="group_or_cluster"]
    pair_data = [r for r in load("pairwise_rates") if r["method"]=="CODEML_F3x4" and r["formal_rate_qc"]=="True"
                 and r["analysis_batch"] in ("A_priority","B")]
    fig,axes = plt.subplots(2,3,figsize=(12,7),layout="constrained")
    for j,(field,label) in enumerate(zip(("dN","dS","Ka_Ks"),("dN","dS","dN/dS"),strict=True)):
        upper,lower = axes[0,j],axes[1,j]
        for i,f in enumerate(FAMILIES):
            series = [float(r[f"median_{field}"]) for r in agg if r["group"].startswith(f+"_")]
            raw = [float(r[field]) for r in pair_data if r["family"]==f and r["analysis_batch"]=="A_priority"]
            upper.scatter([i+((k%17)-8)*.021 for k in range(len(raw))],raw,color=F_COLORS[f],alpha=.13,s=8)
            upper.scatter([i+((k%7)-3)*.034 for k in range(len(series))],series,color=F_COLORS[f],s=29)
            if series:
                upper.plot([i-.23,i+.23],[float(np.median(series))]*2,color="#1b2732",lw=1.8)
        upper.set_xticks(range(4),[f.replace("SDR","")+
            f"\n({sum(r['group'].startswith(f+'_') for r in agg)} groups)" for f in FAMILIES])
        upper.set_ylabel(label)
        upper.set_title("Priority homology candidates")
        for i,typ in enumerate(rel_order):
            observed = [float(r[field]) for r in pair_data if r["relationship_04D"]==typ]
            r = next((r for r in rel_stats if r["relationship"]==typ and r["metric"]==field),None)
            lower.scatter(observed,[i+((k%11)-5)*.021 for k in range(len(observed))],s=8,color="#657e8d",alpha=.33)
            if r and r["median"]!=NA:
                lower.plot([float(r["minimum"]),float(r["maximum"])],[i,i],color="#9ca7ae",lw=1)
                lower.scatter(float(r["median"]),i,s=28,color="#152e44",marker="D")
        lower.set_yticks(range(len(short_label)),[
            f"{label} ({sum(r['relationship_04D']==typ for r in pair_data)})" for typ,label in zip(rel_order,short_label,strict=True)])
        lower.invert_yaxis()
        lower.set_xlabel(label)
    return save(fig,"Figure_C_coding_divergence",
        [r|dict(panel="qualified_pair") for r in pair_data]+[r|dict(panel="orthogroup_median") for r in agg]+
        [r|dict(panel="relationship_unit_summary") for r in rel_stats],
        "Coding divergence estimates from the formal rate-quality subset. Top, individual pairs are faint points and orthogroup medians are colored points; horizontal bars are medians across orthogroups. Bottom, pair-level data by relation type, with diamonds indicating the median across orthogroups, local duplication clusters or individual segmental candidate pairs as appropriate. Parenthetical counts in the bottom panel are rate-qualified edges.")


def focal_plot():
    evid = load("focal_SDR117E_integrated_evidence")
    coords = [r for r in rows(SENS/"locus_features.tsv") if r["gene_id"] in FOCAL]
    coords.sort(key=lambda r:FOCAL.index(r["gene_id"]))
    names = ("Ta 4A","Ta 7A","Td 4A","Td 7A")
    fig,(left,right) = plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    xy = ((0,1),(1,1),(0,0),(1,0))
    rates = {r["focal_id"]:float(r["Ka_Ks"]) for r in evid if r["evidence_kind"]=="rate" and
             r["scenario"]=="E" and r["method"]=="CODEML_F3x4" and r["Ka_Ks"]!=NA}
    edges = [(0,1,f"dN/dS ≈ {rates['Ta_4A_7A']:.3f}"),(2,3,f"dN/dS ≈ {rates['Td_4A_7A']:.3f}")]
    for i,j,focus in ((0,2,"Ta_Td_4A"),(1,3,"Ta_Td_7A")):
        support = [float(r["sh_alrt"]) for r in evid if r["evidence_kind"]=="tree" and r["focus"]==focus]
        uf = sorted({float(r["ufboot"]) for r in evid if r["evidence_kind"]=="tree" and r["focus"]==focus})
        edges.append((i,j,f"{min(support):g}–{max(support):g} / {uf[0]:g}" if len(uf)==1 else
                      f"{min(support):g}–{max(support):g} / {uf[0]:g}–{uf[-1]:g}"))
    for i,j,txt in edges:
        p,q = xy[i],xy[j]
        left.plot([p[0],q[0]],[p[1],q[1]],color="#667b89",lw=1.5)
        vertical = p[0]==q[0]
        left.text((p[0]+q[0])/2 + (.045 if vertical else 0),(p[1]+q[1])/2 + (.04 if not vertical else 0),
                  txt,rotation=90 if vertical else 0,ha="center",va="bottom",fontsize=8,color="#334858")
    for i,(x,y) in enumerate(xy):
        left.scatter(x,y,s=125,color=S_COLORS["Ta" if i<2 else "Td"],zorder=4)
        left.text(x,y+(.13 if y else -.13),names[i],ha="center",va="center",fontsize=9)
    left.set(xlim=(-.30,1.30),ylim=(-.30,1.30))
    left.axis("off")
    left.set_title("Collinear focal loci and isoform-sensitive trees")
    plot_data = []
    for i,r in enumerate(coords):
        start,end = (int(r[k]) for k in ("locus_start","locus_end"))
        leftcoords = r["evidence_exon_coordinates"].split(";")
        y = 3-i
        right.plot([0,end-start+1],[y,y],color="#90a3ad",lw=.8)
        for entry in leftcoords:
            a,b = map(int,entry.split("-"))
            offset = a-start if r["strand"]=="+" else end-b
            right.add_patch(Rectangle((offset,y-.10),b-a+1,.20,color=S_COLORS[r["species_id"]],lw=0))
            plot_data.append(dict(panel="structure",locus=r["gene_id"],strand=r["strand"],exon_start=a,exon_end=b,plot_offset=offset,
                                  transcript=r["evidence_transcript_id"],source=rel(SENS/"locus_features.tsv")))
    right.set_yticks([3,2,1,0],names)
    right.set_ylim(-.4,3.4)
    right.set_xlabel("Oriented position within annotated locus (bp)")
    right.set_title("Exons in frozen evidence models")
    return save(fig,"Figure_D_SDR117E_focal",evid+plot_data,
        "SDR117E 4A/7A focal loci in bread and durum wheat. Left, within-material candidate segmental edges with CODEML ratios and same-chromosome relationships with SH-aLRT/UFBoot ranges across fixed-model isoform analyses, including paired masks and full evidence substitution. The underlying table includes dual-flank collinearity and the masked and unmasked paired estimates. Right, exons of frozen evidence transcripts in transcriptional orientation.")


def sensitivity_plot():
    data = [r for r in load("rate_filter_sensitivity") if r["analysis_batch"]=="A_priority" and r["family"]=="all"
            and r["low_dS"]=="0.01" and r["high_dS"]=="2"]
    fig,ax = plt.subplots(figsize=(6.3,4.8),layout="constrained")
    lookup = {(int(r["min_codons"]),float(r["min_coverage"])):r for r in data}
    m = [[int(lookup[a,b]["rates"]) for b in GRID_COVERAGE] for a in GRID_CODONS]
    mesh = ax.imshow(m,cmap="YlGnBu",aspect="auto")
    for i,j in product(range(3),repeat=2):
        r=lookup[GRID_CODONS[i],GRID_COVERAGE[j]]
        ax.text(j,i,f"{r['rates']} pairs\n{r['groups']} groups",ha="center",va="center",
                color="white" if m[i][j]>(np.min(m)+np.max(m))/2 else "#183243",fontsize=9)
    ax.set_xticks(range(3),[f"{a:.2f}" for a in GRID_COVERAGE])
    ax.set_yticks(range(3),GRID_CODONS)
    ax.set(xlabel="Minimum coverage of each sequence",ylabel="Minimum comparable codons")
    fig.colorbar(mesh,ax=ax,label="Rate-qualified priority edges")
    return save(fig,"Figure_S1_filter_sensitivity",data,
        "Effect of codon-count and bidirectional-coverage thresholds under the prespecified dS band (0.01≤dS<2). Cells show numbers of rate-qualified priority edges and their candidate orthogroups. The full multi-threshold sensitivity table includes alternative dS bands.",kind="supplementary")


if __name__=="__main__":
    OUT_FIG.mkdir(exist_ok=True)
    plt.rcParams.update({"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False,"font.size":10})
    figs = [duplication_plot(),copy_plot(),rate_plot(),focal_plot(),sensitivity_plot()]
    tsv("figure_index",figs)
    (HERE/"Figure_Legends.md").write_text("# Figure legends\n\n"+"\n\n".join(
        f"## [{r['figure']}]({r['svg']})\n\n{r['legend']}" for r in figs)+"\n",encoding="utf8")
