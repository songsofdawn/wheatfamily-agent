"""从已验收的真实 TSV 和原树生成 SVG、PNG、图数据及双语图注。"""

import argparse
from collections import Counter
from pathlib import Path

from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from shared import C, FAMILIES, NA, OUT, PILOT, SPECIES, rel, rows, write_table

PALETTE = dict(zip(FAMILIES,("#0072B2","#D55E00","#009E73","#A14988"),strict=True))
INK, MUTED, STROKE = "#17252d","#52616d","#9baab1"
DOMAIN = {"PF00106":"#0072B2","PF13561":"#56B4E9","PF07993":"#D55E00","PF03015":"#009E73"}
PATTERNS = {"cofactor_like":("o","#1F3A5F"),"catalytic_YxxxK_like":("^","#932c2c")}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.labelcolor":INK,"text.color":INK,"svg.fonttype":"none","savefig.facecolor":"white",
                     "axes.titleweight":"bold","figure.dpi":105})


def table(name):
    return list(rows(OUT/f"{name}.tsv"))


def span(value):
    return [tuple(map(int,field.split(":")[0].split("-"))) for field in value.split(";")] if value!=NA else []


def legend(ax, ncol=4, loc="upper right"):
    ax.legend(handles=[Patch(facecolor=PALETTE[f],label=f) for f in FAMILIES], frameon=False,ncol=ncol,loc=loc)


def annotate_axes(ax, ylabel):
    ax.set_ylabel(ylabel)
    ax.grid(axis="y",alpha=.25, color=STROKE)
    ax.set_axisbelow(True)


class Catalog:
    def __init__(self,dpi):
        self.items, self.legends, self.dpi = [], [], dpi

    def save(self,key,fig,data,cn,en,n,source):
        plots=OUT/"figures"
        plots.mkdir(exist_ok=True)
        for ext in ("svg","png"):
            fig.savefig(plots/f"{key}.{ext}",dpi=self.dpi,bbox_inches="tight",pad_inches=.17)
        plt.close(fig)
        write_table(f"figure_data/{key}.tsv",data)
        self.items.append(dict(figure_id=key,eligible_n=n,svg=f"figures/{key}.svg",png=f"figures/{key}.png",
                               data=f"figure_data/{key}.tsv",source=source,script="plot_results.py",png_dpi=self.dpi))
        self.legends.append(f"## {key}\n\n{cn}\n\n{en}\n")

    def finish(self):
        write_table("figure_index.tsv",self.items)
        (OUT/"Figure_Legends.md").write_text("# 图注 · Figure legends\n\n"
             "通用口径为 Release 63、七种单参考组装、v0.3 冻结严格集（316 座）。"
             "丰度与结构为描述性结果。归档无根 ML 树按文件显示方向绘制。\n\n"
             "All panels use the Release 63 assemblies and the frozen v0.3 strict cohort (316 loci) "
             "unless an explicitly labeled reference or isoform is shown. Values are descriptive. "
             "Archived unrooted ML trees retain their display orientation.\n\n"+"\n".join(self.legends),encoding="utf8")


def composition(catalog, summaries):
    data = [r for r in summaries if r["species_id"]!="ALL"]
    indexed={(r["species_id"],r["family"]):r for r in data}
    for normalized,key in ((False,"01_family_composition"),(True,"02_normalized_abundance")):
        fig,ax=plt.subplots(figsize=(9.3,4.7),layout="constrained")
        x=np.arange(len(SPECIES))
        if normalized:
            for i,f in enumerate(FAMILIES):
                values=[float(indexed[s,f]["strict_per_1000_coding"]) for s in SPECIES]
                ax.bar(x+(i-1.5)*.19,values,.18,color=PALETTE[f],label=f)
            ax.set_ylim(0,max(float(r["strict_per_1000_coding"]) for r in data)*1.2)
            annotate_axes(ax,"Strict loci / 1,000 coding loci")
            title="Family abundance normalized to coding loci"
            cn="每千个同版去重编码座中的冻结家族丰度（316 座，七材料分别用各自全部编码座）。"
            en="Strict family abundance per 1,000 deduplicated coding loci. Each assembly supplies its own denominator (316 frozen loci)."
        else:
            bottom=np.zeros(len(SPECIES))
            for f in FAMILIES:
                values=np.array([int(indexed[s,f]["frozen_loci"]) for s in SPECIES])
                ax.bar(x,values,bottom=bottom,color=PALETTE[f],width=.66)
                for position,v,b in zip(x,values,bottom):
                    if v>=5:
                        ax.text(position,b+v/2,str(v),ha="center",va="center",color="white",fontsize=8)
                bottom+=values
            for position,n in zip(x,bottom):
                ax.text(position,n+1.5,f"{n:.0f}",ha="center",fontsize=9)
            ax.set_ylim(0,max(bottom)*1.24)
            annotate_axes(ax,"Frozen strict loci")
            title="Composition of the frozen strict SDR cohort"
            cn="冻结家族组成。堆叠为 316 座，组装内每座计一次。零值表示冻结队列无该家族严格座。"
            en="Composition of the frozen cohort, 316 distinct loci. A zero denotes absence from this strict set."
        ax.set(xticks=x,xticklabels=SPECIES,title=title)
        legend(ax)
        catalog.save(key,fig,data,cn,en,316,"species_family_summary.tsv")


def location(catalog,loci,den):
    fig,axes=plt.subplots(4,2,figsize=(11.5,11),layout="constrained")
    data=[]
    for s,ax in zip(SPECIES,axes.flat):
        anchors=[r for r in den if r["species_id"]==s and r["group_type"]=="chromosome"]
        points=[r for r in loci if r["species_id"]==s]
        all_nonmain=sum(r["sequence_type"]!="chromosome" for r in points)
        for y,r in enumerate(anchors):
            ax.hlines(y,0,int(r["span_bp"])/1e6,color="#C8D3D9",linewidth=3)
            data.append(dict(species_id=s,record="chromosome",chromosome=r["group_id"],span_bp=r["span_bp"]))
        y_map={r["group_id"]:y for y,r in enumerate(anchors)}
        for row in points:
            family=row["SDR_family"]
            item=dict(species_id=s,record="locus",chromosome=row["chromosome"],key=row["stable_locus_key"],family=family,
                      start=row["locus_start"],end=row["locus_end"],sequence_type=row["sequence_type"])
            if item["chromosome"] in y_map:
                y=y_map[item["chromosome"]]+(FAMILIES.index(family)-1.5)*.105
                center=(int(item["start"])+int(item["end"]))/2
                ax.scatter(center/1e6,y,s=15,color=PALETTE[family],zorder=3)
            data.append(item)
        ax.set(title=f"{s} · {len(points)-all_nonmain} on main chromosomes, {all_nonmain} non-main",
               yticks=range(len(anchors)),yticklabels=[r["group_id"] for r in anchors],xlabel="Position (Mb)")
        ax.invert_yaxis()
        ax.tick_params(axis="y",labelsize=7,length=0)
    axes.flat[-1].axis("off")
    legend(axes.flat[-1],ncol=2,loc="center")
    fig.suptitle("Chromosomal locations of strict SDR loci",fontsize=15,weight="bold")
    main = sum(r["sequence_type"]=="chromosome" for r in loci)
    catalog.save("03_chromosome_locations",fig,data,f"{main} 座定位到主染色体，{len(loci)-main} 座位于非主要序列。点为基因座中点，棒长来自锁定 FASTA。",
                 f"Main chromosome positions for {main} strict loci. The other {len(loci)-main} loci remain in the figure data. Points mark locus midpoints.",len(loci),
                 "locus_features.tsv;chromosome_denominators.tsv")


def density(catalog,distribution):
    data=[r for r in distribution if r["group_type"] in {"chromosome","subgenome"}]
    fig,axes=plt.subplots(1,2,figsize=(12,12),gridspec_kw={"width_ratios":[1.6,1]},layout="constrained")
    for ax,level,field,title in [(axes[0],"chromosome","strict_per_mb","Chromosomes"),
                                  (axes[1],"subgenome","strict_per_1000_coding","Subgenomes / diploid chromosome sets")]:
        subset={(r["species_id"],r["group_id"],r["family"]):r for r in data if r["group_type"]==level}
        groups=list(dict.fromkeys((s,k) for s,k,f in subset))
        x=np.zeros(len(groups))
        for f in FAMILIES:
            vals=np.array([float(subset[s,k,f][field]) for s,k in groups])
            ax.barh(np.arange(len(groups)),vals,left=x,color=PALETTE[f],height=.67)
            x+=vals
        ax.set(yticks=range(len(groups)),yticklabels=[f"{s} {k}" for s,k in groups],title=title,
               xlabel="Strict loci / Mb" if level=="chromosome" else "Strict loci / 1,000 coding loci")
        ax.tick_params(axis="y",labelsize=6.7 if level=="chromosome" else 8,length=0)
        ax.invert_yaxis()
    axes[1].legend(handles=[Patch(facecolor=PALETTE[f],label=f) for f in FAMILIES],frameon=False,ncol=2,
                   loc="upper center",bbox_to_anchor=(.5,-.06))
    total=sum(int(r["strict_loci_in_group"]) for r in data if r["group_type"]=="chromosome")
    catalog.save("04_chromosome_subgenome_density",fig,data,f"按主染色体长度和主染色体组的编码座分母归一。主染色体分子为 {total} 座。",
                 "Density across main chromosomes (loci/Mb) and their constituent genome sets (loci/1,000 coding loci). "
                 f"Main-chromosome numerator = {total} loci.",total,"family_distribution.tsv")


def trait_plots(catalog,loci,models):
    base=[r for r in models if r["is_evidence"]=="True"]
    for key,metrics,cn,en in (
        ("05_exon_intron_counts",[("exon_count","Exons per evidence transcript"),("intron_count","Introns per evidence transcript")],
         "证据异构体的外显子和内含子数分布。","Exon and intron counts of frozen evidence transcripts."),
        ("06_cds_protein_lengths",[("cds_nt","Reconstructed CDS length (nt)"),("protein_aa","Official peptide length (aa)")],
         "证据 CDS 与对应官方蛋白的长度分布。","Length distributions of the evidence CDS and corresponding official peptide.")):
        fields=[k for k,v in metrics]
        data=[{k:r[k] for k in ("species_id","SDR_family","stable_locus_key","transcript_id",*fields)}
              for r in base if r["structure_eligible"]=="True"]
        fig,axes=plt.subplots(1,2,figsize=(11.4,4.4),layout="constrained")
        for ax,(field,label) in zip(axes,metrics,strict=True):
            group=[[int(r[field]) for r in data if r["SDR_family"]==f and r[field]!=NA] for f in FAMILIES]
            boxes=ax.boxplot(group,patch_artist=True,showfliers=False,widths=.45,medianprops={"color":"white","linewidth":2})
            for i,(f,vals,box) in enumerate(zip(FAMILIES,group,boxes["boxes"],strict=True),1):
                box.set(facecolor=PALETTE[f],edgecolor=PALETTE[f],alpha=.9)
                rng=np.random.default_rng(2026+i)
                ax.scatter(i+rng.uniform(-.13,.13,len(vals)),vals,s=10,c=PALETTE[f],alpha=.36,linewidths=0)
            ax.set(xticks=range(1,5),xticklabels=[f"{f}\nn={len(v)}" for f,v in zip(FAMILIES,group)])
            annotate_axes(ax,label)
        catalog.save(key,fig,data,cn+f" n={len(data)} 座，点为基因座，盒为四分位距。",
                     en+f" n={len(data)} loci; dots are individual loci and boxes represent interquartile ranges.",len(data),
                     "isoform_features.tsv;trait_statistics.tsv")


def protein_panel(catalog,models,domains,motifs,summaries):
    evidence=[r for r in models if r["is_evidence"]=="True"]
    fig,axes=plt.subplots(2,1,figsize=(10.6,7.0),height_ratios=[1.25,1],layout="constrained")
    data=[]
    for y,f in enumerate(FAMILIES):
        candidates=sorted((r for r in evidence if r["SDR_family"]==f),key=lambda r:(int(r["protein_aa"]),r["stable_locus_key"]))
        pick=candidates[(len(candidates)-1)//2]
        key=pick["transcript_key"]
        axes[0].hlines(y,1,int(pick["protein_aa"]),color="#B0BEC3",linewidth=4,zorder=1)
        for r in domains:
            if r["stable_locus_key"]+"|"+r["transcript_id"]!=key or r["ga"]!="True":
                continue
            code=r["pfam_version"].split(".")[0]
            axes[0].broken_barh([(int(r["start"]),int(r["end"])-int(r["start"])+1)],(y-.16,.32),
                               facecolor=DOMAIN.get(code,"#A2A7AA"),alpha=.8,zorder=2)
            data.append({k:r[k] for k in ("stable_locus_key","transcript_id","SDR_family","pfam_version","start","end","coverage")}|
                        dict(record="GA_domain"))
        for r in motifs:
            if r["stable_locus_key"]+"|"+r["transcript_id"]!=key:
                continue
            marker,color=PATTERNS[r["pattern"]]
            axes[0].scatter((int(r["start"])+int(r["end"]))/2,y-.26,s=16,marker=marker,color=color)
            data.append({k:r[k] for k in ("stable_locus_key","transcript_id","SDR_family","pattern","start","end","pattern_sequence")}|
                        dict(record="motif"))
        data.append(dict(record="selected_example",stable_locus_key=pick["stable_locus_key"],transcript_id=pick["transcript_id"],
                         SDR_family=f,protein_aa=pick["protein_aa"]))
    axes[0].set(yticks=range(4),yticklabels=FAMILIES,xlabel="Amino-acid position",title="Median-ranked evidence proteins")
    axes[0].invert_yaxis()
    axes[0].legend(handles=[Patch(facecolor=c,label=k) for k,c in DOMAIN.items()]+[Patch(facecolor="#A2A7AA",label="Other GA hits")]
                   +[Line2D([],[],marker=m,color=c,linestyle="none",label=k.replace("_"," ")) for k,(m,c) in PATTERNS.items()],
                    frameon=False,ncol=4,fontsize=8,loc="lower center",bbox_to_anchor=(.5,1.13))
    x=np.arange(4)
    summary={k["family"]:k for k in summaries if k["species_id"]=="ALL"}
    for i,(field,label,color) in enumerate([("core_n","Frozen core","#0072B2"),("far_n","Frozen FAR pair","#D55E00"),
            ("cofactor_n","TG…G.G pattern","#344A76"),("yxxxk_n","YxxxK pattern","#943333")]):
        values=[int(summary[f][field])/int(summary[f]["frozen_loci"]) for f in FAMILIES]
        axes[1].bar(x+(i-1.5)*.18,values,.17,label=label,color=color)
    for f in FAMILIES:
        data.append(dict(record="cohort_counts",**summary[f]))
    axes[1].set(xticks=x,xticklabels=[f"{f}\nn={summary[f]['frozen_loci']}" for f in FAMILIES],ylim=(0,1.22),
                ylabel="Fraction of evidence models",title="Architecture and pattern coverage")
    axes[1].legend(frameon=False,ncol=4,loc="upper center",fontsize=8)
    catalog.save("07_domain_motif_architecture",fig,data,
                 "每家族依蛋白长度排序选取中间偏低位置作为图示，长度并列按座键排序。下图为 316 个证据模型的域架构和重叠正则命中比例。",
                 "One evidence protein per family was selected by lower-median length rank with locus-key tie-breaking. "
                 "The lower panel summarizes architecture and overlapping motif patterns across 316 evidence models. Patterns do not establish activity.",
                 316,"isoform_features.tsv;domain_hits.tsv;motif_occurrences.tsv;species_family_summary.tsv")


def render_gene(ax,row,y,color,height=.55,xrule="gene"):
    if row is None or row["exon_coordinates"]==NA:
        return
    first,last = int(row["locus_start"]),int(row["locus_end"])
    if xrule=="transcript":
        first,last=int(row["tx_start"]),int(row["tx_end"])
    reverse=row["strand"]=="-"
    axis=lambda start,end:(last-end,last-start) if reverse else (start-first,end-first)
    x0,x1=axis(int(row["tx_start"]),int(row["tx_end"]))
    ax.hlines(y,x0+1,x1+1,color=STROKE,linewidth=.65)
    for col,face,scale in [("exon_coordinates","#BAC6CC",.7),("cds_coordinates_phase",color,1)]:
        for a,b in span(row[col]):
            lo,hi=axis(a,b)
            ax.broken_barh([(lo+1,hi-lo+1)],(y-height*scale/2,height*scale),facecolor=face,edgecolor="none")


def tree_panels(catalog,models,tree_rows,extra):
    modelmap={(r["stable_locus_key"],r["transcript_id"]):r for r in models}
    for family in FAMILIES:
        directory=C/family/"strict"
        tree=Phylo.read(directory/"ml.treefile","newick")
        observed={r["tip_id"]:r for r in tree_rows if r["SDR_family"]==family}
        refs={r["tip_id"]:r for r in extra if r["family"]==family}
        terminals=tree.get_terminals()
        n=len(terminals)
        depth=tree.depths()
        vertical={leaf:i for i,leaf in enumerate(terminals)}
        for node in tree.get_nonterminals(order="postorder"):
            vertical[node]=(vertical[node.clades[0]]+vertical[node.clades[-1]])/2
        fig,axes=plt.subplots(1,3,figsize=(12.4,max(5,1.8+.125*n)),gridspec_kw={"width_ratios":[1.2,2.0,2.7]},
                              sharey=True,layout="constrained")
        ax,labels,structures=axes
        for node in tree.find_clades(order="preorder"):
            x,y=depth[node],vertical[node]
            children=node.clades
            if children:
                ax.vlines(x,vertical[children[0]],vertical[children[-1]],color=INK,lw=.55)
            for child in children:
                ax.hlines(vertical[child],x,depth[child],color=INK,lw=.55)
        data=[]
        for leaf in terminals:
            tip,y=leaf.name,vertical[leaf]
            row=observed.get(tip)
            if row:
                model=modelmap.get((row["stable_locus_key"],row["tree_transcript_id"]))
                changed=row["status"]=="historical_tree_isoform_differs"
                font=6.3 if n>100 else 8
                labels.text(.01,y,f"{tip}   {row['species_id']}  {row['gene_id']}"+(" *" if changed else ""),
                            va="center",fontsize=font,color=PALETTE[family] if changed else INK)
                render_gene(structures,model,y,PALETTE[family],xrule="transcript")
                data.append(dict(tip_id=tip,y_order=y,role="strict_member",stable_locus_key=row["stable_locus_key"],
                                 tree_transcript_id=row["tree_transcript_id"],evidence_transcript_id=row["evidence_transcript_id"],
                                 tree_protein_id=row["tree_original_id"],tip_status=row["status"],
                                 strand=model.get("strand",NA) if model else NA,
                                 tx_start=model.get("tx_start",NA) if model else NA,tx_end=model.get("tx_end",NA) if model else NA,
                                 exon_coordinates=model.get("exon_coordinates",NA) if model else NA,
                                 cds_coordinates_phase=model.get("cds_coordinates_phase",NA) if model else NA))
            else:
                ref=refs[tip]
                labels.text(.01,y,f"{tip}   {ref['original_id']} (reference)",va="center",fontsize=7,color=MUTED)
                data.append(dict(tip_id=tip,y_order=y,role=ref["role"],tree_protein_id=ref["original_id"]))
        for i in axes:
            i.set_ylim(n-.4,-.6)
            i.set_yticks([])
            i.spines["left"].set_visible(False)
        ax.set_xlabel("Substitutions per site")
        labels.axis("off")
        structures.set_xlabel("Transcription-oriented coordinate (nt)")
        structures.set_title("Actual historical tree model")
        changed=sum(r["status"]=="historical_tree_isoform_differs" for r in observed.values())
        fig.suptitle(f"{family} · {len(observed)} strict loci + {len(refs)} references",fontsize=14,weight="bold")
        catalog.save(f"08_tree_structure_{family}",fig,data,
                     f"{family} 归档树与实际建树异构体外显子/CDS。{len(observed)} 个严格座，另列 {len(refs)} 条参考。"
                     f"星号标出实际树异构体与冻结证据不同的 {changed} 座。灰为外显子，彩色为 CDS。",
                     f"Archived {family} tree with exon/CDS structure of the actual historical tree isoform. "
                     f"{len(observed)} strict loci and {len(refs)} separate references; asterisks denote {changed} evidence/tree isoform differences.",
                     len(observed),rel(directory/"ml.treefile")+";tree_tip_reconciliation.tsv;isoform_features.tsv")


def sensitivity_plot(catalog,data,loci):
    family={r["stable_locus_key"]:r["SDR_family"] for r in loci}
    selected=[r|dict(family=family[r["stable_locus_key"]]) for r in data]
    fig,axes=plt.subplots(1,2,figsize=(11,4.65),layout="constrained")
    for ax,(field,label) in zip(axes,[("representative_minus_evidence_exon_count","Exon count difference"),
                                    ("representative_minus_evidence_protein_aa","Peptide length difference (aa)")],strict=True):
        for i,f in enumerate(FAMILIES,1):
            counts=Counter(int(r[field]) for r in selected if r["family"]==f and r[field]!=NA)
            ax.scatter([i]*len(counts),list(counts),s=[12+12*np.sqrt(n) for n in counts.values()],color=PALETTE[f],alpha=.72)
        ax.axhline(0,c=STROKE,lw=.8)
        ax.set(xticks=range(1,5),xticklabels=FAMILIES)
        annotate_axes(ax,label+"\nRepresentative minus evidence")
    distinct=sum(r["same_transcript"]=="False" for r in selected)
    catalog.save("09_isoform_sensitivity",fig,selected,
                 f"同座代表减证据模型，n={len(data)}。{distinct} 座转录本 ID 不同。点面积随同一差值的基因座数增加。",
                 f"Within-locus representative minus evidence values (n={len(data)}). {distinct} loci differ in transcript ID. Symbol area increases with counts.",
                 len(data),"isoform_sensitivity.tsv;locus_features.tsv")


def focal_panel(catalog,models,domains):
    focal = [r for r in rows(PILOT/"locus_mapping.tsv") if r["role"]=="focal"]
    keys={(r["stable_locus_key"],tid) for r in focal for tid in (r["evidence_transcript_id"],r["representative_transcript_id"])}
    samples=[r for r in models if (r["stable_locus_key"],r["transcript_id"]) in keys]
    fig,axes=plt.subplots(1,2,figsize=(13,4.95),sharey=True,layout="constrained")
    data=[]
    for y,r in enumerate(samples):
        render_gene(axes[0],r,y,PALETTE["SDR117E"])
        axes[1].hlines(y,1,int(r["protein_aa"]),color="#B0BEC3",lw=4,zorder=1)
        data.append(r|{"record":"model"})
        for hit in domains:
            if hit["stable_locus_key"]==r["stable_locus_key"] and hit["transcript_id"]==r["transcript_id"] and hit["ga"]=="True":
                code=hit["pfam_version"].split(".")[0]
                axes[1].broken_barh([(int(hit["start"]),int(hit["end"])-int(hit["start"])+1)],(y-.14,.28),
                                    facecolor=DOMAIN.get(code,"#A2A7AA"),alpha=.8,zorder=2)
                data.append(hit|{"record":"GA_domain"})
    labels = [r["transcript_id"]+(" · evidence" if r["is_evidence"]=="True" else " · tree / representative")
              if r["gene_id"]=="TRITD7Av1G026230" else r["transcript_id"] for r in samples]
    axes[0].set(yticks=range(len(samples)),yticklabels=labels,
                xlabel="Position from locus 5′ end (nt)",title="Official exon and CDS structure")
    axes[1].set(xlabel="Amino-acid position",title="Archived GA-qualified domain hits")
    axes[1].legend(handles=[Patch(facecolor=v,label=k) for k,v in DOMAIN.items() if k in {"PF07993","PF03015"}]
                   +[Patch(facecolor="#A2A7AA",label="Other GA hits")],frameon=False,fontsize=8,ncol=3,
                   loc="lower center",bbox_to_anchor=(.5,1.17))
    axes[0].invert_yaxis()
    catalog.save("10_SDR117E_focal_isoforms",fig,data,"四个 05B-1 焦点座的五条模型。Td 7A 同列 .1 和 .8。基因结构按转录方向从座的 5′ 端绘制。",
                 "Five models of the four 05B-1 focal loci, including both Td 7A isoforms. Gene structures are transcription-oriented; "
                 "domain bars come from archived GA-qualified hits.",5,"isoform_features.tsv;domain_hits.tsv;../locus_mapping.tsv")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dpi",type=int,default=320)
    args=parser.parse_args()
    catalog=Catalog(args.dpi)
    loci=table("locus_features")
    if len(loci)!=316 or len({r["stable_locus_key"] for r in loci})!=316 or any(r["locus_mapping_status"]!="MATCH" for r in loci):
        raise ValueError("绘图前须通过 316 座对账")
    models=table("isoform_features")
    domains=table("domain_hits")
    summary=table("species_family_summary")
    composition(catalog,summary)
    location(catalog,loci,table("chromosome_denominators"))
    density(catalog,table("family_distribution"))
    trait_plots(catalog,loci,models)
    protein_panel(catalog,models,domains,table("motif_occurrences"),summary)
    tree_panels(catalog,models,table("tree_tip_reconciliation"),table("tree_auxiliary_tips"))
    sensitivity_plot(catalog,table("isoform_sensitivity"),loci)
    focal_panel(catalog,models,domains)
    catalog.finish()
    print(f"已生成 {len(catalog.items)} 组矢量图、PNG、图数据和双语图注。")


if __name__=="__main__":
    main()
