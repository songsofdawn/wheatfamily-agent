"""从正式 TSV 重绘七物种描述性图表。"""
from collections import Counter, defaultdict
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from stage import BT, OUT, SPECIES, dump, emit, indexed, tsv
from evidence import STATUSES

vendor = OUT/"runs/plot_deps"
if vendor.is_dir():
    sys.path.append(str(vendor))
os.environ.setdefault("MPLCONFIGDIR",str(OUT/"runs/matplotlib"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager, ticker
from matplotlib.colors import PowerNorm
import numpy as np


C = OUT/"comparison"
COLORS = ("#176663","#72A889","#DDD1A5","#A25145")
FAMILY_COLORS = ("#195976","#6D9A94","#D6AF69","#8A6C77","#B7BEC5")


def save(fig, name, note):
    fig.text(.015,.013,"暂定规程 v0.3  ·  "+note,fontsize=8,color="#3d4d59")
    fig.tight_layout(rect=(0,.04,1,1),pad=1.2)
    fig.savefig(HERE/f"{name}.svg",facecolor="white")
    fig.savefig(HERE/f"{name}.png",dpi=150,facecolor="white")
    plt.close(fig)


def stacked(name, rows, categories, category_names, title, ylabel, note, colors=COLORS, id_key="species"):
    emit(HERE/f"{name}.tsv",rows)
    fig, ax = plt.subplots(figsize=(8.6,5.1))
    x = np.arange(len(rows))
    baseline = np.zeros(len(x))
    for key,title_label,color in zip(categories,category_names,colors,strict=False):
        values = [float(r[key]) for r in rows]
        ax.bar(x,values,bottom=baseline,label=title_label,color=color,width=.68)
        baseline += values
    ax.set_xticks(x,[r[id_key] for r in rows])
    ax.set_title(title,loc="left",pad=17)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0,max(baseline)*1.15 if max(baseline)>0 else 1)
    ax.legend(loc="upper right",frameon=False,ncol=min(len(categories),3),fontsize=9)
    save(fig,name,note)


def heatmap(name, rows, title, note):
    emit(HERE/f"{name}.tsv",rows)
    values = np.array([[int(r[s]) for s in SPECIES] for r in rows])
    fig,ax = plt.subplots(figsize=(8,max(5,.29*len(rows)+1.5)))
    image = ax.imshow(values,cmap="YlGnBu",norm=PowerNorm(gamma=.55,vmin=0,vmax=max(1,int(values.max()))),aspect="auto")
    ax.set_xticks(range(len(SPECIES)),SPECIES)
    ax.set_yticks(range(len(rows)),[r["family"] for r in rows],fontsize=8)
    ax.tick_params(length=0)
    ax.set_title(title,loc="left",pad=14)
    for i,row in enumerate(values):
        for j,count in enumerate(row):
            if count:
                ax.text(j,i,str(count),ha="center",va="center",fontsize=7,color="white" if image.norm(count)>.68 else "#16333E")
    fig.colorbar(image,ax=ax,shrink=.67,label="独立基因座数")
    save(fig,name,note)


def draw():
    font = Path(os.environ.get("WINDIR","C:/Windows"))/"Fonts/simhei.ttf"
    if font.is_file():
        font_manager.fontManager.addfont(str(font))
        matplotlib.rcParams["font.family"] = font_manager.FontProperties(fname=font).get_name()
    matplotlib.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
        "axes.labelcolor":"#203847","axes.titlecolor":"#153748","xtick.color":"#203847","ytick.color":"#203847",
        "axes.grid":True,"grid.alpha":.17,"axes.axisbelow":True,"svg.fonttype":"path","axes.unicode_minus":False})
    summary = list(tsv(C/"species_SDR_summary.tsv"))
    stacked("01_species_classification",[{k:r[k] for k in ("species",*STATUSES)} for r in summary],STATUSES,
            ("高置信","可能","争议","排除"),"七个麦族物种的 SDR 候选与身份分类","候选基因座数",
            "困难阴性叠加后  ·  一座只计一次")
    families = list(tsv(C/"family_provisional_accepted_matrix.tsv"))
    used = [r for r in families if any(int(r[s]) for s in SPECIES)]
    used.sort(key=lambda r:(-sum(int(r[s]) for s in SPECIES),r["family"]))
    heatmap("02_provisional_family_heatmap",used,"正式编号家族的暂定接纳分布",
            "家族竞争座和历史参考分组单列  ·  空格表示流程未计入")
    strict = indexed(tsv(C/"family_strict_comparison_matrix.tsv"),"family")
    records = [dict(family=r["family"],strict=sum(int(strict[r["family"]][s]) for s in SPECIES),
                    accepted=sum(int(r[s]) for s in SPECIES)) for r in used]
    emit(HERE/"03_strict_and_provisional.tsv",records)
    fig,ax = plt.subplots(figsize=(8,max(5,.31*len(records)+1.5)))
    y = np.arange(len(records))
    ax.barh(y,[r["accepted"] for r in records],height=.65,color="#B4D1C8",label="暂定接纳")
    ax.barh(y,[r["strict"] for r in records],height=.36,color="#196260",label="严格比较")
    ax.set(yticks=y,yticklabels=[r["family"] for r in records],xlabel="七物种合计独立基因座数")
    ax.invert_yaxis()
    ax.set_title("严格比较集合与暂定接纳集合",loc="left",pad=14)
    ax.legend(frameon=False)
    save(fig,"03_strict_and_provisional","按正式编号家族统计  ·  严格集合是暂定接纳集合的子集")

    bins = ("1","2","3–5","6–10",">10")
    counts = Counter()
    for directory in (OUT,BT):
        for row in tsv(directory/"inventory/isoform_count_distribution.tsv"):
            if row["population"]=="coding_genes" and row["measure"]=="proteins":
                n=int(row["isoforms"])
                key = "0" if not n else "1" if n==1 else "2" if n==2 else "3–5" if n<=5 else "6–10" if n<=10 else ">10"
                counts[row["species"],key] += int(row["gene_count"])
    dist = [dict(species=s,**{key:100*counts[s,key]/sum(counts[s,k] for k in (*bins,"0")) for key in bins}) for s in SPECIES]
    stacked("04_protein_isoforms",dist,bins,bins,"编码座的官方蛋白异构体分布","编码座比例（%）",
            "以该物种正式注释的编码座为分母  ·  异构体差异与注释体系有关",FAMILY_COLORS)

    rescued = defaultdict(set)
    structured = defaultdict(set)
    for r in tsv(OUT/"audit/isoform_specific_member_audit.tsv"):
        s,gid = r["species"],r["gene_id"]
        rescued[s].add(gid)
        if r["core_coverage_passed"]=="True" or r["far_pair"]=="True":
            structured[s].add(gid)
    rows = [dict(species=s,covered_domain=len(structured[s]),other_v03=len(rescued[s]-structured[s])) for s in SPECIES]
    stacked("05_nonrepresentative_support",rows,("covered_domain","other_v03"),("达标核心域或 FAR","其他接纳证据"),
            "非代表异构体支持的 SDR 基因座","独立基因座数",
            "历史救援与全异构体证据子集  ·  逐座自动审核  ·  人工独立复核待完成")

    stats = indexed([row for directory in (OUT,BT) for row in tsv(directory/"inventory/dedup_summary.tsv")],"species")
    raw = {r["species"]:int(r["official_protein_isoforms"]) for r in summary}
    rows = [dict(species=s,original=raw[s],unique=stats[s]["unique_sequences"],redundant=stats[s]["redundant_proteins"],
                 theoretical_reduction_percent=round(int(stats[s]["redundant_proteins"])*100/raw[s],5)) for s in SPECIES]
    emit(HERE/"06_exact_sequence_dedup.tsv",rows)
    fig,ax = plt.subplots(figsize=(8.6,4.7))
    bars = ax.bar([r["species"] for r in rows],[r["theoretical_reduction_percent"] for r in rows], color="#4F8191",width=.65)
    ax.bar_label(bars,fmt="%.1f%%",padding=4)
    ax.margins(y=.25)
    ax.set_title("完全相同蛋白的理论目标减少比例",loc="left",pad=15)
    ax.set_ylabel("可减少目标比例（%）")
    save(fig,"06_exact_sequence_dedup","正式搜索覆盖全部原始异构体  ·  原生搜索空间的去重等价性未通过")

    poly = ("Ta","Td","Tdic")
    groups = ("A","B","D","unplaced_or_uncertain")
    counter = Counter()
    for r in tsv(C/"subgenome_family_distribution.tsv"):
        if r["status"] in {"high_confidence","probable"}:
            counter[r["species"],r["subgenome"]] += int(r["loci"])
    rows = [dict(species=s,**{g:counter[s,g] for g in groups}) for s in poly]
    stacked("07_polyploid_subgenomes",rows,groups,("A","B","D","未定位／不确定"),"三个多倍体物种的亚基因组分布",
            "暂定接纳基因座数","依据 Phase 01 染色体注释  ·  暂定接纳集合",FAMILY_COLORS)

    names = ("SDR108E","SDR115E","SDR93E","SDR114C","SDR117E","SDR119C","SDR368C","SDR460A")
    levels = ["high_confidence","provisional_accepted","ambiguous"]
    matrices = {k:indexed(tsv(C/f"family_{k}_matrix.tsv"),"family") for k in levels}
    rows = []
    for f in names:
        counts = [sum(int(matrices[k][f][s]) for s in SPECIES) for k in levels]
        rows.append(dict(family=f,confident=counts[0],other_accepted=counts[1]-counts[0],ambiguous=counts[2]))
    stacked("08_focal_family_evidence",rows,("confident","other_accepted","ambiguous"),
            ("高置信及家族支持","其他暂定接纳","争议家族证据"),"重点 SDR 家族的证据级别",
            "七物种基因座数","一个争议座可在多个家族出现  ·  SDR108E、SDR115E、SDR93E 边界待复核",
            FAMILY_COLORS,id_key="family")
    dump(HERE/"figure_manifest.json",dict(matplotlib=matplotlib.__version__,format=["svg","png"],protocol="v0.3_provisional",
         files=sorted(p.name for p in HERE.glob("0*") if p.suffix in {".svg",".png",".tsv"})))


if __name__ == "__main__":
    draw()
