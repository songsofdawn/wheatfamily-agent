"""在历史坐标和未截断蛋白结果上复核 SDR117E 邻域，另搜索外部侧翼。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
import gzip
from pathlib import Path
import re
import subprocess

from genome_evidence import OUT, SDR, emit, fasta, put_fasta, tsv
from common import DIAMOND
from collinearity import hit_rows, lis

HISTORY = SDR / "phase04/runs"
OLD = SDR / "phase04d/03_duplication"
OLD_RAW = SDR / "phase04d/runs/duplication"
WORK = OUT / "runs/synteny"
LOCI = {
    "Ta|TraesCS4A03G0970700": "4A_focal",
    "Ta|TraesCS7A03G0214000": "7A_focal",
    "Td|TRITD4Av1G234280": "4A_focal",
    "Td|TRITD7Av1G026230": "7A_focal",
    "Tdic|TRIDC4AG058480": "4A_new_collinear_candidate",
    "Tdic|TRIDC7AG010200": "7A_collinear_candidate",
    "Tu|TuG1812G0700000885.01": "group_7_shared_outgroup",
    "Aet|AET7Gv20235800": "group_7_shared_outgroup",
    "Hv|HORVU.MOREX.r3.7HG0648980": "group_7_shared_outgroup",
    "Sc|SECCE4Rv1G0268040": "4R_shared_outgroup",
}
RAW_SOURCES = tuple(list(LOCI)[:4])
COMPARISONS = [(source,target) for source in list(LOCI)[:6] for target in LOCI if source != target]
RADIUS = 260


def coordinates():
    genes = {}
    scaffold = defaultdict(list)
    for r in tsv(HISTORY / "coordinates.tsv"):
        if r["placed"] != "True":
            continue
        key = r["species"]+"|"+r["gene_id"]
        for field in ("rank","start","end"):
            r[field] = int(r[field])
        genes[key] = r
        scaffold[r["species"],r["chromosome"]].append(key)
    for chain in scaffold.values():
        chain.sort(key=lambda name:genes[name]["rank"])
        assert all(genes[name]["rank"] == i for i,name in enumerate(chain))
    return genes,scaffold


def neighbors(genes,scaffold,center,radius):
    a=genes[center]
    chain=scaffold[a["species"],a["chromosome"]]
    return chain[max(0,a["rank"]-radius):a["rank"]+radius+1]


def seq_query(ids, path):
    by_species=defaultdict(set)
    for key in ids:
        by_species[key.split("|",1)[0]].add(key)
    put_fasta(path,((k,s) for sp, keys in sorted(by_species.items()) for k,s in fasta(HISTORY/f"{sp}.faa") if k in keys))


def raw_and_supplement(genes, windows):
    archived_queries = set(dict(fasta(OLD_RAW/"context_query.faa")))
    missing = {g for center in list(LOCI)[:6] for g in windows[center]} - archived_queries
    WORK.mkdir(exist_ok=True,parents=True)
    qfile=WORK/"supplement.faa"
    seq_query(missing,qfile)
    assert len(dict(fasta(qfile))) == len(missing)
    species = sorted({g["species"] for g in genes.values()})
    fields="qseqid sseqid pident qlen slen qstart qend sstart send evalue bitscore".split()
    def search(sp):
        output=WORK/f"{sp}.tsv"
        command=[DIAMOND,"blastp","--query",qfile.resolve(),"--db",(HISTORY/sp).resolve(),"--out",output.resolve(),
                 "--sensitive","--threads","3","--evalue","1e-10","--max-target-seqs","0","--max-hsps","1","--outfmt","6",*fields]
        if not output.is_file():
            part=output.with_suffix(".part")
            dispatched=[part.resolve() if x==output.resolve() else x for x in command]
            with (WORK/f"{sp}.log").open("wb") as log:
                subprocess.run(dispatched,stdout=log,stderr=subprocess.STDOUT,check=True)
            part.replace(output)
        return dict(species=sp,supplemental_queries=len(missing),historical_queries=len(archived_queries),
                    cutoff_evalue=1e-10,max_targets="unlimited",source="Phase04D_unlimited_plus_new_flanking_only")
    with ThreadPoolExecutor(max_workers=2) as pool:
        emit(OUT/"local_anchor_search_parameters.tsv",list(pool.map(search,species)))
    accepted=defaultdict(dict)
    for sp in species:
        for path in (OLD_RAW/f"{sp}.tsv", WORK/f"{sp}.tsv"):
            for q,s,ident,cov,e,bits in hit_rows(path):
                if s in genes and q in genes and ident>=50 and cov>=.70:
                    accepted[q][s]=(ident,cov,bits,e)
    return accepted


def top_unique(scores):
    by_score=sorted(scores,reverse=True)
    if not by_score or (len(by_score)>1 and by_score[0][0]==by_score[1][0]):
        return None
    return by_score[0][1]


def reciprocal_pairs(source, target, source_genes, target_genes, scores):
    possibilities = defaultdict(list)
    pairs = defaultdict(list)
    for a in source_genes:
        if a == source:
            continue
        for b in scores[a].keys() & target_genes:
            if b in (a, target):
                continue
            bits = scores[a][b][2]
            possibilities[a].append((bits,b))
            pairs[b].append((bits,a))
    back={b:top_unique(xs) for b,xs in pairs.items()}
    return [(a,b) for a,xs in possibilities.items() if (b:=top_unique(xs)) and back[b]==a]


def pair_rows(genes,windows,scores):
    details, summaries = [], []
    for source,target in COMPARISONS:
        a,b=genes[source],genes[target]
        for scale in ("20genes","50genes","100genes","1Mb","5Mb"):
            def subset(center):
                f=genes[center]
                gd=f["rank"]
                mid=(f["start"]+f["end"])//2
                if scale.endswith("genes"):
                    cutoff=int(scale[:-5])
                    return {k for k in windows[center] if abs(genes[k]["rank"]-gd)<=cutoff}
                cutoff=int(scale[:-2])*1_000_000
                return {k for k in windows[center] if abs((genes[k]["start"]+genes[k]["end"])//2-mid)<=cutoff}
            sg,tg=subset(source),subset(target)
            raw=reciprocal_pairs(source,target,sg,tg,scores)
            points=sorted((genes[x]["rank"]-a["rank"],genes[y]["rank"],x,y,b["chromosome"]) for x,y in raw)
            chains=[(sign,lis(points,sign)) for sign in (1,-1)]
            orient,chain=max(chains,key=lambda x:len(x[1]))
            on_chain={(x,y) for _,_,x,y,_ in chain}
            strand_total=sum((genes[x]["strand"]==genes[y]["strand"])==(orient==1) for _,_,x,y,_ in chain)
            lo=min((genes[x]["start"] for _,_,x,_,_ in chain),default="NA")
            hi=max((genes[x]["end"] for _,_,x,_,_ in chain),default="NA")
            summaries.append(dict(source=source,target=target,scale=scale,source_chromosome=a["chromosome"],
                target_chromosome=b["chromosome"],source_neighbor_count=len(sg)-1,target_neighbor_count=len(tg)-1,
                reciprocal_unique_pairs=len(raw),chain_anchors=len(chain),orientation=("same" if orient==1 else "inverted") if chain else "NA",
                same_orientation_chain=len(chains[0][1]),inverted_orientation_chain=len(chains[1][1]),
                source_left=sum(i<0 and (j-b["rank"])*orient<0 for i,j,_,_,_ in chain),
                source_right=sum(i>0 and (j-b["rank"])*orient>0 for i,j,_,_,_ in chain),
                strand_matches_chain=strand_total,first_source_anchor_start=lo,last_source_anchor_end=hi,
                evidence_level="计算预测",relationship="local_orthology_or_paralogy_candidates"))
            for x,y in sorted(raw,key=lambda p:genes[p[0]]["rank"]):
                gx,gy=genes[x],genes[y]
                identity,cov,bits,e=scores[x][y]
                details.append(dict(source=source,target=target,scale=scale,source_gene=x,target_gene=y,
                    source_rank_offset=gx["rank"]-a["rank"],target_rank_offset=gy["rank"]-b["rank"],
                    source_start=gx["start"],source_end=gx["end"],source_gene_strand=gx["strand"],
                    target_start=gy["start"],target_end=gy["end"],target_gene_strand=gy["strand"],
                    DIAMOND_identity=identity,bidirectional_coverage=cov,bits=bits,evalue=e,
                    in_longest_collinear_chain=(x,y) in on_chain,reciprocal_scope="both_defining_windows",
                    evidence_level="计算预测"))
    return details,summaries


def ancestry_runs(genes,windows,scores):
    # 在完整已放置的目标 A 谱系中，按唯一最高分取染色体，避免用预设 4A/7A 限制产生切换。
    anchors, switches = [], []
    for source in list(LOCI)[:6]:
        a=genes[source]
        for lineage in ("Tu","Aet","Hv","Sc","TdicA","TaA","TdA","TdicB","TaB","TdB","TaD"):
            if lineage==a["lineage"]:
                continue
            dominant=[]
            for key in windows[source]:
                if key==source:
                    continue
                destination=top_unique((v[2],z) for z,v in scores[key].items() if genes[z]["lineage"]==lineage)
                if destination:
                    d=genes[destination]
                    delta=genes[key]["rank"]-a["rank"]
                    dominant.append((delta,key,destination,d["chromosome"]))
                    anchors.append(dict(source=source,target_lineage=lineage,source_delta=delta,source_gene=key,
                        source_start=genes[key]["start"],source_end=genes[key]["end"],source_strand=genes[key]["strand"],
                        target_gene=destination,target_chromosome=d["chromosome"],target_rank=d["rank"],
                        target_start=d["start"],target_end=d["end"],target_strand=d["strand"],scope="whole_target_lineage"))
            runs=[(chrom,list(group)) for chrom,group in groupby(dominant,key=lambda row:row[3])]
            filtered=[(ch,rr) for ch,rr in runs if len(rr)>=4 and rr[-1][0]-rr[0][0] <= 4*len(rr)]
            for (ch1,left),(ch2,right) in zip(filtered,filtered[1:]):
                if ch1==ch2:
                    continue
                x,y=left[-1],right[0]
                if y[0]-x[0]>40:
                    continue
                gl,gr=genes[x[1]],genes[y[1]]
                switches.append(dict(source=source,target_lineage=lineage,left_target_chr=ch1,right_target_chr=ch2,
                    left_run_support=len(left),right_run_support=len(right),left_source_gene=x[1],right_source_gene=y[1],
                    source_chromosome=a["chromosome"],source_left_gene_end=gl["end"],source_right_gene_start=gr["start"],
                    delta_left=x[0],delta_right=y[0],candidate_gap_bp=gr["start"]-gl["end"]-1,
                    source_to_left_distance=a["start"]-gl["end"],left_target_gene=x[2],right_target_gene=y[2],
                    evidence_level="计算预测",status="anchor_switch_bracket_only"))
    return anchors,switches


def read_gene_structure(path, keys):
    gene_keys=set(keys)
    transcripts={}
    nodes=defaultdict(list)
    gene_rows={}
    with gzip.open(path,"rt",encoding="utf-8") as handle:
        for raw in handle:
            if raw.startswith("#"):
                continue
            f=raw.rstrip("\n").split("\t")
            if len(f)!=9:
                continue
            attrs=dict(piece.split("=",1) for piece in f[8].split(";") if "=" in piece)
            feature=attrs.get("ID","").split(":",1)[-1]
            parents=[p.split(":",1)[-1] for p in attrs.get("Parent","").split(",")]
            if feature in gene_keys and f[2] in ("gene","pseudogene"):
                gene_rows[feature]=(f[0],int(f[3]),int(f[4]),f[6],f[2])
            if f[2] in {"mRNA","transcript","pseudogenic_transcript"}:
                for parent in parents:
                    if parent in gene_keys:
                        transcripts[feature]=(parent,f[2],f[6])
            if f[2] in {"CDS","exon"}:
                for parent in parents:
                    if parent in transcripts:
                        nodes[parent].append((f[2],int(f[3]),int(f[4]),f[7]))
    return gene_rows,transcripts,nodes


def locus_structures(genes, sources):
    structures = []
    for sp in sorted({genes[k]["species"] for k in LOCI}):
        wanted=[k.split("|",1)[1] for k in LOCI if genes[k]["species"]==sp]
        gff=Path(sources[sp,"gff3"]["local_path"])
        gene_rows,transcripts,nodes=read_gene_structure(gff,wanted)
        for name in wanted:
            key=sp+"|"+name
            coords=genes[key]
            location=(coords["chromosome"],coords["start"],coords["end"],coords["strand"])
            if name in gene_rows:
                location=gene_rows[name][:4]
            tx=[(t,data) for t,data in transcripts.items() if data[0]==name] or [("NA",(name,"NA",location[3]))]
            for tid, (_,kind,strand) in tx:
                ss=sorted(nodes[tid],key=lambda x:x[1],reverse=strand=="-")
                cds=[f"{lo}-{hi}:{p}" for typ,lo,hi,p in ss if typ=="CDS"]
                exons=[f"{lo}-{hi}" for typ,lo,hi,_ in ss if typ=="exon"]
                structures.append(dict(locus=key,species=sp,assembly=sources[sp,"genome"]["assembly_accession"],
                        assembly_name=sources[sp,"genome"]["assembly_name"],chromosome=location[0],gene_start_1based=location[1],
                        gene_end_1based=location[2],gene_strand=location[3],context_role=LOCI[key],
                        representative_protein=coords["representative_protein"],transcript_id=tid,transcript_kind=kind,
                        exon_count=len(exons),CDS_parts=len(cds),CDS_coordinates_phase=";".join(cds) or "NA",
                        exon_coordinates=";".join(exons) or "NA",official_GFF3=gff.as_posix(),
                        coordinates_source="official_GFF3" if name in gene_rows else "Phase04_coordinate_fallback",
                        evidence_level="基因组支持"))
    return structures


def main():
    genes, scaffold = coordinates()
    sources={(r["species_id"],r["file_type"]):r for r in tsv("database/metadata/genome_manifest.tsv")}
    windows={center:neighbors(genes,scaffold,center,RADIUS) for center in LOCI}
    flank=[]
    for center, chain in windows.items():
        c=genes[center]
        mid=(c["start"]+c["end"])//2
        for gene in chain:
            g=genes[gene]
            delta=g["rank"]-c["rank"]
            bp_delta=(g["start"]+g["end"])//2-mid
            flank.append(dict(locus=center,gene=gene,species=g["species"],assembly=sources[g["species"],"genome"]["assembly_accession"],
                chromosome=g["chromosome"],gene_start=g["start"],gene_end=g["end"],strand=g["strand"],rank_offset=delta,
                midpoint_offset_bp=bp_delta,left_right="left" if delta<0 else "right" if delta>0 else "center",
                inside_20=abs(delta)<=20,inside_50=abs(delta)<=50,inside_100=abs(delta)<=100,
                inside_1Mb=abs(bp_delta)<=1_000_000,inside_5Mb=abs(bp_delta)<=5_000_000,protein=g["representative_protein"],
                evidence_level="基因组支持"))
    structures=locus_structures(genes,sources)
    emit(OUT/"SDR117E_Locus_Coordinates.tsv",structures)
    emit(OUT/"SDR117E_Flanking_Gene_Order.tsv",flank)
    scores=raw_and_supplement(genes,windows)
    details,summaries=pair_rows(genes,windows,scores)
    emit(OUT/"SDR117E_Local_Synteny.tsv",details)
    emit(OUT/"breakpoint_comparison.tsv",summaries)
    anchors,switches=ancestry_runs(genes,windows,scores)
    emit(OUT/"SDR117E_Wide_Flank_Anchors.tsv",anchors)
    emit(OUT/"SDR117E_Anchor_Switch_Screen.tsv",switches,fields=list(switches[0]) if switches else
         ["source","target_lineage","left_target_chr","right_target_chr","evidence_level","status"])
    focal=[]
    for s in RAW_SOURCES:
        for t in LOCI:
            if t in scores[s]:
                ident,cov,bits,e=scores[s][t]
                focal.append(dict(source=s,target=t,identity=ident,bidirectional_coverage=cov,bits=bits,evalue=e,
                                 phase04d_source=(OLD_RAW/f"{genes[t]['species']}.tsv").as_posix(),evidence_level="计算预测"))
    emit(OUT/"SDR117E_Focal_Protein_Hits.tsv",focal)
    print(f"{len(LOCI)} 个位点、{len(structures)} 条 GFF3 异构体记录、{len(flank)} 个窗口基因位置、{len(switches)} 条未证实的锚点切换区间")


if __name__ == "__main__":
    main()
