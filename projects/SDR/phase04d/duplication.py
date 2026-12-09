"""用更长基因序列邻域、归档分支和谱系背景核对 SDR117E 4A／7A。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import subprocess

from Bio import Phylo
from Bio.Align import PairwiseAligner
from base import C, DIAMOND, OUT, R, RUN, SPECIES, emit, fasta, joined, key, members, put_fasta, tsv
from collinearity import hit_rows, lis

DEST=OUT/"03_duplication"
WORK=RUN/"duplication"
CASES=("Ta|TraesCS4A03G0970700","Ta|TraesCS7A03G0214000","Td|TRITD4Av1G234280","Td|TRITD7Av1G026230")
RADIUS=100
FIELDS="qseqid sseqid pident qlen slen qstart qend sstart send evalue bitscore".split()


def ordered_chains(points):
    """在不超过 250 个编码座的跨度内挑出顺序链，保留方向。"""
    out=[]
    for chrom in sorted({p[4] for p in points}):
        subset=[p for p in points if p[4]==chrom]
        for orient in (1,-1):
            minrank=min(p[1] for p in subset)
            maxrank=max(p[1] for p in subset)
            # 每个以实际命中为起点的窗口均可纳入覆盖，允许目标端基因密度不同。
            intervals=[(a,a+250) for a in sorted({p[1] for p in subset})] if maxrank-minrank>250 else [(minrank,maxrank)]
            candidates=[]
            for lo,hi in intervals:
                cand=lis([p for p in subset if lo<=p[1]<=hi],orient)
                candidates.append(cand)
            best=max(candidates,key=len)
            if best:
                out.append((orient,best))
    return sorted(out,key=lambda r:-len(r[1]))


def main():
    DEST.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    genes={}
    order=defaultdict(list)
    for r in tsv(R/"coordinates.tsv"):
        g=key(r)
        r["rank"]=int(r["rank"])
        genes[g]=r
        order[r["species"],r["chromosome"]].append(g)
    neighbors={g:order[genes[g]["species"],genes[g]["chromosome"]][max(0,genes[g]["rank"]-RADIUS):genes[g]["rank"]+RADIUS+1]
               for g in CASES}
    wanted=set().union(*map(set,neighbors.values()))
    put_fasta(WORK/"context_query.faa",
              ((g,s) for sp in {"Ta","Td"} for g,s in fasta(R/f"{sp}.faa") if g in wanted))

    def search(species):
        cmd=[DIAMOND,"blastp","--query",(WORK/"context_query.faa").resolve(),"--db",(R/species).resolve(),
             "--out",(WORK/f"{species}.tsv").resolve(),"--sensitive","--threads","3","--evalue","1e-10",
             "--max-target-seqs","0","--max-hsps","1","--outfmt","6",*FIELDS]
        with (WORK/f"{species}.log").open("wb") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        return dict(species=species,options=" ".join(map(str,cmd[1:])))

    with ThreadPoolExecutor(max_workers=3) as pool:
        emit(DEST/"search_commands.tsv",list(pool.map(search,SPECIES)))
    raw=defaultdict(dict)
    lineage_top={}
    directed={}
    for sp in SPECIES:
        for q,s,ident,cov,e,bits in hit_rows(WORK/f"{sp}.tsv"):
            if not genes[s]["placed"]=="True" or ident<50 or cov<.70 or s in CASES:
                continue
            raw[q][s]=(ident,cov,bits)
            k=(q,genes[s]["lineage"])
            prev=lineage_top.get(k,(0,None))
            if bits>prev[0]:
                lineage_top[k]=(bits,s)
            elif bits==prev[0]:
                lineage_top[k]=(bits,None)
    block_rows,anchor_rows,case_rows=[],[],[]
    for q,qs in neighbors.items():
        focal=genes[q]
        for lineage in sorted({g["lineage"] for g in genes.values() if g["placed"]=="True"}):
            points=[]
            for a in qs:
                if a in CASES:
                    continue
                b=lineage_top.get((a,lineage),(0,None))[1]
                if b:
                    points.append((genes[a]["rank"]-focal["rank"],genes[b]["rank"],a,b,genes[b]["chromosome"]))
            for i,(orient,chain) in enumerate(ordered_chains(points)[:3],1):
                if len(chain)<5:
                    continue
                rec=dict(source=q,source_chromosome=focal["chromosome"],source_locus_start=focal["start"],target_lineage=lineage,
                         rank=i,target_chromosome=chain[0][4],orientation="same" if orient==1 else "inverted",
                         target_min_bp=min(int(genes[p[3]]["start"]) for p in chain),
                         target_max_bp=max(int(genes[p[3]]["end"]) for p in chain),
                         anchors=len(chain),left=sum(p[0]<0 for p in chain),right=sum(p[0]>0 for p in chain))
                block_rows.append(rec)
                anchor_rows.extend(dict(source=q,target_lineage=lineage,block_rank=i,source_delta=p[0],target_rank=p[1],
                                        source_anchor=p[2],target_anchor=p[3],protein_identity=raw[p[2]][p[3]][0]) for p in chain)
        for other,targets in neighbors.items():
            if q==other:
                continue
            q_to_s=defaultdict(list)
            s_to_q=defaultdict(list)
            target_set=set(targets)-set(CASES)
            for a in set(qs)-set(CASES):
                for b,scores in raw[a].items():
                    if b in target_set:
                        q_to_s[a].append((scores[2],b))
                        s_to_q[b].append((scores[2],a))
            back={}
            for b, pairs in s_to_q.items():
                pairs.sort(reverse=True)
                if len(pairs)==1 or pairs[0][0]>pairs[1][0]:
                    back[b]=pairs[0][1]
            points=[]
            for a,pairs in q_to_s.items():
                pairs.sort(reverse=True)
                b=pairs[0][1]
                if (len(pairs)==1 or pairs[0][0]>pairs[1][0]) and back.get(b)==a:
                    points.append((genes[a]["rank"]-focal["rank"],genes[b]["rank"],a,b,genes[b]["chromosome"]))
            options=ordered_chains(sorted(points))
            if options:
                orient,chain=options[0]
            else:
                orient,chain=1,[]
            qrank=genes[other]["rank"]
            case_rows.append(dict(source=q,target=other,source_chromosome=focal["chromosome"],target_chromosome=genes[other]["chromosome"],
                                 anchors=len(chain),orientation="same" if orient==1 else "inverted",
                                 bilateral_left=sum(p[0]<0 and (p[1]-qrank)*orient<0 for p in chain),
                                 bilateral_right=sum(p[0]>0 and (p[1]-qrank)*orient>0 for p in chain),
                                 anchor_pairs=joined(f"{p[2]}={p[3]}" for p in chain)))
    emit(DEST/"broad_chromosome_blocks.tsv",block_rows)
    emit(DEST/"broad_chromosome_anchors.tsv",anchor_rows)
    emit(DEST/"four_locus_context.tsv",case_rows)

    directory=C/"SDR117E/strict"
    ms={key(r):r for r in members("SDR117E","strict")}
    seq=dict(fasta(directory/"input.fasta"))
    tree=Phylo.read(directory/"ml.treefile","newick")
    tips={t.name:t for t in tree.get_terminals()}
    partitions=[]
    case_tips={ms[g]["tip_id"]:g for g in CASES}
    for r in tsv(directory/"branch_support.tsv"):
        if r["joint_support_80_95"]!="True":
            continue
        a,b=[{case_tips[t] for t in r[k].split("|") if t in case_tips} for k in ("side_a","side_b")]
        if a and b:
            partitions.append(dict(edge=r["edge"],SH=r["sh_alrt"],UFBoot=r["ufboot"],
                                   focal_side_a=joined(sorted(a)),focal_side_b=joined(sorted(b)),
                                   all_tips_a=r["side_a"],all_tips_b=r["side_b"]))
    emit(DEST/"focal_tree_supported_splits.tsv",partitions)
    align=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
    lines=[]
    for g,h in combinations(CASES,2):
        a,b=ms[g]["tip_id"],ms[h]["tip_id"]
        al=align.align(seq[a].decode(),seq[b].decode())[0]
        counts=al.counts()
        name=f"{a}_{b}"
        (DEST/f"{name}.txt").write_text(str(al),encoding="utf-8")
        lines.append(dict(gene_a=g,gene_b=h,protein_a=ms[g]["original_id"],protein_b=ms[h]["original_id"],
                          aligned_identity=round(counts.identities/(counts.identities+counts.mismatches+counts.gaps),5),
                          tree_distance=round(tree.distance(tips[a],tips[b]),8),alignment=f"{name}.txt"))
    emit(DEST/"focal_protein_and_tree_distances.tsv",lines)
    rows=[]
    for r in tsv(PHASE04_EVIDENCE):
        if r["family"]=="SDR117E" and r["cohort"]=="strict" and {r["gene_a"],r["gene_b"]}.intersection(CASES):
            rows.append(r)
    emit(DEST/"focal_SDR117E_cross_species_links.tsv",rows)
    (DEST/"species_A_lineage.nwk").write_text("(Tu,(TdicA,(TaA,TdA)));\n",encoding="ascii")


PHASE04_EVIDENCE=OUT/"01_methods/replayed/pairwise_evolutionary_evidence.tsv"
if __name__=="__main__":
    main()
