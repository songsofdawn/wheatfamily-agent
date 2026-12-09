"""连接独立组装坐标、锚点切换区间和可定位的物理证据。"""
from collections import defaultdict
import gzip
from hashlib import sha256
from pathlib import Path
import re

from alternate_check import ALT, CAT, SOURCE, WORK, parse_paf, source_pos
from genome_evidence import OLD, OUT, emit, tsv
from local_synteny import HISTORY, LOCI, coordinates, read_gene_structure

ALT_GFF=CAT/"SvevoV2_all_GFF.gz"
KEYQUERIES={
    "Ta":"Ta_4A_group_boundary_right;Ta_4A_group_boundary_left",
    "Td":"Td_4A_group_boundary",
    "Tdic":"Tdic_4A_group_boundary",
}


def features_and_flanks(coords):
    genes=defaultdict(list)
    with gzip.open(ALT_GFF,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a=line.rstrip("\n").split("\t")
            if len(a)!=9 or a[0] not in {"Chr4A","Chr7A"} or a[2]!="gene" or "biotype=protein_coding_gene" not in a[8]:
                continue
            m=re.search(r"(?:^|;)ID=([^;]+)",a[8])
            if m:
                genes[a[0]].append((int(a[3]),int(a[4]),a[6],m[1]))
    for rows in genes.values():
        rows.sort()
    locs,flanks,bridges=[],[],[]
    for r in coords:
        chrom=r["chrom"]
        candidates=[x for x in genes[chrom] if x[0]<=r["target_end"] and x[1]>=r["target_start"]]
        if not candidates:
            continue
        focus=max(candidates,key=lambda g:min(g[1],r["target_end"])-max(g[0],r["target_start"]))
        i=genes[chrom].index(focus)
        center="TdSvevo2|"+focus[3]
        if any(x["locus"]==center for x in locs):
            continue
        gene_fields,transcripts,nodes=read_gene_structure(ALT_GFF,[focus[3]])
        bridges.append(dict(anchor_query=r["query"],alt_locus=center,chromosome=chrom,
                            start=focus[0],end=focus[1],strand=focus[2],genomic_overlap=(
                                min(focus[1],r["target_end"])-max(focus[0],r["target_start"])+1),
                            evidence_level="基因组支持",accession="Svevo Rel.2.0",source=SOURCE))
        for tid,(_,kind,strand) in transcripts.items():
            ss=sorted(nodes[tid],key=lambda e:e[1],reverse=strand=="-")
            exons=[f"{a}-{b}" for typ,a,b,phase in ss if typ=="exon"]
            cdss=[f"{a}-{b}:{phase}" for typ,a,b,phase in ss if typ=="CDS"]
            locs.append(dict(locus=center,species="Td",assembly="Svevo Rel.2.0",assembly_name="Svevo Rel.2.0",
                             chromosome=chrom,gene_start_1based=focus[0],gene_end_1based=focus[1],gene_strand=focus[2],
                             context_role="independent_Svevo_assembly",representative_protein="NA_not_assigned",
                             transcript_id=tid,transcript_kind=kind,exon_count=len(exons),CDS_parts=len(cdss),
                             CDS_coordinates_phase=";".join(cdss),exon_coordinates=";".join(exons),
                             official_GFF3="https://graingenes.org/ggds/whe-svevo2/tracks/all.s.gff.gz",
                             coordinates_source="independent_official_GFF3",evidence_level="基因组支持"))
        for idx,(a,b,strand,g) in enumerate(genes[chrom]):
            off=idx-i
            d=(a+b)//2-(focus[0]+focus[1])//2
            if abs(off)>100 and abs(d)>5_000_000:
                continue
            flanks.append(dict(locus=center,gene="TdSvevo2|"+g,species="Td",assembly="Svevo Rel.2.0",
                      chromosome=chrom,gene_start=a,gene_end=b,strand=strand,rank_offset=off,midpoint_offset_bp=d,
                      left_right="left" if off<0 else "right" if off>0 else "center",
                      inside_20=abs(off)<=20,inside_50=abs(off)<=50,inside_100=abs(off)<=100,
                      inside_1Mb=abs(d)<=1_000_000,inside_5Mb=abs(d)<=5_000_000,protein="NA_not_assigned",
                      evidence_level="基因组支持"))
    return locs,flanks,bridges


def switch_brackets(paf_rows, original):
    strong = []
    for r in tsv(OUT/"SDR117E_Anchor_Switch_Screen.tsv"):
        if "4A" not in r["source_chromosome"] or r["target_lineage"] not in {"Tu","Hv","Aet","Sc"}:
            continue
        left=re.sub(r"[A-Z]$","",r["left_target_chr"])
        right=re.sub(r"[A-Z]$","",r["right_target_chr"])
        if {left,right}!={"4","7"}:
            continue
        sp=r["source"].split("|")[0]
        low,high=int(r["source_left_gene_end"]),int(r["source_right_gene_start"])
        allowed=KEYQUERIES[sp].split(";")
        def mapped(position):
            hits=[]
            for name in allowed:
                g=original[name]
                if not int(g["start"])<=position<=int(g["end"]):
                    continue
                for h in paf_rows.get(name,[]):
                    if h["chrom"]!="Chr4A" or h["MAPQ"]<30 or h["identity"]<.80:
                        continue
                    offset=position-int(g["start"])
                    if h["qstart"]<=offset<h["qend"]:
                        alt=source_pos(h,offset)
                        if alt is not None:
                            hits.append((h["matches"],alt,h["strand"],h))
            return max(hits,key=lambda x:x[0],default=(0,None,"NA",None))
        a,b=mapped(low),mapped(high)
        same=a[3] is not None and a[3] is b[3]
        if same:
            result="both_anchor_endpoints_within_one_independent_alignment"
        elif a[1] is not None and b[1] is not None:
            result="both_endpoints_lifted_separately"
        else:
            result="one_or_both_endpoint_positions_unresolved"
        strong.append(r|dict(independent_assembly="Svevo Rel.2.0",independent_chromosome="Chr4A",
                                 independent_left_anchor_end=a[1] or "NA",independent_right_anchor_start=b[1] or "NA",
                                 independent_left_orientation=a[2],independent_right_orientation=b[2],
                                 independent_resolution=result,exact_rearrangement_breakpoint="unknown",
                                 independent_evidence_level="基因组支持" if a[1] and b[1] else "计算预测",source_url=SOURCE))
    return strong


def region_neighbors():
    genes,order=coordinates()
    primary={
        "G05":["Tdic|TRIDC6BG000520"],
        "G04":["Tdic|TRIDC4AG051780","Ta|TraesCS4A03G0852900","Tdic|TRIDC5BG078880"],
        "G07":["Ta|TraesCS3A03G1031600","Ta|TraesCS3B03G1181400","Td|TRITD3Av1G250940"],
    }
    chosen=list(tsv(OUT/"candidate_transcript_evidence.tsv"))
    rows=[]
    for region,refs in primary.items():
        model=next(r for r in chosen if r["region"]==region)
        species=model["species"]
        chrom=model["chromosome"]
        start,end=int(model["start_1based"]),int(model["end_1based"])
        chain=order[species,chrom]
        sides=([k for k in chain if genes[k]["end"]<start][-5:], [k for k in chain if genes[k]["start"]>end][:5])
        for side,f in zip(("left","right"),sides,strict=True):
            for key in f:
                g=genes[key]
                rows.append(dict(region=region,kind="candidate_adjacent",center=region,gene=key,species=species,
                                 chromosome=chrom,start=g["start"],end=g["end"],strand=g["strand"],side=side,
                                 evidence_level="基因组支持"))
        for ref in refs:
            r=genes[ref]
            for key in order[r["species"],r["chromosome"]][max(0,r["rank"]-5):r["rank"]+6]:
                g=genes[key]
                delta=g["rank"]-r["rank"]
                rows.append(dict(region=region,kind="related_annotated_gene_neighborhood",center=ref,gene=key,
                                 species=g["species"],chromosome=g["chromosome"],start=g["start"],end=g["end"],
                                 strand=g["strand"],side="left" if delta<0 else "right" if delta>0 else "center",
                                 evidence_level="基因组支持"))
    return rows


def main():
    coords=OUT/"SDR117E_Locus_Coordinates.tsv"
    order=OUT/"SDR117E_Flanking_Gene_Order.tsv"
    original={r["query"]:r for r in tsv(OUT/"SDR117E_Independent_Query_Intervals.tsv")}
    seq=WORK/"official_reference_queries.fa"
    digest=sha256(seq.read_bytes()).hexdigest()[:12]
    options=list(parse_paf(WORK/f"Chr4A_{digest}.paf"))+list(parse_paf(WORK/f"Chr7A_{digest}.paf"))
    by_query=defaultdict(list)
    for r in options:
        by_query[r["query"]].append(r)
    focal=[]
    for key in list(LOCI)[:6]:
        name=key.replace("|","_")
        chrom="Chr"+original[name]["chromosome"]
        same=[r for r in by_query[name] if r["chrom"]==chrom]
        if same:
            focal.append(max(same,key=lambda x:x["matches"]))
    updated,flanks,bridges=features_and_flanks([r for r in focal if r["query"].startswith("Td_")])
    emit(coords,[r for r in tsv(coords) if not r["locus"].startswith("TdSvevo2|")]+updated)
    emit(order,[r for r in tsv(order) if not r["locus"].startswith("TdSvevo2|")]+flanks)
    emit(OUT/"SDR117E_Independent_Locus_Models.tsv",bridges)
    emit(OUT/"SDR117E_Breakpoint_Evidence.tsv",switch_brackets(by_query,original))
    emit(OUT/"candidate_related_neighborhoods.tsv",region_neighbors())
    print(f"{len(updated)} 条独立组装转录本结构记录，{len(flanks)} 个独立组装邻近基因位置")


if __name__=="__main__":
    main()
