"""双侧锚点投影、局部基因组搜索、缺位来源审计。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
from urllib.parse import unquote

from collinearity import DEST, lis, local_points, run
from common import A, C, CORE, OUT, RUN, SPECIES, emit, fasta, joined, key, manifest, members, put_fasta, tsv

MAX_BP = 750_000
BLAST = next(Path(".venv/phase02/blast").rglob("tblastn.exe")).resolve()


def projection(points, genes):
    candidates = []
    for chrom, pts in points.items():
        for direction in (1, -1):
            for a in (p for p in pts if p[0]<0):
                for b in (p for p in pts if p[0]>0 and 0<(p[1]-a[1])*direction<=24):
                    left = lis([p for p in pts if p[0]<=a[0] and 0<=(a[1]-p[1])*direction<=24],direction)
                    right = lis([p for p in pts if p[0]>=b[0] and 0<=(p[1]-b[1])*direction<=24],direction)
                    if min(len(left),len(right))<2:
                        continue
                    lo, hi = sorted((a,b), key=lambda p:p[1])
                    start, end = genes[lo[3]]["end"]+1, genes[hi[3]]["start"]-1
                    if start <= end:
                        score = (min(len(left),len(right)),len(left)+len(right),
                                 -(abs(a[0])+abs(b[0])+abs(a[1]-b[1])))
                        candidates.append((score, chrom, start, end, lo[3], hi[3]))
    if not candidates:
        return "no_bilateral_projection", None
    score = max(r[0] for r in candidates)
    top = sorted({r[1:] for r in candidates if r[0]==score})
    if len(top) != 1:
        return "multiple_equivalent_intervals", None
    return "unique_projection", top[0]


def select_windows(genes, order, best, near, focus, blocks):
    lineage_species = {g["lineage"]:g["species"] for g in genes.values() if g["placed"]}
    supported = defaultdict(set)
    for b in blocks:
        supported[b["family"], b["gene_a"], b["lineage_b"]].add(b["gene_b"])
        supported[b["family"], b["gene_b"], b["lineage_a"]].add(b["gene_a"])
    strict = {f:{key(r) for r in members(f,"strict")} for f in CORE}
    rows, windows = [], {}
    for family in CORE:
        for a, m in sorted(focus[family].items()):
            ga = genes[a]
            for line,species in sorted(lineage_species.items()):
                if ga["lineage"]==line:
                    continue
                known = supported[family,a,line]
                row = dict(family=family, source_gene=a, source_protein=m["original_id"],
                           source_in_strict=a in strict[family], target_species=species,target_lineage=line,
                           retained_loci=joined(sorted(known)), strict_retained_loci=joined(sorted(known & strict[family])),
                           window_id="NA", target_chr="NA", start="NA",end="NA",left_flank="NA",right_flank="NA",
                           gff_protein_coding_in_window="NA", annotated_protein_homologs="NA")
                status = "retained_collinear_copy" if known else "source_unplaced"
                if not known and ga["placed"]:
                    points = local_points(a,line,order,genes,best,reciprocal=False)
                    status, interval = projection(points,genes)
                    if interval:
                        chrom, start, end, g1, g2 = interval
                        ids = order[species,chrom][genes[g1]["rank"]+1:genes[g2]["rank"]]
                        homologs = [b for b in ids if b in near[a]]
                        row.update(target_chr=chrom,start=start,end=end,left_flank=g1,right_flank=g2,
                                   gff_protein_coding_in_window=joined(ids),
                                   annotated_protein_homologs=joined(homologs))
                        if homologs:
                            status = "annotated_homolog_review"
                        elif end-start+1 > MAX_BP:
                            status = "interval_exceeds_search_limit"
                        else:
                            idx = species,chrom,start,end
                            row["window_id"] = windows.setdefault(idx, f"W{len(windows)+1:05d}")
                            status = "search_interval"
                row["projection_status"] = status
                rows.append(row)
    return rows, windows


def extract(path, windows):
    chunks = {w:bytearray() for w in windows.values()}
    by_chrom = defaultdict(list)
    for (_,chrom,start,end), w in windows.items():
        by_chrom[chrom].append((start,end,w))
    for values in by_chrom.values():
        values.sort()
    active, queued = [], []
    region_idx, pos = 0, 0
    with gzip.open(path,"rb") as handle:
        while line := handle.readline():
            if line.startswith(b">"):
                chrom = line[1:].split()[0].decode()
                active, queued = [], by_chrom.get(chrom,[])
                region_idx, pos = 0, 0
            elif active or region_idx < len(queued):
                seq = line.rstrip(b"\r\n")
                end = pos+len(seq)
                while region_idx<len(queued) and queued[region_idx][0]<=end:
                    active.append(queued[region_idx])
                    region_idx+=1
                for lo,hi,w in active:
                    chunks[w].extend(seq[max(0,lo-1-pos):min(hi-pos,len(seq))])
                active = [r for r in active if r[1]>end]
                pos=end
    for (_, _, start, end), w in windows.items():
        if len(chunks[w]) != end-start+1:
            raise RuntimeError((path,w,len(chunks[w]),start,end))
    return chunks


def chain_coverage(hsps):
    """选择同链、次序一致的 HSP，覆盖只计一次。"""
    candidates = []
    for strand in (-1,1):
        oriented = sorted((q1,q2,strand*s1,strand*s2,bits) for q1,q2,s1,s2,bits in hsps
                          if (s2-s1)*strand>=0)
        paths = []
        for q1,q2,s1,s2,bits in oriented:
            paths.append(max([j[0]+q2-max(q1-1,j[1]) for j in paths
                              if j[1]<q2 and j[2]<=s2 and -30<=s1-j[2]<=30_000
                              and q1>=j[3]]+[q2-q1+1]))
            paths[-1]=(paths[-1],q2,s2,q1)
        candidates.extend(j[0] for j in paths)
    return max(candidates,default=0)


def genomic(rows, windows, genes):
    sources = manifest()
    proteins = dict(fasta(RUN / "focal.faa"))
    by_species = defaultdict(list)
    for r in rows:
        if r["projection_status"]=="search_interval":
            by_species[r["target_species"]].append(r)
    def examine(species):
        wanted = {idx:w for idx,w in windows.items() if idx[0]==species}
        affected = by_species[species]
        if not wanted:
            return []
        chunks = extract(Path(sources[species,"genome"]["local_path"]),wanted)
        queries = {r["source_gene"].split("|")[0]+"|"+r["source_protein"] for r in affected}
        names = {p:f"Q{i:04d}" for i,p in enumerate(sorted(queries),1)}
        put_fasta(RUN / f"{species}.slots.fna", sorted(chunks.items()))
        put_fasta(RUN / f"{species}.slots.faa", ((q,proteins[p]) for p,q in names.items()))
        opts = ["-query",f"{species}.slots.faa","-subject",f"{species}.slots.fna",
                "-out",f"{species}.slots.hits.tsv","-evalue","1e-4","-seg","yes",
                "-max_hsps","30","-outfmt","6 qseqid sseqid qstart qend sstart send bitscore evalue pident"]
        with (RUN/f"{species}.slots.log").open("wb") as log:
            subprocess.run([BLAST,*opts],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
        (RUN / f"{species}.slots.command.json").write_text(json.dumps(opts),encoding="utf-8")
        relevant = {(names[r["source_gene"].split("|")[0]+"|"+r["source_protein"]],r["window_id"]) for r in affected}
        matches = defaultdict(list)
        for ln in (RUN / f"{species}.slots.hits.tsv").open():
            q,w,qa,qz,sa,sz,bits,evalue,identity = ln.split()
            if (q,w) in relevant:
                matches[q,w].append((int(qa),int(qz),int(sa),int(sz),float(bits),evalue,identity))
        hsp_rows = []
        for r in affected:
            w = r["window_id"]
            seq = chunks[w].upper()
            n = 1-sum(seq.count(b) for b in b"ACGT")/len(seq)
            r["ambiguous_fraction"] = round(n,6)
            p = r["source_gene"].split("|")[0]+"|"+r["source_protein"]
            scores = matches[names[p],w]
            coverage = chain_coverage([h[:5] for h in scores])/len(proteins[p])
            r["translated_query_coverage"] = round(coverage,4)
            overlap = set()
            for qa,qz,sa,sz,bits,evalue,ident in scores:
                ga,gz = [int(r["start"])-1+k for k in sorted((sa,sz))]
                hits = [g for g in r["gff_protein_coding_in_window"].split(";") if g in genes
                        and genes[g]["start"]<=gz and genes[g]["end"]>=ga]
                overlap.update(hits)
                hsp_rows.append(dict(family=r["family"],source_gene=r["source_gene"],source_protein=r["source_protein"],
                                     target_species=species,chromosome=r["target_chr"],window_id=w,query_start=qa,
                                     query_end=qz,genome_start=ga,genome_end=gz,strand="+" if sa<=sz else "-",
                                     bits=bits,evalue=evalue,identity=ident,overlapping_coding_genes=joined(hits)))
            r["hsp_overlapping_coding_genes"] = joined(sorted(overlap))
            r["genomic_status"] = ("annotation_gap_candidate" if coverage>=.70 and not overlap and n<.10 else
                                   "annotated_model_review" if coverage>=.70 and overlap else
                                   "partial_genomic_homology" if scores else
                                   "assembly_gap_uncertain" if n>=.10 else "no_local_homology_detected_possible_loss")
        print(f"{species}：完成 {len(wanted)} 个基因组区间",flush=True)
        return hsp_rows
    with ThreadPoolExecutor(max_workers=5) as pool:
        hsps = [r for result in pool.map(examine,SPECIES) for r in result]
    emit(DEST/"copy_slot_genomic_HSPs.tsv",hsps)
    emit(DEST/"copy_slot_audit.tsv", rows)


def check_gff_overlap():
    """在所有注释座中回查基因组 HSP，包括没有官方蛋白的注释。"""
    hsp_file = DEST/"copy_slot_genomic_HSPs.tsv"
    slot_file = DEST/"copy_slot_audit.tsv"
    hsps = list(tsv(hsp_file))
    rows = list(tsv(slot_file))
    by_chrom = defaultdict(list)
    sources = manifest()
    for h in hsps:
        h["all_overlapping_GFF_gene_features"] = []
        by_chrom[h["target_species"],h["chromosome"]].append(h)
    for species in SPECIES:
        if not any(s==species for s,c in by_chrom):
            continue
        with gzip.open(sources[species,"gff3"]["local_path"],"rt",encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                chrom,_,kind,start,end,_,_,_,attr=line.rstrip("\r\n").split("\t")
                if not kind.lower().endswith("gene") or (species,chrom) not in by_chrom:
                    continue
                start,end=int(start),int(end)
                attrs = dict(p.split("=",1) for p in attr.split(";") if "=" in p)
                name = unquote(attrs.get("ID","NA"))
                for h in by_chrom[species,chrom]:
                    if int(h["genome_start"])<=end and int(h["genome_end"])>=start:
                        h["all_overlapping_GFF_gene_features"].append(f'{name}|{kind}|{attrs.get("biotype","NA")}')
    overlap=defaultdict(set)
    for h in hsps:
        values=h["all_overlapping_GFF_gene_features"]
        overlap[h["source_gene"],h["window_id"]].update(values)
        h["all_overlapping_GFF_gene_features"]=joined(sorted(values))
    for r in rows:
        m=overlap[r["source_gene"],r["window_id"]]
        r["all_overlapping_GFF_gene_features"]=joined(sorted(m))
        if r["genomic_status"]=="annotation_gap_candidate" and m:
            r["genomic_status"]="overlaps_other_annotated_GFF_gene_review"
    emit(hsp_file,hsps)
    emit(slot_file,rows)


if __name__ == "__main__":
    import sys
    if "--gff-overlap-only" not in sys.argv:
        g,o,b,n,f,blocks = run()
        rows, windows = select_windows(g,o,b,n,f,blocks)
        print(f"待核对基因组区间：{len(windows)}",flush=True)
        emit(RUN / "copy_slot_projection.tsv",rows)
        genomic(rows,windows,g)
        core_ta = {r["gene_id"] for family in CORE for r in members(family,"provisional") if r["species"]=="Ta"}
        emit(DEST/"prior_ABD_copy_windows.tsv",[r for r in tsv(A/"Ta_SDR_homeolog_copy_review.tsv")
                                               if core_ta.intersection(r["sources"].split(";"))])
    check_gff_overlap()
