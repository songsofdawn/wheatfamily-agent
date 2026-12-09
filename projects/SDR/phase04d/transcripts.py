"""独立 RNA 前缀的候选区间和双端剪接审计。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import gzip
from pathlib import Path
import re
from statistics import median
import subprocess
import sys

from base import OUT, P, R, RUN, emit, fasta, joined, manifest, members, put_fasta, receipt, sha, tsv

A=OUT/"02_annotation"
D=OUT/"05_transcripts"
WORK=RUN/"rna_mapping"
OLD=OUT.parent/"phase03b23/splice"
COMP=bytes.maketrans(b"ACGT",b"TGCA")
CIGAR=re.compile(r"(\d+)([MIDNSHP=X])")
sys.path.insert(0,str((RUN/"deps").resolve()))


def matcher(patterns):
    import ahocorasick

    engine=ahocorasick.Automaton()
    for s in patterns:
        engine.add_word(s.decode("ascii"),s)
    engine.make_automaton()
    return engine


def rev(s):
    return s.translate(COMP)[::-1]


def fastq(path):
    with gzip.open(path,"rb") as f:
        try:
            while name:=f.readline():
                seq=f.readline().strip()
                plus=f.readline()
                qual=f.readline().strip()
                if not name.startswith(b"@") or not plus.startswith(b"+") or len(seq)!=len(qual):
                    raise ValueError(f"FASTQ 格式错误 {path}")
                yield re.sub(br"/[12]$",b"",name[1:].split()[0]),seq,qual
        except EOFError:
            return


def gaps(sources):
    regions={r["region"]:r for r in tsv(A/"regions.tsv")}
    models=list(tsv(A/"candidate_CDS_models.tsv"))
    transcriptome=manifest()
    probes=defaultdict(dict)
    for m in models:
        region=regions[m["region"]]
        _,seq=next(fasta(RUN/"gaps"/m["region"]/"region.fa"))
        start=int(region["start"])
        features=[tuple(map(int,x.split(":")[0].split("-"))) for x in m["cds_features"].split(";")]
        blocks=[seq[a-start:b-start+1] for a,b in features]
        if m["strand"]=="-":
            blocks=list(map(rev,blocks))
        product=b"".join(blocks)
        for i,(x,y) in enumerate(zip(blocks,blocks[1:]),1):
            if len(x)>=20 and len(y)>=20:
                probes[m["species"]][m["model_id"],f"splice_{i}"]=x[-20:]+y[:20]
        for i in range(30,len(product)-40,90):
            probes[m["species"]][m["model_id"],f"interior_{i+1}"]=product[i:i+40]
    def scan(sp):
        candidates=[r for r in sources if r["species"]==sp and r["mate"]=="1" and int(r["downloaded_bytes"])>0]
        ps=probes[sp]
        owners=defaultdict(set)
        for k,s in ps.items():
            owners[s].add(k)
            owners[rev(s)].add(k)
        pattern=matcher(owners) if owners else None
        counts=Counter()
        known=defaultdict(set)
        n=0
        for x in candidates:
            for name,seq,quality in fastq(Path(x["path"])):
                n+=1
                if pattern:
                    found=set()
                    for end,probe in pattern.iter(seq.decode("ascii")):
                        if min(quality[end-len(probe)+1:end+1])-33>=20:
                            found.update(owners[probe])
                    counts.update(found)
        if n and pattern:
            for name,seq in fasta(Path(transcriptome[sp,"cdna"]["local_path"])):
                for end,probe in pattern.iter(seq.decode("ascii")):
                    for k in owners[probe]:
                        known[k].add(name)
        return [dict(species=sp,model_id=k[0],signature=k[1],sequence=s.decode(),
                     sampled_reads=n,matching_reads=counts[k],official_cdna_hits=joined(sorted(known[k])),
                     run=joined(r["run"] for r in candidates),
                     interpretation=("not_assessed" if not n else "matching_official_cDNA_not_specific" if counts[k] and known[k]
                                     else "compatible_local_splice" if counts[k] and k[1].startswith("splice")
                                     else "compatible_exonic_signal" if counts[k] else "not_seen_in_prefix"))
                for k,s in ps.items()]
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=[row for records in pool.map(scan,sorted(probes)) for row in records]
    emit(A/"rna_candidate_model_probes.tsv",rows)
    assessment=[]
    families={r["region"]:r["family"] for r in tsv(A/"original_projections.tsv")}
    family_length={f:median(int(r["sequence_length"]) for r in members(f,"strict")) for f in set(families.values())}
    for region,data in sorted(regions.items()):
        ms=[m for m in models if m["region"]==region]
        ids={m["model_id"] for m in ms}
        rna=[r for r in rows if r["model_id"] in ids]
        thresholds=family_length[families[region]]
        intact=[m for m in ms if m["complete_candidate_ORF"]=="True" and
                m["official_GFF_features"].split("=")[0] in ("chromosome","region","NA")]
        strong=[m for m in intact if int(m["protein_length"])>=.70*thresholds]
        covered={r["model_id"] for r in rna if r["interpretation"]=="compatible_local_splice"}
        nuc=float(data["n_fraction"])
        conclusion=("annotation_omission_candidate_with_local_RNA" if covered.intersection(m["model_id"] for m in strong) else
                    "annotation_omission_candidate_genomic_only" if strong else
                    "short_ORF_relative_to_family_review" if intact else
                    "assembly_or_model_incomplete" if nuc>=.10 else "evidence_insufficient_partial_model")
        assessment.append(dict(region=region,species=data["species"],chromosome=data["chromosome"],start=data["start"],
                               end=data["end"],original_projection_records=data["n_projections"],
                               observed_GTH_models=len(ms),family=families[region],strict_family_median_aa=thresholds,
                               high_coverage_ORF_models=joined(m["model_id"] for m in strong),
                               short_high_query_coverage_ORFs=joined(m["model_id"] for m in intact if m not in strong),
                               RNA_splice_compatible_models=joined(sorted(covered)),sampled_reads=max((r["sampled_reads"] for r in rna),default=0),
                               tracks_with_local_exonic_signal=sum(r["interpretation"]=="compatible_exonic_signal" for r in rna),
                               reviewed_state=conclusion,biological_loss="not_established"))
    emit(A/"region_decisions.tsv",assessment)


def alignment_intervals(pos,cigar):
    aligned=[]
    splices=[]
    previous=0
    tokens=[(int(n),t) for n,t in CIGAR.findall(cigar)]
    for i,(n,t) in enumerate(tokens):
        if t in ("M","=","X"):
            aligned.append((pos,pos+n-1))
        if t=="N":
            following=tokens[i+1][0] if i+1<len(tokens) and tokens[i+1][1] in ("M","=","X") else 0
            splices.append((pos,pos+n-1,previous,following))
        if t in "MDN=X":
            pos+=n
        previous=n if t in "M=X" else 0
    return aligned,splices


def group_reads(row1,row2,seq,cdna,folder):
    kmers={s[i:i+23] for s in (seq,rev(seq),*cdna,*(rev(s) for s in cdna)) for i in range(len(s)-22)}
    def compatible(s):
        return any(s[i:i+23] in kmers for i in range(0,len(s)-22,11))
    first=Path(row1["path"])
    second=Path(row2["path"]) if row2 and int(row2["downloaded_bytes"]) else None
    pairs=zip(fastq(first),fastq(second)) if second else ((read,None) for read in fastq(first))
    n=kept=0
    with (folder/"read1.fq").open("wb") as o1,(folder/"read2.fq").open("wb") as o2:
        for a,b in pairs:
            if b and a[0]!=b[0]:
                raise RuntimeError(f"FASTQ 配对 ID 不同：{a[0]} {b[0]}")
            n+=1
            if not compatible(a[1]) and not (b and compatible(b[1])):
                continue
            kept+=1
            for target,record in ((o1,a),(o2,b)):
                if record:
                    k,s,q=record
                    target.write(b"@"+k+b"\n"+s+b"\n+\n"+q+b"\n")
    return n,kept,bool(second)


def disputed(sources):
    hisat=next((RUN/"hisat").rglob("hisat2-align-s.exe")).resolve()
    build=next((RUN/"hisat").rglob("hisat2-build-s.exe")).resolve()
    all_models=list(tsv(OLD/"transcript_reconstruction.tsv"))
    introns=list(tsv(OLD/"junctions.tsv"))
    def one(species, mode):
        folder=WORK/f"{species}_{mode}"
        folder.mkdir(exist_ok=True,parents=True)
        interval,seq=next(fasta(OLD/f"{species}_genomic_interval.fasta"))
        chrom,part=interval.split(":")
        start=int(part.split("-")[0])
        seq=seq.upper()
        target=f"locus_{species}"
        cds=dict(fasta(OLD/f"{species}_official_cdna.fasta"))
        specific=[r for r in all_models if r["species"]==species]
        # 从同组装官方转录组加入含近似 30-mer 的竞争序列，降低明显同源座的误配。
        target_names={r["cdna_fasta_id"] for r in specific}
        kmers={s[i:i+30] for s in cds.values() for i in range(0,len(s)-29,12)}
        engine=matcher(kmers)
        decoys=[]
        for tid,s in fasta(Path(manifest()[species,"cdna"]["local_path"])):
            if tid not in target_names and len({probe for _,probe in engine.iter(s.decode("ascii"))})>=4:
                decoys.append(("decoy_"+tid,s))
        put_fasta(folder/"reference.fa",[(target,seq)]+decoys)
        emit(D/f"{species}_alignment_contigs.tsv",[dict(contig=target,origin=interval,kind="genomic_target")]+
             [dict(contig=id_,origin=id_[6:],kind="official_cdna_competitor") for id_,_ in decoys])
        with (folder/"build.txt").open("wb") as log:
            subprocess.run([build,"reference.fa","local"],cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True)
        by_mate={r["mate"]:r for r in sources if r["species"]==species}
        if not by_mate:
            old=next(r for r in tsv(P/"04C/expression_source_manifest.tsv") if r["species"]==species)
            by_mate={"1":dict(path=(R/"rna"/f'{old["run"]}_1.sampled.fastq.gz').as_posix(),run=old["run"])}
        input_mate=by_mate.get("2") if mode=="paired_prefix" else None
        n,sub,paired=group_reads(by_mate["1"],input_mate,seq,list(cds.values()),folder)
        bymodel=defaultdict(set)
        for r in introns:
            if r["species"]==species:
                bymodel[r["protein_id"]].add((int(r["intron_start"]),int(r["intron_end"])))
        donor={(start,end) for model in bymodel.values() for start,end in model}
        # 本轮不把已注释连接输入对齐器，防止人工提高争议连接分值。
        command=["-x","local","-p","2","--no-unal","--max-intronlen","8000","--dta","-k","5"]
        command+=["-1","read1.fq","-2","read2.fq"] if paired else ["-U","read1.fq"]
        command+=["-S","mapped.sam"]
        with (folder/"alignment.log").open("wb") as log:
            subprocess.run([hisat,*command],cwd=folder,stdout=log,stderr=subprocess.STDOUT,check=True)
        counts=Counter()
        reads=[]
        read_fragments=defaultdict(set)
        coverage=Counter()
        segment_readends=defaultdict(set)
        retention={"Aet":[(246720500,246720587),(246720499,246720587)],
                   "Tu":[(287255537,287255762)]}[species]
        retained=defaultdict(set)
        for line in (folder/"mapped.sam").open():
            if line.startswith("@"):
                continue
            row=line.rstrip().split("\t")
            rid,flag,chromosome,pos,mapq,cigar=row[:6]
            flag,mapq=int(flag),int(mapq)
            if chromosome!=target or flag & (4|256|2048) or mapq<20:
                continue
            if "NH:i:1" not in row[11:]:
                continue
            counts["unique_local_alignments"]+=1
            counts["proper_pair_alignment"]+=bool(flag&2)
            lo=int(pos)+start-1
            blocks,splices=alignment_intervals(lo,cigar)
            for a,b in blocks:
                coverage.update(range(a,b+1))
            exact={(a,b) for a,b,l,r in splices if min(l,r)>=12}
            read_fragments[rid].update(exact)
            for a,b in exact:
                segment_readends[a,b].add((rid,1 if flag&64 else 2 if flag&128 else 0))
            for a,b in retention:
                for left,right,label in ((a-12,a+11,"left"),(b-11,b+12,"right"),(a-12,b+12,"whole")):
                    if any(x<=left and y>=right for x,y in blocks):
                        retained[a,b,label].add(rid)
            reads.append(dict(species=species,run=by_mate["1"]["run"],fragment=rid,flag=flag,MAPQ=mapq,
                              coordinate_start=lo,CIGAR=cigar,splices=joined(f"{a}-{b}" for a,b in sorted(exact)),
                              proper_pair=bool(flag&2)))
        observed=set(segment_readends)
        junctions=[dict(species=species,chromosome=chrom,intron_start=a,intron_end=b,
                        annotated=(a,b) in donor,read_ends=len(segment_readends[a,b]),
                        fragments=len({x[0] for x in segment_readends[a,b]}),
                        model_proteins=joined(sorted(t for t,group in bymodel.items() if (a,b) in group)))
                   for a,b in sorted(donor|observed)]
        models=[]
        for r in specific:
            p=r["protein_id"]
            joints=bymodel[p]
            positions=[n for ex in r["exons"].split("|") for lo,hi in [map(int,ex.split("-"))] for n in range(lo,hi+1)]
            parts=Counter(len(joints & obs) for obs in read_fragments.values())
            full_ends=sum(coverage[site]>0 for site in (min(positions),max(positions)))
            max_phasing=max(parts,default=0)
            exact_splices=len(joints & observed)
            models.append(dict(species=species,protein_id=p,gene_id=r["gene_id"],annotated_splices=len(joints),
                               observed_splices=exact_splices,max_splices_phased_per_fragment=max_phasing,
                               all_annotated_ends_with_local_coverage=full_ends==2,
                               exonic_coverage_fraction=round(sum(coverage[k]>0 for k in positions)/len(positions),5),
                               mean_exonic_depth=round(sum(coverage[k] for k in positions)/len(positions),4),
                               start_codon_rna_model=r["starting_codon"],
                               full_length_transcript="unknown",translation="unknown_no_locus_specific_Ribo_or_peptide"))
        ret=[dict(species=species,excluded_intron_start=a,excluded_intron_end=b,
                  unspliced_left=len(retained[a,b,"left"]),unspliced_right=len(retained[a,b,"right"]),
                  single_read_spans_whole=len(retained[a,b,"whole"]),
                  same_fragment_covers_both_ends=len(retained[a,b,"left"]&retained[a,b,"right"]))
             for a,b in retention]
        summary=dict(species=species,run=by_mate["1"]["run"],reads_or_pairs_scanned=n,seed_matched_reads_or_pairs=sub,
                     paired=paired,decoy_contigs=len(decoys),mapq_scope="target_plus_official_cDNA_competitors",
                     unique_local_alignments=counts["unique_local_alignments"],proper_pair_alignment=counts["proper_pair_alignment"],
                     aligner="HISAT2 2.1.0",executable_sha256=sha(hisat),parameters=" ".join(command))
        summary["mode"]=mode
        for table in (junctions,models,ret,reads):
            for r in table:
                r["mode"]=mode
        return summary,junctions,models,ret,reads
    results=[]
    for sp in ("Aet","Tu"):
        modes=["mate1_prefix"]
        if any(r["species"]==sp and r["mate"]=="2" and int(r["downloaded_bytes"]) for r in sources):
            modes.append("paired_prefix")
        results.extend(one(sp,mode) for mode in modes)
    emit(D/"alignment_summary.tsv",[r[0] for r in results])
    for i,path in [(1,"junctions.tsv"),(2,"disputed_transcript_models.tsv"),(3,"retention_boundaries.tsv"),(4,"local_read_alignments.tsv")]:
        emit(D/path,[row for r in results for row in r[i]])


if __name__=="__main__":
    D.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    source_file=OUT/"rna_input_sources.tsv"
    sources=list(tsv(source_file)) if source_file.exists() else []
    gaps(sources)
    disputed(sources)
