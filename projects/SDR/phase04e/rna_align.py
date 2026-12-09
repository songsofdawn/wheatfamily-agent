"""完整配对 RNA-seq 的候选检索和全基因组比对。"""
from collections import Counter, defaultdict
from contextlib import ExitStack
import gzip
from hashlib import file_digest
from itertools import zip_longest
from pathlib import Path
import re
from statistics import median
import subprocess
import sys

from genome_evidence import OUT, emit, fasta, model_exons, reverse, tsv

WORK = OUT/"runs/rna_alignment"
RUNS = {"SRR15048201":"Td", "SRR11514769":"Tdic", "SRR37105041":"Td"}
KMER = 19
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def find_pair(run):
    ena = OUT/"full_rna_transfer_status.tsv"
    if ena.is_file():
        found=sorted((r for r in tsv(ena) if r["run"]==run and r["status"]=="complete_verified"),
                     key=lambda r:r["mate"])
        if [r["mate"] for r in found]==["1","2"]:
            files=[Path(r["local_path"]) for r in found]
            for path,row in zip(files,found,strict=True):
                with path.open("rb") as handle:
                    if path.stat().st_size!=int(row["expected_bytes"]) or file_digest(handle,"md5").hexdigest()!=row["expected_md5"]:
                        raise RuntimeError(f"ENA FASTQ 身份校验失败 {path}")
            return files, "ENA_full_MD5_verified"
    receipt = OUT/"sra_fastq_conversion.tsv"
    if receipt.is_file():
        found=[r for r in tsv(receipt) if r["run"]==run and r["status"]=="full_paired_verified"]
        if len(found)==1:
            row=found[0]
            files=[Path(row[f"mate{i}"]) for i in (1,2)]
            for i,path in enumerate(files,1):
                with path.open("rb") as handle:
                    if file_digest(handle,"sha256").hexdigest()!=row[f"sha256_{i}"]:
                        raise RuntimeError(f"SRA FASTQ 身份校验失败 {path}")
            return files, "NCBI_SRA_full_VDB_verified"
    return None,None


def fastq(path):
    op=gzip.open if path.suffix==".gz" else open
    with op(path,"rb") as f:
        while header:=f.readline():
            seq,plus,qualities=f.readline(),f.readline(),f.readline()
            if not header.startswith(b"@") or not plus.startswith(b"+") or len(seq.rstrip())!=len(qualities.rstrip()):
                raise RuntimeError(f"FASTQ 损坏或意外结束 {path}")
            name=re.sub(rb"/[12]$",b"",header[1:].split()[0])
            yield name,seq.rstrip(),(header,seq,plus,qualities)


def matcher(sequences):
    sys.path.append(str((OUT.parent/"phase04d/runs/deps").resolve()))
    import ahocorasick
    machine=ahocorasick.Automaton()
    words=set()
    for seq in sequences:
        for strand in (seq,reverse(seq)):
            words.update(strand[i:i+KMER] for i in range(len(strand)-KMER+1))
    for key in words:
        if set(key)<=set(b"ACGT"):
            machine.add_word(key.decode("ascii"),True)
    machine.make_automaton()
    return machine


def candidates(run, paths, models):
    sequences=dict(fasta(OUT/"candidate_CDS_reextracted.fasta"))
    windows=dict(fasta(OUT/"official_candidate_windows.fasta"))
    regions={r["region"]:r for r in tsv(OUT/"official_region_sha256.tsv")}
    probes=[sequences[m["model_id"]] for m in models]
    for region in {r["region"] for r in models}:
        subset=[r for r in models if r["region"]==region]
        start=int(regions[region]["window_start_1based"])
        lo=min(int(r["start_1based"]) for r in subset)-start-300
        hi=max(int(r["end_1based"]) for r in subset)-start+301
        probes.append(windows[region][lo:hi])
    engine=matcher(probes)
    read_count=selected=0
    dest=[WORK/f"{run}_{i}.fastq" for i in (1,2)]
    with ExitStack() as stack:
        outs=[stack.enter_context(path.open("wb")) for path in dest]
        for a,b in zip_longest(*map(fastq,paths)):
            if a is None or b is None or a[0]!=b[0]:
                raise RuntimeError("配对 FASTQ 的读名或记录数不一致")
            read_count+=1
            if any(next(engine.iter(r[1].decode("ascii")),None) is not None for r in (a,b)):
                selected+=1
                for f,r in zip(outs,(a,b),strict=True):
                    f.writelines(r[2])
    return dest,read_count,selected


def alignment_intervals(start, cigar):
    position=start
    shared=[]
    introns=[]
    ops=[(int(n),op) for n,op in CIGAR.findall(cigar)]
    for i,(n,op) in enumerate(ops):
        if op in "M=X":
            shared.append((position,position+n-1))
        elif op=="N":
            left=ops[i-1][0] if i and ops[i-1][1] in "M=X" else 0
            right=ops[i+1][0] if i+1<len(ops) and ops[i+1][1] in "M=X" else 0
            introns.append((position,position+n-1,left,right))
        if op in "M=XND":
            position+=n
    return shared,introns


def summarize(run, sam, models, junctions):
    seq_ranges = {r["model_id"]:[(a,b) for a,b,_ in model_exons(dict(cds_features=r["CDS_exon_coordinates_and_phase"]))]
                  for r in models}
    depths = {r["model_id"]:{x:0 for a,b in seq_ranges[r["model_id"]] for x in range(a,b+1)} for r in models}
    wanted=defaultdict(list)
    evidence=defaultdict(dict)
    retained=defaultdict(set)
    qualifying_splice_fragments=defaultdict(set)
    for row in junctions:
        wanted[row["chromosome"],int(row["intron_start_1based"]),int(row["intron_end_1based"])].append(row)
    for raw in sam:
        if raw.startswith("@"):
            continue
        name,flag,chrom,start,mapq,cigar,*rest=raw.rstrip("\n").split("\t")
        flag,mapq,start=int(flag),int(mapq),int(start)
        if flag&(4|256|512|1024|2048) or mapq<30:
            continue
        matched,introns=alignment_intervals(start,cigar)
        for m in models:
            if chrom!=m["chromosome"]:
                continue
            for a,b in matched:
                for lo,hi in seq_ranges[m["model_id"]]:
                    for pos in range(max(a,lo),min(b,hi)+1):
                        depths[m["model_id"]][pos]+=1
        for j in junctions:
            if j["chromosome"]!=chrom:
                continue
            lo,hi=int(j["intron_start_1based"]),int(j["intron_end_1based"])
            if any(a<=lo-10 and b>=hi+10 for a,b in matched):
                retained[j["model_id"],int(j["junction_number"])].add(name)
        for lo,hi,left,right in introns:
            if min(left,right)<10:
                continue
            for j in wanted[chrom,lo,hi]:
                i=int(j["junction_number"])
                m=j["model_id"]
                mate=1 if flag&64 else 2 if flag&128 else 0
                evidence[m].setdefault(i,{})[name,mate]=(mapq,start,lo-left,hi+right)
                qualifying_splice_fragments[j["region"]].add(name)
    for m in models:
        mid=m["model_id"]
        m.pop("assayed_runs",None)
        m["evidence_level"]="基因组支持"
        m["status"]=("independent_annotation_projected_into_Svevo_v1" if mid.endswith("_REL2_HC")
                     else "genome_supported_candidate")
        covered=[v for v in depths[mid].values()]
        m["full_FASTQ_run"]=run
        m["CDS_depth_median"]=median(covered)
        m["CDS_fraction_with_aligned_reads"]=sum(v>0 for v in covered)/len(covered)
        observed=evidence[mid]
        m["junctions_with_independent_fragments"]=len(observed)
        m["short_read_status"]="short_junction_support" if observed else "assayed_no_qualifying_junction"
        if observed:
            m["evidence_level"]="短读段支持"
            m["status"]="short_evidence_only_full_transcript_unconfirmed"
        fragments=defaultdict(set)
        for i,records in observed.items():
            for name,_ in records:
                fragments[name].add(i)
        for j in (row for row in junctions if row["model_id"]==mid):
            j.pop("assayed_runs",None)
            i=int(j["junction_number"])
            reads=observed.get(i,{})
            left=int(j["intron_start_1based"])
            right=int(j["intron_end_1based"])
            retained_fragments=retained[mid,i]
            j.update(independent_reads=len({(mate,r[1],r[2],r[3]) for (_,mate),r in reads.items()}),
                     unique_fragments=len({name for name,_ in reads}),median_MAPQ=median([r[0] for r in reads.values()]) if reads else "NA",
                     median_exon_depth=median(covered),short_read_status=m["short_read_status"] if reads else "assayed_no_qualifying_junction",
                     genomic_left_10bp_depth_median=median(depths[mid].get(x,0) for x in range(left-10,left)),
                     genomic_right_10bp_depth_median=median(depths[mid].get(x,0) for x in range(right+1,right+11)),
                     spanning_retention_fragments=len(retained_fragments),
                     retention_fragments_with_other_splice=len(retained_fragments & qualifying_splice_fragments[j["region"]]),
                     read_phasing=";".join(sorted({",".join(map(str,sorted(js))) for js in fragments.values() if i in js and len(js)>1})) or "NA",
                     evidence_level="短读段支持" if reads else "基因组支持",full_FASTQ_run=run)


def main():
    WORK.mkdir(exist_ok=True,parents=True)
    model_rows=list(tsv(OUT/"candidate_transcript_evidence.tsv"))
    splice_rows=list(tsv(OUT/"splice_junction_evidence.tsv"))
    metadata={r["run_accession"]:r for name in ("ENA_root.txt","PRJNA1418600.tsv")
              for r in tsv(OUT/"input_metadata"/name)}
    exe=next((OUT/"runs/bin/minimap2").rglob("minimap2.exe"))
    results, by_model, by_junction = [], [], []
    for run,species in RUNS.items():
        sam=WORK/f"{run}.sam"
        receipt=WORK/f"{run}_receipt.tsv"
        if receipt.is_file() and sam.exists():
            results.extend(tsv(receipt))
            m=[r.copy() for r in model_rows if r["species"]==species]
            j=[r.copy() for r in splice_rows if r["species"]==species]
            with sam.open(encoding="utf-8") as handle:
                summarize(run,handle,m,j)
            by_model.extend(m)
            by_junction.extend(j)
            continue
        files, provenance=find_pair(run)
        if files is None:
            results.append(dict(species=species,run=run,status="blocked_full_FASTQ_not_verified"))
            continue
        idx=OUT/"runs/genome_index"/f"{species}.mmi"
        index_log=idx.with_suffix(".log")
        if not idx.is_file() or "[M::main] Real time:" not in index_log.read_text(encoding="utf-8",errors="replace"):
            results.append(dict(species=species,run=run,status="blocked_complete_genome_index_missing"))
            continue
        m=[r.copy() for r in model_rows if r["species"]==species]
        j=[r.copy() for r in splice_rows if r["species"]==species]
        targeted,all_pairs,n_selected=candidates(run,files,m)
        expected=int(metadata[run]["read_count"])
        if all_pairs!=expected:
            raise RuntimeError(f"全量配对 reads 计数不符 {species}: {all_pairs} / {expected}")
        command=[str(exe),"-ax","splice:sr","-t","4","--split-prefix",str(WORK/run),str(idx),*(str(p) for p in targeted)]
        with sam.open("wb") as out,(WORK/f"{run}.log").open("wb") as log:
            print(run,all_pairs,n_selected,"开始全基因组比对",flush=True)
            if n_selected:
                subprocess.run(command,stdout=out,stderr=log,check=True)
        with sam.open(encoding="utf-8") as handle:
            summarize(run,handle,m,j)
        record=dict(species=species,run=run,status="full_FASTQ_exhaustive_seed_prescreen_genome_wide_realignment",
                            source=provenance,full_FASTQ_pairs=all_pairs,selected_pairs=n_selected,kmer=KMER,minimum_MAPQ=30,
                            junction_minimum_overhang=10,genome_index=idx.as_posix(),index_bytes=idx.stat().st_size,
                            parameters=" ".join(command[1:]))
        emit(receipt,[record])
        results.append(record)
        by_model.extend(m)
        by_junction.extend(j)
    if by_model:
        emit(OUT/"rna_model_by_run.tsv",by_model)
        emit(OUT/"rna_junction_by_run.tsv",by_junction)
    for m in model_rows:
        options=[r for r in by_model if r["model_id"]==m["model_id"]]
        if options:
            best=max(options,key=lambda r:(r["junctions_with_independent_fragments"],r["CDS_fraction_with_aligned_reads"]))
            m.update(best)
            m["assayed_runs"]=";".join(r["full_FASTQ_run"] for r in options)
    for j in splice_rows:
        options=[r for r in by_junction if r["model_id"]==j["model_id"] and
                 str(r["junction_number"])==str(j["junction_number"])]
        if options:
            j.update(max(options,key=lambda r:(r["unique_fragments"],r["independent_reads"])))
            j["assayed_runs"]=";".join(r["full_FASTQ_run"] for r in options)
    emit(OUT/"full_rna_alignment_receipts.tsv",results)
    emit(OUT/"candidate_transcript_evidence.tsv",model_rows)
    emit(OUT/"splice_junction_evidence.tsv",splice_rows)


if __name__=="__main__":
    main()
