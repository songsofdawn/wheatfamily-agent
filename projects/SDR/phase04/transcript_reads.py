"""验证公共 RNA-seq FASTQ 中的精确剪接证据，逐条对应官方模型。"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import gzip
import re

from common import OUT, RUN, SDR, emit, fasta, joined, manifest, sha, tsv

DEST=OUT/"04C"
DATA=RUN/"rna"
OLD=SDR/"phase03b23/splice"
FLANK=20
SAMPLES={
    "Tu":("SRR13762857","PRJNA703956","G1812 CK rep1","SRX10149524",1809497469,"77969c8ca3a5e0c79f875c59ada96dae",
          "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR137/057/SRR13762857/SRR13762857_1.fastq.gz"),
    "Aet":("SRR31746182","PRJNA1199321","AL8-78 leaf polyA rep1","SRX27108255",1134265505,"d3dd6a8bc7ed3e4428c874d13bf1e72b",
           "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR317/082/SRR31746182/SRR31746182_1.fastq.gz"),
}
REVERSE=bytes.maketrans(b"ACGT",b"TGCA")


def rev(seq):
    return seq.translate(REVERSE)[::-1]


def probes(species, models):
    header, seq=next(fasta(OLD/f"{species}_genomic_interval.fasta"))
    origin=int(header.split(":")[1].split("-")[0])
    junctions={}
    for j in tsv(OLD/"junctions.tsv"):
        if j["species"]!=species:
            continue
        assert j["strand"]=="+"
        a,b=int(j["intron_start"]),int(j["intron_end"])
        offset_a,offset_b=a-origin, b-origin+1
        if offset_a<FLANK or len(seq)-offset_b<FLANK:
            raise RuntimeError(j)
        p=seq[offset_a-FLANK:offset_a]+seq[offset_b:offset_b+FLANK]
        row=junctions.setdefault((a,b),dict(species=species,gene_id=j["gene_id"],chromosome=j["chromosome"],
                             start=a,end=b,dinucleotides=j["splice_dinucleotides"],canonical=j["canonical"],
                             model_proteins=[],probe=p,kind="spliced_junction"))
        row["model_proteins"].append(j["protein_id"])
    extra=[]
    for (a,b),j in junctions.items():
        spanning=[]
        for r in models:
            for lo,hi in (map(int,i.split("-")) for i in r["exons"].split("|")):
                if lo<=a-FLANK and hi>=b+FLANK:
                    spanning.append(r["protein_id"])
                    break
        if spanning:
            for pos,side in ((a,"donor"),(b+1,"acceptor")):
                p=seq[pos-origin-FLANK:pos-origin+FLANK]
                extra.append(dict(j,start=pos,end=pos,model_proteins=spanning,probe=p,
                                  kind=f"unspliced_boundary_{side}"))
    return list(junctions.values())+extra


def match_reads(path, search):
    lookups=defaultdict(list)
    for i,p in enumerate(search):
        lookups[p["probe"]].append(i)
        lookups[rev(p["probe"])].append(i)
    pattern=re.compile(b"|".join(re.escape(s) for s in lookups))
    count=0
    hits=defaultdict(dict)
    complete=True
    with gzip.open(path,"rb") as handle:
        try:
            while header:=handle.readline():
                seq=handle.readline().strip()
                separator=handle.readline()
                quality=handle.readline().strip()
                if not (header.startswith(b"@") and separator.startswith(b"+") and len(seq)==len(quality)):
                    raise ValueError("FASTQ 记录格式不一致")
                count+=1
                for match in pattern.finditer(seq):
                    mq=min(quality[match.start():match.end()])-33
                    if mq<20:
                        continue
                    rid=header[1:].split()[0].decode()
                    for probe in lookups[match.group()]:
                        hits[probe][rid]=(mq,seq.decode(),match.start()+1)
        except EOFError:
            complete=False
    return count,hits,complete


def main():
    junction_rows, read_rows, chosen, models_out, phased = [], [], [], [], []
    raw=manifest()
    all_models=list(tsv(OLD/"transcript_reconstruction.tsv"))
    for species,(run,project,sample,experiment,expected,md5,url) in SAMPLES.items():
        models=[r for r in all_models if r["species"]==species]
        scan=probes(species,models)
        cdna=Path(raw[species,"cdna"]["local_path"])
        expressed={r["protein_id"]:[] for r in models}
        path=DATA/f"{run}_1.fastq.gz.part"
        snap=DATA/f"{run}_1.sampled.fastq.gz"
        if path.exists() and path.stat().st_size:
            # 读取稳定的压缩前缀，在完整 FASTQ 记录处计数。
            with path.open("rb") as source,snap.open("wb") as target:
                remaining=min(path.stat().st_size,192*1024*1024)
                while remaining:
                    chunk=source.read(min(remaining,1024*1024))
                    if not chunk:
                        break
                    target.write(chunk)
                    remaining-=len(chunk)
        hits={}
        n=0
        receipt=dict(species=species,run=run,project=project,experiment=experiment,sample=sample,read_mate=1,
                     fastq_source=url,full_archive_bytes=expected,full_archive_md5=md5,
                     assessed_compressed_bytes=0,fastq_prefix_sha256="NA",assessed_reads=0,
                     receipt_status="not_downloaded")
        if snap.exists() and snap.stat().st_size:
            n,hits,complete=match_reads(snap,scan)
            receipt.update(assessed_compressed_bytes=snap.stat().st_size,fastq_prefix_sha256=sha(snap),
                           assessed_reads=n,receipt_status="complete_gzip" if complete else "prefix_complete_records")
        chosen.append(receipt)
        annotated_matches=[set() for _ in scan]
        for transcript,seq in fasta(cdna):
            for i, p in enumerate(scan):
                if p["probe"] in seq or rev(p["probe"]) in seq:
                    annotated_matches[i].add(transcript)
        for i,j in enumerate(scan):
            records=hits.get(i,{})
            expected_cdna={r["cdna_fasta_id"] for r in models if r["protein_id"] in j["model_proteins"]}
            all_cdna=annotated_matches[i]
            # 注释吻合的目标座异构体可共享局部探针，故以全 cDNA 库排除座外同序列。
            locus_models={r["cdna_fasta_id"] for r in models}
            outside=all_cdna-locus_models
            state=("reads_not_assessed" if n==0 else "not_detected_in_sampled_reads" if not records else
                   "probe_also_in_other_annotation" if outside else
                   "local_splice_read_support" if j["kind"]=="spliced_junction" else
                   "unspliced_boundary_signal")
            for prot in j["model_proteins"]:
                if state=="local_splice_read_support":
                    expressed[prot].append(f'{j["start"]}-{j["end"]}')
            junction_rows.append(dict(j,probe=j["probe"].decode(),run=run,model_proteins=joined(j["model_proteins"]),
                                      annotated_cdna_matches=joined(sorted(all_cdna)),
                                      outside_locus_cdna_matches=joined(sorted(outside)),
                                      expected_models_hit=joined(sorted(expected_cdna & all_cdna)),status=state,
                                      scanned_mate1_reads=n,matching_reads=len(records),
                                      distinct_read_sequences=len({s for _,s,_ in records.values()})))
            for rid,(mq,seq,pos) in sorted(records.items()):
                read_rows.append(dict(species=species,run=run,probe_kind=j["kind"],start=j["start"],end=j["end"],
                                      read_id=rid,probe_start_in_read=pos,minimum_probe_phred=mq,read_sequence=seq))
        for r in models:
            p=r["protein_id"]
            applicable=[i for i,j in enumerate(scan) if p in j["model_proteins"] and j["kind"]=="spliced_junction"]
            total=len(applicable)
            n_supported=len(expressed[p])
            for i,j in combinations(applicable,2):
                ids=sorted(set(hits.get(i,{})).intersection(hits.get(j,{})))
                phased.append(dict(species=species,run=run,protein_id=p,
                                   first_intron=f'{scan[i]["start"]}-{scan[i]["end"]}',
                                   second_intron=f'{scan[j]["start"]}-{scan[j]["end"]}',
                                   same_read_count=len(ids),same_read_ids=joined(ids)))
            models_out.append(dict(r,independent_assay=run,assessed_mate1_reads=n,supported_splices=n_supported,
                                   annotated_splices=total,supported_introns=joined(expressed[p]),
                                   transcription_status="local_splices_supported_full_isoform_unverified" if n_supported else
                                   "independent_splice_evidence_missing",
                                   translation_evidence="missing_isoform_specific_riboseq_or_proteomics",
                                   family_status="boundary_review"))
    emit(DEST/"expression_source_manifest.tsv",chosen)
    emit(DEST/"junction_read_audit.tsv",junction_rows)
    emit(DEST/"junction_matching_reads.tsv",read_rows,["species","run","probe_kind","start","end","read_id",
         "probe_start_in_read","minimum_probe_phred","read_sequence"])
    emit(DEST/"disputed_transcript_evidence.tsv",models_out)
    emit(DEST/"same_read_junction_phasing.tsv",phased)


if __name__=="__main__":
    main()
