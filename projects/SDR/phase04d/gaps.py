"""合并空间重叠的缺注释窗口，局部剪接感知比对和 CDS 审计。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import unquote
import gzip
import os
import re
import subprocess

from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
from base import OUT, P, R, RUN, emit, fasta, joined, manifest, put_fasta, receipt, sha, tsv

DEST=OUT/"02_annotation"
WORK=RUN/"gaps"


def merge(records):
    groups=[]
    for r in sorted(records,key=lambda r:(r["target_species"],r["target_chr"],int(r["start"]),int(r["end"]))):
        sp,ch,start,end=r["target_species"],r["target_chr"],int(r["start"]),int(r["end"])
        if groups and (sp,ch)==groups[-1][:2] and start<=groups[-1][3]:
            old=groups.pop()
            groups.append((sp,ch,old[2],max(end,old[3]),old[4]+[r]))
        else:
            groups.append((sp,ch,start,end,[r]))
    return groups


def stitch(start,end,projections,source):
    seq=bytearray(b"N"*(end-start+1))
    filled=bytearray(len(seq))
    seen=set()
    for p in projections:
        k=p["window_id"]
        if k in seen:
            continue
        seen.add(k)
        a,b=int(p["start"])-start,int(p["end"])-start+1
        part=source[k]
        assert len(part)==b-a
        if any(filled[a:b]):
            assert all(old==new for old,new,flag in zip(seq[a:b],part,filled[a:b]) if flag)
        seq[a:b]=part
        filled[a:b]=b"\1"*(b-a)
    assert all(filled)
    return bytes(seq).upper()


def attrs(text):
    return {k:unquote(v) for k,v in (item.split("=",1) for item in text.split(";") if "=" in item)}


def genomic_features(species, chrom, start, end, path):
    with gzip.open(path,"rt",encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            columns=line.rstrip().split("\t")
            if columns[0]!=chrom:
                continue
            lo,hi=int(columns[3]),int(columns[4])
            if lo<=end and hi>=start:
                a=attrs(columns[8])
                yield dict(species=species,chromosome=chrom,start=lo,end=hi,feature=columns[2],strand=columns[6],
                           original_id=a.get("ID","NA"),parent=a.get("Parent","NA"),biotype=a.get("biotype","NA"))


def reconstruct(gff,seq,offset,query,region):
    mrnas={}
    cds=defaultdict(list)
    for line in gff.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        parts=line.split("\t")
        a=attrs(parts[8])
        if parts[2]=="mRNA":
            mrnas[a["ID"]]=a
        if parts[2]=="CDS":
            for p in a["Parent"].split(","):
                cds[p].append((int(parts[3]),int(parts[4]),parts[6],parts[7]))
    aligner=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-6,extend_gap_score=-1)
    predicted=[]
    for i,(name,features) in enumerate(cds.items(),1):
        strand=features[0][2]
        features.sort(reverse=strand=="-")
        chunks=[seq[a-1:b] if strand=="+" else bytes(Seq(seq[a-1:b]).reverse_complement()) for a,b,_,_ in features]
        initial=0 if features[0][3]=="." else int(features[0][3])
        stitched=b"".join(chunks)[initial:]
        phase_ok=True
        phase_offset=-initial
        for a,b,_,phase in features:
            if phase not in (".",str((-phase_offset)%3)):
                phase_ok=False
            phase_offset+=b-a+1
        protein=str(Seq(stitched[:len(stitched)//3*3]).translate()).rstrip("*")
        original=len(stitched)//3
        stop=stitched[-3:].decode()
        if stop not in ("TAG","TGA","TAA"):
            a,b,*_=features[-1]
            terminal=(seq[b:b+3] if strand=="+" else bytes(Seq(seq[max(0,a-4):a-1]).reverse_complement())).decode()
            if terminal in ("TAG","TGA","TAA") and len(stitched)%3==0:
                stitched+=terminal.encode()
                stop=terminal
        splices=[]
        for (a,b,_,_),(c,d,_,_) in zip(features,features[1:]):
            intron=seq[b:c-1] if strand=="+" else bytes(Seq(seq[d:a-1]).reverse_complement())
            splices.append((intron[:2]+b"-"+intron[-2:]).decode())
        best=(0,0,"NA")
        if protein:
            for q,ref in query.items():
                aligned=aligner.align(protein,ref.decode())[0]
                c=aligned.counts()
                paired=c.identities+c.mismatches
                best=max(best,(paired/max(len(protein),len(ref)),c.identities/max(len(protein),len(ref)),q))
        return_coords=[(offset+a-1,offset+b-1) for a,b,_,_ in features]
        predicted.append((dict(region=region,model_id=f"{region}_M{i:02d}",GTH_id=name,
                               start=min(a for a,b in return_coords),end=max(b for a,b in return_coords),strand=strand,
                               cds_features=joined(f"{a}-{b}:{row[3]}" for (a,b),row in zip(return_coords,features)),
                               cds_length=len(stitched),protein_length=len(protein),initial_phase=initial,
                               phase_consistent=phase_ok,intron_types=joined(splices),start_codon=stitched[:3].decode(),
                               terminal_codon=stop,internal_stop_count=protein.count("*"),ambiguous_aa=protein.count("X"),
                               multiple_of_3=len(stitched)%3==0,best_query=best[2],paired_fraction=round(best[0],4),
                               full_length_identity=round(best[1],4),annotation_consensus=mrnas.get(name,{}).get("Target","NA")),
                          stitched,protein.encode()))
    return predicted


def main():
    DEST.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    sources=manifest()
    gth=next((RUN/"gth").rglob("gth.exe")).resolve()
    version=subprocess.check_output([gth,"-version"]).decode().splitlines()[0]
    receipt("02_annotation/tool.json",dict(version=version,exe_sha256=sha(gth),
         archive_sha256=sha(RUN/"gth/gth.zip"),source="https://genomethreader.org/distributions/gth-1.7.3-Windows_i686-64bit.zip"))
    all_rows=list(tsv(P/"04A/copy_slot_audit.tsv"))
    candidate=[r for r in all_rows if r["genomic_status"]=="annotation_gap_candidate"]
    groups=merge(candidate)
    projected_hsps=defaultdict(list)
    for r in tsv(P/"04A/copy_slot_genomic_HSPs.tsv"):
        projected_hsps[r["window_id"],r["source_gene"]].append(r)
    neighborhood=defaultdict(list)
    for r in all_rows:
        if r["projection_status"]=="retained_collinear_copy":
            neighborhood[r["source_gene"]].append(r)
    whole_protein=dict(fasta(R/"focal.faa"))
    by_species={s:dict(fasta(R/f"{s}.slots.fna")) for s in {g[0] for g in groups}}

    def one(idx,group):
        species,chrom,start,end,projections=group
        region=f"G{idx:02d}"
        folder=WORK/region
        folder.mkdir(exist_ok=True)
        seq=stitch(start,end,projections,by_species[species])
        query={f'P{i:02d}':p for i,p in enumerate(sorted({r["source_gene"].split("|")[0]+"|"+r["source_protein"] for r in projections}),1)}
        refs={alias:whole_protein[p] for alias,p in query.items()}
        (folder/"region.fa").write_bytes(b">"+region.encode()+b"\n"+b"\n".join(seq[n:n+70] for n in range(0,len(seq),70))+b"\n")
        put_fasta(folder/"queries.faa",refs.items())
        command=["-genomic","region.fa","-protein","queries.faa","-species","rice","-paralogs",
                 "-gff3out","-skipalignmentout","-gcmincoverage","65","-o","predictions.gff3","-force"]
        with (folder/"gth.log").open("wb") as log:
            subprocess.run([gth,*command],cwd=folder,stdout=log,stderr=subprocess.STDOUT,timeout=180,check=True)
        gff=folder/"predictions.gff3"
        (DEST/f"{region}_predictions.gff3").write_bytes(gff.read_bytes())
        features=list(genomic_features(species,chrom,start,end,sources[species,"gff3"]["local_path"]))
        comparison={(r["source_gene"],n["target_lineage"],n["retained_loci"],n["strict_retained_loci"])
                    for r in projections for n in neighborhood[r["source_gene"]] if n["target_species"]!=species}
        others=[dict(region=region,source_gene=a,target_lineage=b,collinear_genes=c,strict_collinear=d)
                for a,b,c,d in sorted(comparison)]
        models=reconstruct(gff,seq,start,refs,region)
        for r,_,_ in models:
            r["species"],r["chromosome"]=species,chrom
            r["best_query"]=query.get(r["best_query"],"NA")
            overlaps=[f for f in features if f["start"]<=r["end"] and f["end"]>=r["start"]]
            r["official_GFF_features"]=joined(sorted({f["feature"]+"="+f["original_id"] for f in overlaps}))
            r["complete_candidate_ORF"]=(r["start_codon"]=="ATG" and r["terminal_codon"] in {"TAA","TAG","TGA"}
                                      and r["internal_stop_count"]==0 and r["ambiguous_aa"]==0 and r["multiple_of_3"]
                                      and r["phase_consistent"] and r["paired_fraction"]>=.80)
        n=1-sum(seq.count(i) for i in (b"A",b"C",b"G",b"T"))/len(seq)
        summary=dict(region=region,species=species,chromosome=chrom,start=start,end=end,n_fraction=round(n,7),
                     n_windows=len({r["window_id"] for r in projections}),n_projections=len(projections),
                     genome_sequence_sha256=__import__("hashlib").sha256(seq).hexdigest(),
                     splice_models=len(models),complete_models=sum(r["complete_candidate_ORF"] for r,_,_ in models),
                     gff_overlapping_window=len(features),retained_relative_lineages=len({r["target_lineage"] for r in others}),
                     gth_parameters=" ".join(command),candidate_query_ids=joined(query.values()))
        kept_hsps=[dict(h,region=region) for r in projections for h in projected_hsps[r["window_id"],r["source_gene"]]]
        return (summary,[dict(r,region=region) for r in projections],kept_hsps,models,
                [dict(f,region=region) for f in features],others)

    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs=[pool.submit(one,i,g) for i,g in enumerate(groups,1)]
        outputs=[j.result() for j in jobs]
    for i,path in [(1,"original_projections.tsv"),(2,"original_genomic_HSPs.tsv"),(4,"official_gff3_features.tsv"),(5,"related_species_collinear_context.tsv")]:
        emit(DEST/path,[r for item in outputs for r in item[i]])
    emit(DEST/"regions.tsv",[item[0] for item in outputs])
    model_results=[r for item in outputs for r in item[3]]
    emit(DEST/"candidate_CDS_models.tsv",[r for r,_,_ in model_results])
    put_fasta(DEST/"reconstructed_CDS.fasta",((r["model_id"],s) for r,s,_ in model_results))
    put_fasta(DEST/"reconstructed_proteins.fasta",((r["model_id"],p) for r,_,p in model_results))


if __name__=="__main__":
    main()
