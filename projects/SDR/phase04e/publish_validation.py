"""登记本轮转录结果、实际支持的比对片段和运行输入。"""
from collections import defaultdict
from hashlib import file_digest
import re

from genome_evidence import OUT, emit, fasta, tsv
from rna_align import WORK, alignment_intervals


def rows(name):
    return list(tsv(OUT/(name+".tsv")))


def aligned_evidence():
    by_species=defaultdict(lambda:defaultdict(set))
    for j in rows("splice_junction_evidence"):
        key=j["chromosome"],int(j["intron_start_1based"]),int(j["intron_end_1based"])
        by_species[j["species"]][key].add(j["model_id"]+":"+j["junction_number"])
    out=[]
    for run in rows("full_rna_alignment_receipts"):
        criteria=by_species[run["species"]]
        if run["status"]!="full_FASTQ_exhaustive_seed_prescreen_genome_wide_realignment":
            continue
        with (WORK/(run["run"]+".sam")).open(encoding="utf-8") as sam:
            for raw in sam:
                if raw.startswith("@"):
                    continue
                name,flag,chrom,start,mapq,cigar,*other=raw.rstrip("\n").split("\t")
                flag,mapq,start=int(flag),int(mapq),int(start)
                if flag&(4|256|512|1024|2048) or mapq<30:
                    continue
                _,splices=alignment_intervals(start,cigar)
                for lo,hi,left,right in splices:
                    targets=criteria.get((chrom,lo,hi))
                    if targets and min(left,right)>=10:
                        out.append(dict(run=run["run"],read_pair_id=name,alignment_flag=flag,chromosome=chrom,
                                        alignment_start_1based=start,MAPQ=mapq,CIGAR=cigar,
                                        proper_pair=bool(flag&2),alt_alignment_mate_chrom=other[0],mate_start=other[1],
                                        intron_start=lo,intron_end=hi,left_overhang=left,right_overhang=right,
                                        support_models=";".join(sorted(targets)),evidence_level="短读段支持"))
    emit(OUT/"qualifying_splice_alignments.tsv",out,fields=[
        "run","read_pair_id","alignment_flag","chromosome","alignment_start_1based","MAPQ","CIGAR","proper_pair",
        "alt_alignment_mate_chrom","mate_start","intron_start","intron_end","left_overhang","right_overhang","support_models","evidence_level"])
    return out


def exact_contiguous(locus_matches):
    """评估竞争模型的保留外显子边界，要求目标段以内按参考逐碱基相同。"""
    checks={
        "G07_M02_continuation":("G07","Tdic","3A",682139221,682139240),
        "G07_M02_stop_through_shared_exon":("G07","Tdic","3A",682139177,682139240),
        "G07_M01_terminal_exon_without_GC_AT":("G07","Tdic","3A",682139029,682139064),
        "G04_full_57bp_retention_with_overhang":("G04","Td","4A",617075640,617075716),
    }
    windows=dict(fasta(OUT/"official_candidate_windows.fasta"))
    coordinates={r["region"]:int(r["window_start_1based"]) for r in rows("official_region_sha256")}
    output=[]
    for run in rows("full_rna_alignment_receipts"):
        rid=run["run"]
        shared=defaultdict(set)
        for hit in locus_matches:
            if hit["run"]==rid:
                for key in hit["support_models"].split(";"):
                    shared[key[:3]].add(hit["read_pair_id"])
        for name,(region,sp,chrname,lo,hi) in checks.items():
            if sp!=run["species"]:
                continue
            start=coordinates[region]
            expected=windows[region][lo-start:hi-start+1].decode()
            reads=set()
            patterns=set()
            with (WORK/f"{rid}.sam").open(encoding="utf-8") as sam:
                for line in sam:
                    if line.startswith("@"):
                        continue
                    f=line.rstrip("\n").split("\t")
                    flag=int(f[1])
                    if f[2]!=chrname or int(f[4])<30 or flag&(4|256|512|1024|2048):
                        continue
                    ref,pos=int(f[3]),0
                    for count,op in re.findall(r"(\d+)([MIDNSHP=X])",f[5]):
                        length=int(count)
                        if op in "M=X" and ref<=lo and hi<ref+length:
                            a=pos+lo-ref
                            b=pos+hi-ref+1
                            if f[9][a:b]==expected and f[10]!="*" and min(map(ord,f[10][a:b]))>=53:
                                reads.add(f[0])
                                patterns.add((int(f[3]),f[5],bool(flag&16)))
                        if op in "M=XND":
                            ref+=length
                        if op in "M=XIS":
                            pos+=length
            output.append(dict(run=rid,region=region,model_interval=name,chromosome=chrname,start_1based=lo,
                              end_1based=hi,minimum_MAPQ=30,minimum_phred=20,
                              exact_contiguous_fragments=len(reads),distinct_alignment_patterns=len(patterns),
                              also_supporting_shared_splice_fragments=len(reads&shared[region]),
                              evidence_level="短读段支持" if reads else "基因组支持",
                              interpretation="local_contiguity_can_include_unspliced_precursor"))
    emit(OUT/"model_specific_contiguous_evidence.tsv",output)
    return output


def report(continuous):
    rec=rows("full_rna_alignment_receipts")
    runs=rows("rna_model_by_run")
    j=rows("rna_junction_by_run")
    label={"SRR15048201":"Svevo 11 日龄叶片，6 h 处理","SRR37105041":"Svevo 小穗，Mock 4 d",
           "SRR11514769":"Zavitan 11 日龄叶片"}
    lines=["| 完整文库 | 全量读对 | 进入全基因组比对的读对 | 局部结果 |","|---|---:|---:|---|"]
    for r in rec:
        subset=[x for x in runs if x["full_FASTQ_run"]==r["run"]]
        hits=sorted({(x["chromosome"],x["intron_start_1based"],x["intron_end_1based"])
                     for x in j if x["full_FASTQ_run"]==r["run"] and int(x["unique_fragments"])>0})
        detail=f"{len(hits)} 个坐标不同的剪接连接获得支持" if hits else "无达到标准的候选剪接连接"
        lines.append(f"| {r['run']}，{label[r['run']]} | {int(r['full_FASTQ_pairs']):,} | "
                     f"{int(r['selected_pairs']):,} | {detail} |")
    g04=next(r for r in j if r["full_FASTQ_run"]=="SRR37105041" and r["model_id"]=="G04_M02"
             and r["junction_number"]=="1")
    at=next(r for r in j if r["full_FASTQ_run"]=="SRR37105041" and r["model_id"]=="G04_M02"
            and r["donor_acceptor"]=="AT-AG")
    g07=[r for r in runs if r["model_id"].startswith("G07")]
    g05=[r for r in runs if r["model_id"].startswith("G05")]
    lines.extend(["",f"Svevo 小穗 G04 的第一条 GT–AG（4A:{g04['intron_start_1based']}–{g04['intron_end_1based']}）"
                  f"由 {g04['unique_fragments']} 个配对读名支持，按比对位置去重后为 {g04['independent_reads']} 个读段模式，"
                  f"MAPQ 中位数为 {float(g04['median_MAPQ']):.0f}。它是各 G04 模型共享的连接。小穗 AT–AG 特异连接计数为 "
                  f"{at['unique_fragments']}，以连续比对跨越整个 57 bp 保留区段并满足两端最低悬垂的片段数为 "
                  f"{at['spanning_retention_fragments']}。", ""])
    for region, subset in (("G05",g05),("G07",g07)):
        score=max(int(r["junctions_with_independent_fragments"]) for r in subset)
        if score==0:
            coverage=max(float(r["CDS_fraction_with_aligned_reads"]) for r in subset)
            lines.append(f"{region} 在已比对的同品系文库中未检出合格连接。候选 CDS 的最高覆盖比例为 {coverage:.1%}。")
        else:
            lines.append(f"{region} 任一候选模型在单个样本中最多支持 {score} 个连接。"
                         "逐位点证据表保留模型特异位点和读段相位。")
    g07_hits=next(r for r in j if r["full_FASTQ_run"]=="SRR11514769" and r["model_id"]=="G07_M02"
                  and r["junction_number"]=="2")
    g07_exon=next(r for r in continuous if r["model_interval"]=="G07_M02_stop_through_shared_exon")
    g07_terminal=next(r for r in continuous if r["model_interval"]=="G07_M01_terminal_exon_without_GC_AT")
    lines.extend(["",f"Zavitan 叶片 G07 的第二条共享 GT–AG 有 {g07_hits['unique_fragments']} 个读对支持，"
                  f"覆盖候选 CDS 的约 {max(float(r['CDS_fraction_with_aligned_reads']) for r in g07):.1%}。"
                  f"有 {g07_exon['exact_contiguous_fragments']} 个读对在至少一端连续覆盖 M02 专属延伸区和候选终止位置，"
                  f"其中 {g07_exon['also_supporting_shared_splice_fragments']} 个读对同时支持任一共享剪接。"
                  "这为 M02 的末端局部结构提供支持，完整异构体和与前端外显子的连接仍未定相。"
                  f"M01 的计算终末外显子有 {g07_terminal['exact_contiguous_fragments']} 个局部连续读对，"
                  "但 GC–AT 特异连接未获支持。", ""])
    report=OUT/"G05_G07_G04_Validation_Report.md"
    original=report.read_text(encoding="utf-8")
    new=re.sub(r"(<!-- RNA_RESULTS_START -->).*?(<!-- RNA_RESULTS_END -->)",
               lambda m: m[1]+"\n\n"+"\n".join(lines)+"\n\n"+m[2],original,flags=re.S)
    report.write_text(new,encoding="utf-8",newline="\n")


def transfer_record():
    imported={r["run_accession"]:r for r in tsv(OUT/"input_metadata/ENA_root.txt")}
    result=[]
    for run in ("SRR15048201","SRR11514769"):
        meta=imported[run]
        for i,(size,md5,url) in enumerate(zip(meta["fastq_bytes"].split(";"),meta["fastq_md5"].split(";"),
                                            meta["fastq_ftp"].split(";"),strict=True),1):
            path=OUT/"runs/rna"/(url.rsplit("/",1)[-1]+".part")
            recorded=path.stat().st_size if path.exists() else 0
            result.append(dict(run=run,mate=i,ENA_expected_bytes=size,ENA_expected_md5=md5,
                               incomplete_bytes_at_supersession=recorded,source="https://"+url,
                               status="ENA_transfer_superseded_by_complete_NCBI_SRA",used_for_RNA_analysis=False))
    emit(OUT/"RNA_transfer_audit.tsv",result)


def tool_sources():
    binary=OUT/"runs/bin/minimap2.zip"
    exe=OUT/"runs/bin/sratoolkit.zip"
    assets=[
        ("minimap2","2.31-r1302","https://api.github.com/repos/win-ngs/minimap2-windows-build/releases/assets/434206394",binary,
         "核对 GitHub release asset 的 digest，发行说明正文另列不同值"),
        ("NCBI_SRA_Toolkit","3.4.1","https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-win64.zip",
         exe,"标准 SRA 的 vdb-validate 与 fastq-dump"),
        ("Svevo_Rel2_GFF","Svevo Rel.2.0","https://graingenes.org/ggds/whe-svevo2/tracks/all.s.gff.gz",
         OUT/"runs/catalog/SvevoV2_all_GFF.gz","独立官方注释"),
    ]
    results=[]
    for label,version,url,path,note in assets:
        with path.open("rb") as handle:
            results.append(dict(resource=label,version=version,url=url,path=path.as_posix(),bytes=path.stat().st_size,
                                sha256=file_digest(handle,"sha256").hexdigest(),basis=note))
    emit(OUT/"genome_validation_tool_sources.tsv",results)


if __name__=="__main__":
    report(exact_contiguous(aligned_evidence()))
    transfer_record()
    tool_sources()
