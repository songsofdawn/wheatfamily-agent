"""用独立 Svevo v2 的正式 CDS 比较原参考的同号染色体局部基因顺序。"""
from collections import defaultdict
from pathlib import Path
import subprocess

from Bio.Seq import Seq

from alternate_check import ALT
from derive_evolution import ALT_GFF
from genome_evidence import OUT, emit, extract, put_fasta, reverse, tsv
from local_synteny import DIAMOND, LOCI, hit_rows, lis, read_gene_structure, seq_query, top_unique

WORK=OUT/"runs/independent_flanks"


def source_windows():
    rank=defaultdict(dict)
    chromosome={}
    for r in tsv(OUT/"SDR117E_Flanking_Gene_Order.tsv"):
        locus=r["locus"]
        delta=int(r["rank_offset"])
        if abs(delta)<=50 and (locus in list(LOCI)[:6] or locus.startswith("TdSvevo2|")):
            rank[locus][r["gene"]]=delta
            chromosome[locus]=r["chromosome"].replace("Chr","")
    return rank,chromosome


def independent_proteins(rank):
    wanted={g.split("|",1)[1] for r in rank if r.startswith("TdSvevo2|") for g in rank[r]}
    genes,transcripts,features=read_gene_structure(ALT_GFF,wanted)
    genome={}
    for chrom in ("Chr4A","Chr7A"):
        target=ALT/f"{chrom}.fa"
        intervals=[(g,f"{chrom}:1-{772123497 if chrom=='Chr4A' else 753887139}",a,b)
                   for g,(c,a,b,strand,kind) in genes.items() if c==chrom]
        genome.update(extract(target,intervals))
    options=defaultdict(list)
    for tid,(gene,kind,strand) in transcripts.items():
        parts=sorted((x[1:] for x in features[tid] if x[0]=="CDS"),reverse=strand=="-")
        if not parts:
            continue
        start=genes[gene][1]
        segments=[genome[gene][a-start:b-start+1] for a,b,_ in parts]
        if strand=="-":
            segments=[reverse(x) for x in segments]
        seq=b"".join(segments)[int(parts[0][2]):]
        if len(seq)%3 or len(seq)<120:
            continue
        aa=str(Seq(seq.decode()).translate()).rstrip("*")
        if "*" not in aa and "X" not in aa:
            options[gene].append((len(aa),tid,aa.encode()))
    source={f"TdSvevo2|{gene}":max(v) for gene,v in options.items()}
    put_fasta(WORK/"Svevo_v2_representatives.faa",[(name,v[2]) for name,v in sorted(source.items())])
    return source


def main():
    WORK.mkdir(exist_ok=True,parents=True)
    rank,chromosomes=source_windows()
    representatives=independent_proteins(rank)
    seq_query({g for r in rank if r in LOCI for g in rank[r]},WORK/"old_representatives.faa")
    db=WORK/"historic"
    hits=WORK/"flank_hits.tsv"
    for cmd in (
        [DIAMOND,"makedb","--in",(WORK/"old_representatives.faa").resolve(),"--db",db.resolve()],
        [DIAMOND,"blastp","--query",(WORK/"Svevo_v2_representatives.faa").resolve(),"--db",db.resolve(),
         "--sensitive","--threads","3","--max-target-seqs","0","--max-hsps","1","--evalue","1e-10",
         "--out",hits.resolve(),"--outfmt","6","qseqid","sseqid","pident","qlen","slen","qstart","qend","sstart","send","evalue","bitscore"]
    ):
        with (WORK/"diamond.log").open("ab") as log:
            subprocess.run(cmd,stdout=log,stderr=log,check=True)
    scores=defaultdict(dict)
    for a,b,ident,cov,e,bits in hit_rows(hits):
        if ident>=50 and cov>=.70:
            scores[a][b]=(ident,cov,bits)
    rows,summary=[],[]
    for source,s in rank.items():
        if not source.startswith("TdSvevo2|"):
            continue
        for target,t in rank.items():
            if target not in LOCI or chromosomes[target]!=chromosomes[source]:
                continue
            forward={}
            reverse_choices=defaultdict(list)
            for a in s:
                if s[a]==0:
                    continue
                choices=[]
                for b in scores[a].keys() & t.keys():
                    if t[b]==0:
                        continue
                    bits=scores[a][b][2]
                    choices.append((bits,b))
                    reverse_choices[b].append((bits,a))
                forward[a]=top_unique(choices)
            back={b:top_unique(x) for b,x in reverse_choices.items()}
            pp=sorted((s[a],t[b],a,b) for a,b in forward.items() if b and back[b]==a)
            orientation,chain=max(((o,lis(pp,o)) for o in (1,-1)),key=lambda p:len(p[1]))
            summary.append(dict(Svevo_Rel2_locus=source,reference_locus=target,anchors=len(chain),
                                orientation="same" if orientation==1 else "inverted",
                                left=sum(x[0]<0 for x in chain),right=sum(x[0]>0 for x in chain),
                                evidence_level="计算预测",sequence_origin="independent_assembly_official_GFF"))
            for point in pp:
                a,b=point[2:]
                identity,cov,bits=scores[a][b]
                rows.append(dict(Svevo_Rel2_locus=source,reference_locus=target,Svevo_Rel2_gene=a,
                                 Svevo_Rel2_transcript=representatives[a][1],reference_gene=b,
                                 Svevo_Rel2_delta=s[a],reference_delta=t[b],identity=identity,
                                 bidirectional_coverage=cov,bits=bits,chain_anchor=point in chain,
                                 evidence_level="计算预测"))
    emit(OUT/"SDR117E_Independent_Flank_Correspondence.tsv",rows)
    emit(OUT/"SDR117E_Independent_Flank_Summary.tsv",summary)
    print(f"比对 {len(representatives)} 个独立组装 CDS，得到 {len(summary)} 组多侧翼锚点比较")


if __name__=="__main__":
    main()
