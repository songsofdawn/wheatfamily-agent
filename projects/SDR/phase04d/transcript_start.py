"""复核 AET .5 注释 TTG 位点的 DNA、RNA 和连接相位。"""
from collections import defaultdict

from base import OUT, RUN, emit, fasta, tsv
from transcripts import CIGAR, D, OLD


if __name__=="__main__":
    p="AET1Gv20441900.5"
    model=next(r for r in tsv(OLD/"transcript_reconstruction.tsv") if r["protein_id"]==p)
    interval,dna=next(fasta(OLD/"Aet_genomic_interval.fasta"))
    origin=int(interval.split(":")[1].split("-")[0])
    start=int(model["coding_features"].split("-")[0])
    reference=dna[start-origin:start-origin+3].decode()
    assert reference=="TTG"
    chosen=list(tsv(D/"local_read_alignments.tsv"))
    evidence=[]
    for mode in ("mate1_prefix","paired_prefix"):
        passing={(r["fragment"],r["flag"],r["coordinate_start"],r["CIGAR"]) for r in chosen
                 if r["species"]=="Aet" and r["mode"]==mode}
        junction={(r["fragment"]) for r in chosen if r["species"]=="Aet" and r["mode"]==mode
                  and "246720705-246720892" in r["splices"].split(";")}
        codons=defaultdict(set)
        with (RUN/"rna_mapping"/f"Aet_{mode}"/"mapped.sam").open() as sam:
            for line in sam:
                if line.startswith("@"):
                    continue
                f=line.rstrip().split("\t")
                pos=int(f[3])+origin-1
                if (f[0],f[1],str(pos),f[5]) not in passing:
                    continue
                loc=0
                for n,op in CIGAR.findall(f[5]):
                    n=int(n)
                    if op in "M=X" and pos<=start and start+2<pos+n:
                        ix=loc+start-pos
                        if min(ord(q)-33 for q in f[10][ix:ix+3])>=20:
                            codons[f[9][ix:ix+3]].add(f[0])
                        break
                    if op in "MIS=X":
                        loc+=n
                    if op in "MDN=X":
                        pos+=n
        evidence.append(dict(protein_id=p,mode=mode,chromosome="1D",codon_first_bp=start,
                             genome_codon=reference,TTG_covering_fragments=len(codons["TTG"]),
                             any_other_codon=bool(set(codons)-{"TTG"}),
                             TTG_phased_with_isoform_specific_splice=len(codons["TTG"]&junction),
                             phase03_annotation_conventional_translation_match=model["genome_cds_translation_matches"],
                             initiation_evidence="unknown"))
    emit(D/"Aet_TTG_locus_reads.tsv",evidence)
