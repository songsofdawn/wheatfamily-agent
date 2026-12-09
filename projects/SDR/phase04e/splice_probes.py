"""在完整 FASTQ 的已全量预筛读段中核对非标准剪接与特异读段。"""
from pathlib import Path

from genome_evidence import OUT, emit, fasta, model_exons, reverse, tsv
from rna_align import WORK, fastq

OVERHANG=20


def queries():
    cds=dict(fasta(OUT/"candidate_CDS_reextracted.fasta"))
    models={r["model_id"]:r for r in tsv(OUT/"candidate_transcript_evidence.tsv")}
    junctions=list(tsv(OUT/"splice_junction_evidence.tsv"))
    for j in junctions:
        mid=j["model_id"]
        if j["donor_acceptor"]=="GT-AG" and not (j["region"]=="G05" and j["junction_number"]=="1"):
            continue
        parts=model_exons(dict(cds_features=models[mid]["CDS_exon_coordinates_and_phase"]))
        k=int(j["junction_number"])
        offset=sum(b-a+1 for a,b,_ in parts[:k])
        sequence=cds[mid][offset-OVERHANG:offset+OVERHANG]
        assert len(sequence)==2*OVERHANG
        yield j,sequence


def main():
    rows=[]
    for receipt in tsv(OUT/"full_rna_alignment_receipts.tsv"):
        if not receipt["status"].startswith("full_FASTQ_exhaustive"):
            continue
        run=receipt["run"]
        probes=[(j,seq) for j,seq in queries() if j["species"]==receipt["species"]]
        counts={j["model_id"]:set() for j,seq in probes}
        for i in (1,2):
            for name,seq,(_,_,_,quals) in fastq(WORK/f"{run}_{i}.fastq"):
                for j,p in probes:
                    for q in (p,reverse(p)):
                        index=seq.find(q)
                        if index>=0 and min(quals[index:index+len(q)])>=53:
                            counts[j["model_id"]].add(name)
                            break
        for j,seq in probes:
            rows.append(dict(run=run,model_id=j["model_id"],junction_number=j["junction_number"],
                             donor_acceptor=j["donor_acceptor"],probe=seq.decode(),
                             exact_Q20_fragments=len(counts[j["model_id"]]),
                             left_and_right_nt=OVERHANG,scope="full_FASTQ_exhaustive_19mer_prescreen",
                             interpretation="sequence_probe_only_no_independent_locus_assignment"))
    if rows:
        emit(OUT/"splice_model_specific_exact_probes.tsv",rows)


if __name__=="__main__":
    main()
