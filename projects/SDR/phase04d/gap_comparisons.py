"""比较重建蛋白和相邻物种的联合共线座，保留原窗口来源。"""
from collections import defaultdict

from Bio.Align import PairwiseAligner
from base import CORE, OUT, P, R, emit, fasta, key, members, tsv

D=OUT/"02_annotation"

if __name__=="__main__":
    models={r["model_id"]:r for r in tsv(D/"candidate_CDS_models.tsv")}
    proteins=dict(fasta(D/"reconstructed_proteins.fasta"))
    focal=dict(fasta(R/"focal.faa"))
    records={key(r):r for family in CORE for r in members(family,"provisional")}
    coords={key(r):r for r in tsv(R/"coordinates.tsv") if key(r) in records}
    loci=defaultdict(set)
    for r in tsv(D/"related_species_collinear_context.tsv"):
        for g in r["collinear_genes"].split(";"):
            if g in records:
                loci[r["region"]].add(g)
    align=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-6,extend_gap_score=-1)
    out=[]
    for m,model in models.items():
        for g in sorted(loci[model["region"]]):
            ref=records[g]
            original=focal[f'{ref["species"]}|{ref["original_id"]}']
            x=align.align(proteins[m].decode(),original.decode())[0].counts()
            span=x.identities+x.mismatches+x.gaps
            c=coords[g]
            out.append(dict(region=model["region"],model=m,related_gene=g,related_protein=ref["original_id"],
                            related_chromosome=c["chromosome"],related_start=c["start"],related_end=c["end"],
                            model_aa=len(proteins[m]),related_aa=len(original),
                            global_identity=round(x.identities/span,5),
                            paired_fraction=round((span-x.gaps)/max(len(proteins[m]),len(original)),5)))
    emit(D/"related_protein_model_comparison.tsv",out)
    source=list(tsv(D/"original_projections.tsv"))
    regions={r["window_id"]:r["region"] for r in source}
    requested={(r["window_id"],r["source_gene"],r["source_protein"]) for r in source}
    extra=[dict(r,region=regions[r["window_id"]]) for r in tsv(P/"04A/copy_slot_audit.tsv")
           if r["window_id"] in regions and (r["window_id"],r["source_gene"],r["source_protein"]) not in requested]
    emit(D/"other_projections_into_same_windows.tsv",extra,list(source[0]))
