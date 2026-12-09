"""将独立 Svevo Rel.2.0 正式 CDS 转投旧组装，以逐连接区分候选结构。"""
from collections import defaultdict
from hashlib import sha256
import re

from Bio.Seq import Seq

from alternate_check import ALT, WORK, parse_paf, source_pos
from genome_evidence import OUT, cds_splices, emit, extract, fasta, put_fasta, tsv


def main():
    meta={r["query"]:r for r in tsv(OUT/"SDR117E_Independent_Query_Intervals.tsv")}
    query=WORK/"official_reference_queries.fa"
    token=sha256(query.read_bytes()).hexdigest()[:12]
    targets={"G05_M01":("Chr6B_tip","G05_REL2_HC"), "G04_M02":("Chr4A","G04_REL2_HC")}
    annotations=list(tsv(OUT/"candidate_independent_assembly_GFF.tsv"))
    transcript_path=OUT/"candidate_transcript_evidence.tsv"
    splice_path=OUT/"splice_junction_evidence.tsv"
    cds_path=OUT/"candidate_CDS_reextracted.fasta"
    old_seq=dict(fasta(OUT/"official_candidate_windows.fasta"))
    region_info={r["region"]:r for r in tsv(OUT/"official_region_sha256.tsv")}
    original_models=[r for r in tsv(transcript_path) if not r["model_id"].endswith("_REL2_HC")]
    original_junctions=[r for r in tsv(splice_path) if not r["model_id"].endswith("_REL2_HC")]
    cds_archive={k:v for k,v in fasta(cds_path) if not k.endswith("_REL2_HC")}
    alt_junctions, alternate=[],[]
    for old_model,(target,new_model) in targets.items():
        rows=[r for r in parse_paf(WORK/(target+"_"+token+".paf")) if r["query"]==old_model and
              r["chrom"]==target.split("_")[0]]
        hit=max(rows,key=lambda r:r["matches"])
        query_start=int(meta[old_model]["start"])
        inverse={alt:query_start+i for i in range(hit["qstart"],hit["qend"])
                 if (alt:=source_pos(hit,i)) is not None}
        ann=[r for r in annotations if r["model_id"]==old_model and r["feature"]=="CDS"]
        strand=ann[0]["strand"]
        ann.sort(key=lambda r:int(r["start"]),reverse=strand=="-")
        alt_exons=[(int(r["start"]),int(r["end"]),int(r["phase"])) for r in ann]
        old_exons=[]
        for a,b,phase in alt_exons:
            if a not in inverse or b not in inverse:
                raise ValueError(f"注释 CDS 端点无法投到 Svevo v1 {old_model} {a} {b}")
            x,y=inverse[a],inverse[b]
            old_exons.append((min(x,y),max(x,y),phase))
        old=next(r for r in original_models if r["model_id"]==old_model)
        region=old["region"]
        proposed=dict(region=region, model_id=new_model, species="Td", chromosome=old["chromosome"],
                      strand=old["strand"], cds_features=";".join(f"{a}-{b}:{p}" for a,b,p in old_exons))
        cds, phases, junctions, extension=cds_splices(proposed,old_seq[region],int(region_info[region]["window_start_1based"]))
        lo,hi=min(a for a,_,_ in alt_exons),max(b for _,b,_ in alt_exons)
        alt_path=ALT/(target+".fa")
        with alt_path.open("rb") as handle:
            header=handle.readline()[1:].strip().decode()
        genome=extract(alt_path,[(new_model,header,lo-3,hi+3)])[new_model]
        same_alt=proposed | dict(chromosome=hit["chrom"], strand=strand,
                                 cds_features=";".join(f"{a}-{b}:{p}" for a,b,p in alt_exons))
        cds2,phase2,junctions2,_=cds_splices(same_alt,genome,lo-3)
        assert all(phases) and all(phase2)
        aa=str(Seq(cds.decode()).translate())
        transcript_id=re.search(r"Parent=([^;]+)",ann[0]["attributes"])[1]
        for row in junctions:
            matches=[j["model_id"] for j in original_junctions if j["region"]==region and
                     j["intron_start_1based"]==str(row["intron_start_1based"]) and
                     j["intron_end_1based"]==str(row["intron_end_1based"])]
            row["shared_with_models"]=";".join(sorted(set(matches))) or "NA"
            row["annotation_source"]=transcript_id
        cds_archive[new_model]=cds
        alt_junctions.extend(junctions)
        alternate.append(dict(region=region,model_id=new_model,species="Td",chromosome=old["chromosome"],
              start_1based=min(a for a,_,_ in old_exons),end_1based=max(b for _,b,_ in old_exons),strand=old["strand"],
              CDS_exon_coordinates_and_phase=proposed["cds_features"],CDS_nt=len(cds),amino_acids=len(aa.rstrip("*")),
              start_codon=cds[:3].decode(),stop_codon=cds[-3:].decode(),terminal_stop=aa.endswith("*"),
              adjacent_stop_appended_coordinates=extension,internal_stop_count=aa.count("*")-int(aa.endswith("*")),
              unknown_aa_count=aa.count("X"),canonical_CDS_ORF=cds.startswith(b"ATG") and aa.endswith("*") and aa.count("*")==1,
              phases_consistent=all(phases),junction_count=len(junctions),splice_motifs=";".join(j["donor_acceptor"] for j in junctions),
              CDS_sha256=sha256(cds).hexdigest(),phase04d_projection="NA_independent_GFF_model",
              evidence_level="基因组支持",short_read_status="NA_not_assayed",full_length_transcript="unknown",translation="unknown",
              status="independent_annotation_projected_into_Svevo_v1",independent_GFF_transcript=transcript_id,
              exact_CDS_across_assemblies=cds==cds2))
    emit(OUT/"candidate_alternative_model_evidence.tsv",alternate)
    emit(transcript_path,original_models+alternate)
    emit(splice_path,original_junctions+alt_junctions)
    put_fasta(cds_path,cds_archive.items())
    print("2 条 Svevo Rel.2.0 正式候选转录本已转投到 Svevo v1")


if __name__=="__main__":
    main()
