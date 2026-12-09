"""Phase 05 首轮候选排序，保留口袋和组织表达的证据上限。"""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
import hashlib

from base import C, CORE, OUT, R, emit, fasta, joined, key, manifest, members, tsv
from transcripts import fastq, matcher, rev

DEST=OUT/"06_phase05"
HYDRO=set(b"AILMVFWY")
VALID=set(b"ACDEFGHIKLMNPQRSTVWY")
COPY=("Ta|TraesCS4A03G0970700","Ta|TraesCS7A03G0214000")
FAMILY_STRUCT={
    "SDR114C":"Q9M2E2 activity anchor; experimentally characterized SDR114C substrate context; model pocket unmeasured",
    "SDR117E":"long FAR-like architecture; check domain orientation and C-terminal membrane association",
    "SDR119C":"historical family anchors; hydroxysteroid-related hypothesis; model pocket unmeasured",
    "SDR368C":"historical family anchors; substrate and model pocket unmeasured",
}


def observed(p):
    return {c for c in p if c in VALID}


def comparison(a,b):
    residues=[(x,y) for x,y in zip(a,b) if x in VALID and y in VALID]
    return (len(residues)/min(sum(x in VALID for x in a),sum(y in VALID for y in b)),
            sum(x==y for x,y in residues)/len(residues)) if residues else (0,0)


def expression(rows):
    source=OUT/"rna_input_sources.tsv"
    if not source.exists():
        return {}
    reads={r["species"]:r for r in tsv(source) if r["mate"]=="1" and int(r["downloaded_bytes"])>0}
    models=manifest()
    mapping=defaultdict(dict)
    wanted={r["species"] for r in rows}&reads.keys()
    for phase in ("phase03b2","phase03bt"):
        for r in tsv(OUT.parent/phase/"inventory/gene_transcript_mapping.tsv"):
            if r["species"] in wanted:
                mapping[r["species"]][r["transcript_id"]]=r["gene_id"]
    results={}
    details=[]
    for sp in sorted(wanted):
        selected=[r for r in rows if r["species"]==sp]
        candidates=defaultdict(set)
        transcripts={r["transcript_id"]:r["gene_id"] for r in selected}
        cdna=Path(models[sp,"cdna"]["local_path"])
        for t,s in fasta(cdna):
            if t in transcripts:
                for i in range(20,len(s)-40,40):
                    k=s[i:i+40]
                    if set(k)<=set(b"ACGT"):
                        candidates[k].add(transcripts[t])
        if not candidates:
            continue
        # 对候选 cDNA 的分块探针取有限子集，进行原注释版本对账。
        prior=defaultdict(list)
        for probe,genes in candidates.items():
            if len(genes)==1:
                g=next(iter(genes))
                if len(prior[g])<6:
                    prior[g].append(probe)
        probes={p:g for g,ps in prior.items() for p in ps}
        both={k:p for p in probes for k in (p,rev(p))}
        if not both:
            continue
        pattern=matcher(both)
        nonunique=set()
        for t,s in fasta(cdna):
            g=mapping[sp].get(t)
            for _,probe in pattern.iter(s.decode("ascii")):
                p=both[probe]
                if g!=probes[p]:
                    nonunique.add(p)
        exact=Counter()
        hits=defaultdict(set)
        n=0
        for rid,s,qual in fastq(Path(reads[sp]["path"])):
            n+=1
            for end,probe in pattern.iter(s.decode("ascii")):
                p=both[probe]
                if p not in nonunique and min(qual[end-len(probe)+1:end+1])-33>=20:
                    exact[p]+=1
                    hits[probes[p]].add(rid)
        for g,probes_g in prior.items():
            kept=[p for p in probes_g if p not in nonunique]
            count=len(hits[g])
            n_positive=sum(exact[p]>0 for p in kept)
            results[sp,g]=dict(RNA_status="compatible_sequence_signal" if n_positive>=2 else
                                "single_local_probe_hit" if n_positive else
                                "not_seen_in_prefix" if kept else "no_annotation_unique_probe",
                                expression_run=reads[sp]["run"],expression_sampled_reads=n,
                                RNA_positive_probes=n_positive,RNA_matching_distinct_reads=count)
            details.extend(dict(species=sp,gene_id=g,probe=p.decode(),passed_annotation_uniqueness=p not in nonunique,
                                probe_read_count=exact[p],sampled_reads=n,run=reads[sp]["run"]) for p in probes_g)
    if details:
        emit(DEST/"expression_probe_audit.tsv",details)
    return results


def main():
    DEST.mkdir(exist_ok=True)
    integrated=OUT.parent/"phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv"
    io={(r["species_id"],r["protein_id"]):r for r in tsv(integrated)}
    coordinate={key(r):r for r in tsv(R/"coordinates.tsv")}
    group={(r["family"],r["species"],r["gene_id"]):r["group_id"] for r in
           tsv(OUT/"01_methods/replayed/orthology_group_members.tsv") if r["cohort"]=="strict"}
    block_count=Counter()
    for r in tsv(OUT/"01_methods/replayed/pairwise_evolutionary_evidence.tsv"):
        if r["cohort"]=="strict" and r["relationship"]=="collinear_orthology_candidate":
            block_count.update((r["gene_a"],r["gene_b"]))
    all_rows=[]
    lead_rows=[]
    shortlist=[]
    for family in CORE:
        d=C/family/"strict"
        alignment=dict(fasta(d/"alignment.fasta"))
        members_f=members(family,"strict")
        refs={r["tip_id"]:r for r in tsv(d/"members.tsv") if r["role"]=="reference" and int(r["sequence_length"])<=650}
        cols=[int(r["alignment_column"])-1 for r in tsv(d/"alignment_columns.tsv") if r["conserved"]=="True"]
        motif=defaultdict(set)
        ref_positions=Counter()
        for r in tsv(d/"motif_occurrences.tsv"):
            if r["pattern"]=="catalytic_YxxxK_like":
                col=(int(r["alignment_from"]),int(r["alignment_to"]))
                motif[r["tip_id"]].add(col)
                if r["tip_id"] in refs:
                    ref_positions[col]+=1
        member_counts=Counter(p for m in members_f for p in motif[m["tip_id"]])
        typical=max(member_counts,key=lambda p:(ref_positions[p]>0,member_counts[p],ref_positions[p]),default=None)
        size_med=median(int(r["sequence_length"]) for r in members_f)
        rows=[]
        for m in members_f:
            t=m["tip_id"]
            pr=io[m["species"],m["original_id"]]
            seq=alignment[t]
            cleaned=seq.replace(b"-",b"")
            protein_len=len(cleaned)
            best_id,rcov,anchor=max((id_,cov,k) for k in refs for cov,id_ in [comparison(seq,alignment[k])])
            other=[1-id_ for r in members_f if r["tip_id"]!=t for cov,id_ in
                   [comparison(seq,alignment[r["tip_id"]])] if cov>=.80]
            catalytic=typical in motif[t]
            coverage=sum(seq[i] in VALID for i in cols)/len(cols) if cols else 0
            core_score=3 if pr["core_domain_passed"]=="True" else 3 if pr["far_pair"]=="True" else 0
            complete=(pr["cds_integrity"]=="complete" and pr["model_integrity"]=="apparently_intact"
                      and pr["translation_status"]=="agrees_after_terminal_stop_normalization"
                      and not m["sequence_has_ambiguity"]=="True")
            term=cleaned[-45:]
            hyd=max((sum(x in HYDRO for x in term[i:i+19]) for i in range(len(term)-18)),default=0)
            # 结构域完整性优先。YxxxK 样位点只用作经典家族的参考匹配，扩展 FAR 保留独立评估。
            score=(4*complete+core_score+2*coverage+min(block_count[key(m)],5)/5+max(0,1-abs(1-protein_len/size_med))
                   +((1 if catalytic else 0) if family!="SDR117E" else 0))
            pos=coordinate[key(m)]
            rows.append(dict(family=family,species=m["species"],gene_id=m["gene_id"],protein_id=m["original_id"],
                transcript_id=m["transcript_id"],assembly=m["assembly_version"],annotation=m["annotation_version"],
                frozen_status="strict",chromosome=pos["chromosome"],start=pos["start"],end=pos["end"],
                full_clone_model=complete,amino_acids=protein_len,estimated_CDS_bp_with_stop=protein_len*3+3,
                protein_sequence_sha256=hashlib.sha256(cleaned).hexdigest(),GA_core=pr["core_domain_passed"],FAR_pair=pr["far_pair"],
                Pfam=pr["pfam_evidence"],dominant_YxxxK_columns=joined(typical or []),
                matching_homologous_YxxxK=catalytic,covered_conserved_columns=round(coverage,5),
                reference=refs[anchor]["original_id"],identity_to_reference=round(best_id,5),
                overlap_to_reference=round(rcov,5),median_member_p_distance=round(median(other),5) if other else 0,
                max_hydrophobic_count_19aa_last45=hyd,structure_pocket=FAMILY_STRUCT[family],
                strict_collinear_edges=block_count[key(m)],orthology_group=group[family,m["species"],m["gene_id"]],
                feasibility_score=round(score,5),priority_role="screened",
                evidence_limit="sequence_and_architecture; active_pocket_and_function_unknown"))
        eligible=[r for r in rows if r["full_clone_model"]]
        eligible.sort(key=lambda r:(-r["feasibility_score"],-r["identity_to_reference"],r["gene_id"]))
        picked=[]
        def pick(r,reason):
            if r not in picked and not any(p["protein_sequence_sha256"]==r["protein_sequence_sha256"] for p in picked):
                r["priority_role"]=reason
                picked.append(r)
        if family=="SDR117E":
            for g in COPY:
                r=next(r for r in eligible if key(r)==g)
                pick(r,"paired_4A_7A_function_comparison")
        best=eligible[0]
        pick(best,"conserved_reference_like")
        more=[r for r in eligible if r["orthology_group"] not in {p["orthology_group"] for p in picked}
              and r["feasibility_score"]>=best["feasibility_score"]-1.5]
        if more:
            pick(max(more,key=lambda r:(r["median_member_p_distance"],r["feasibility_score"])),
                 "divergent_intact_lineage")
        initial={r["species"] for r in picked}
        cross=[r for r in eligible if r["species"] not in initial and r["orthology_group"] not in
               {p["orthology_group"] for p in picked}]
        if cross and len(picked)<4:
            pick(cross[0],"additional_species_and_orthology_group")
        shortlist.extend(picked)
        all_rows.extend(rows)
    expressed=expression(shortlist)
    for r in all_rows:
        r.update(expressed.get((r["species"],r["gene_id"]),dict(RNA_status="unknown_unassessed",
                 expression_run="NA",expression_sampled_reads="NA",RNA_positive_probes="NA",RNA_matching_distinct_reads="NA")))
    for family in CORE:
        selected=[r for r in shortlist if r["family"]==family]
        selected.sort(key=lambda r:(r["priority_role"]!="paired_4A_7A_function_comparison",
                                    r["RNA_status"]!="compatible_sequence_signal",-r["feasibility_score"],r["gene_id"]))
        for i,r in enumerate(selected,1):
            r["priority_in_family"]=i
    emit(DEST/"all_strict_locus_screen.tsv",all_rows)
    emit(DEST/"priority_candidates.tsv",sorted(shortlist,key=lambda r:(r["family"],r["priority_in_family"])))


if __name__=="__main__":
    DEST.mkdir(exist_ok=True)
    main()
