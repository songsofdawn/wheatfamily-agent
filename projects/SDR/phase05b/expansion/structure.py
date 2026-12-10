"""保留逐座及转录本原始 ID，按转录方向重建并审计。"""

from collections import defaultdict

from adapters import PARTS, protein_id, tx_id
from shared import NA, Feature, compact, ordered, rebuild_cds, sha_text, translate

STOPS = {"TAA","TAG","TGA"}


def inside(a,b):
    return (a.seqid,a.strand)==(b.seqid,b.strand) and b.start<=a.start<=a.end<=b.end


def intervals(parts, phase=False):
    return compact(f"{p.start}-{p.end}" + (f":{p.phase}" if phase else "") for p in parts)


def edge_utr(exons, cds, strand):
    if not cds:
        return NA,NA
    first,last = min(p.start for p in cds),max(p.end for p in cds)
    lo = sum(max(0,min(e.end,first-1)-e.start+1) for e in exons)
    hi = sum(max(0,e.end-max(e.start,last+1)+1) for e in exons)
    return (hi,lo) if strand=="-" else (lo,hi)


def rebuild(parts, tx, gene, genome):
    if not parts or not all(inside(p,tx) for p in parts):
        return None,[],NA
    if any(a.end >= b.start for a,b in zip(sorted(parts,key=lambda x:x.start),sorted(parts,key=lambda x:x.start)[1:])):
        raise ValueError("CDS 片段重叠")
    sequence, expectation = rebuild_cds(parts,tx.strand,genome,gene.start)
    first = parts[0].phase
    if first in {"1","2"}:
        offset = int(first)
        expectation = [first]+[str((int(p)+offset)%3) for p in expectation[1:]]
        status = "partial_continuous" if expectation==[p.phase for p in parts] else "partial_phase_conflict"
    else:
        status = "continuous" if expectation==[p.phase for p in parts] else "phase_conflict"
    return sequence,expectation,status


def nullable_match(left,right):
    return left==right if left is not None and right is not None else NA


def protein_comparison(cds, peptide):
    if cds is None or peptide is None or not cds or len(cds)%3:
        return NA
    return translate(cds).removesuffix(b"*")==peptide.removesuffix(b"*")


def alternative_start_only(seq, translated, official):
    if not seq or not translated or not official or len(seq)%3 or seq[:3] not in {"CTG","TTG","GTG","ACG"}:
        return False
    observed, reference = translated.removesuffix("*"), official.removesuffix("*")
    return observed[:1] not in ("","M") and reference[:1]=="M" and observed[1:]==reference[1:]


def model_qc(base,gene,tx,children,window,asset,evidence):
    key,tid = base["stable_locus_key"],tx_id(tx)
    features = [f for f in children if f.kind in PARTS]
    exons = ordered([f for f in features if f.kind=="exon"],tx.strand)
    parts = ordered([f for f in features if f.kind=="CDS"],tx.strand)
    raw_ids = {protein_id(p) for p in parts}
    pid = next(iter(raw_ids)) if len(raw_ids)==1 else NA
    if not pid:
        pid=NA
    did = evidence.get("cds_fasta_id",tid)
    cds = asset["cds"].get(did) if did not in asset["duplicate_cds"] else None
    protein = asset["protein"].get(pid) if pid not in asset["duplicate_protein"] else None
    upstream_ok = not evidence or (evidence["gff_transcript_id"],evidence["protein_id"])==(tx.key,pid)
    has_sequence = cds is not None and protein is not None
    exon_order = sorted(exons,key=lambda f:f.start)
    introns = [b.start-a.end-1 for a,b in zip(exon_order,exon_order[1:])]
    introns = introns[::-1] if tx.strand=="-" else introns
    structure_ok = bool(exons and inside(tx,gene) and all(inside(f,tx) for f in features)
                        and all(n>=0 for n in introns))
    cds_geometry = structure_ok and all(any(inside(p,e) for e in exons) for p in parts)
    rebuilt,expected,phase = rebuild(parts,tx,gene,window) if cds_geometry else (None,[],NA)
    official = cds.encode() if cds is not None else None
    peptide = protein.encode() if protein is not None else None
    seq = rebuilt.decode() if rebuilt is not None else None
    start,stop = (seq[:3],seq[-3:]) if seq else (NA,NA)
    full_frame = phase=="continuous" and len(seq)%3==0 if seq is not None else False
    aa = translate(rebuilt).decode() if rebuilt is not None else None
    alternative_start = alternative_start_only(seq,aa,protein)
    internal = aa.removesuffix("*").count("*") if aa is not None else NA
    exact_cds = nullable_match(rebuilt,official)
    raw_protein_match = protein_comparison(rebuilt,peptide)
    official_match = protein_comparison(official,peptide)
    full = bool(full_frame and start=="ATG" and stop in STOPS and internal==0)
    first_phase = parts[0].phase if parts else NA
    issues = []
    if not upstream_ok: issues.append("frozen_to_gff_id_conflict")
    if not structure_ok: issues.append("gff_parent_or_exon_geometry")
    if not cds_geometry: issues.append("cds_outside_exon")
    if not parts: issues.append("cds_not_annotated")
    if did in asset["duplicate_cds"] or pid in asset["duplicate_protein"]: issues.append("duplicate_fasta_id")
    if not has_sequence: issues.append("official_cds_or_protein_unavailable")
    if phase not in ("continuous",NA): issues.append(phase)
    if exact_cds is False: issues.append("gff_genomic_vs_official_cds_difference")
    if raw_protein_match is False: issues.append("genomic_translation_difference")
    if official_match is False: issues.append("official_cds_translation_difference")
    if alternative_start: issues.append("alternative_start_only")
    if seq is not None and len(seq)%3: issues.append("incomplete_terminal_codon")
    if parts and not full: issues.append("partial_or_special_model")
    if internal not in (0,NA): issues.append("internal_stop")
    ambiguous = sum(base not in "ACGT" for base in (seq or "")) if seq is not None else NA
    ambiguous_aa = sum(aa not in "ACDEFGHIKLMNPQRSTVWY" for aa in protein.removesuffix("*")) if protein is not None else NA
    if ambiguous not in (0,NA) or ambiguous_aa not in (0,NA): issues.append("ambiguous_sequence")
    u5,u3 = [[f for f in features if f.kind.lower()==kind] for kind in ("five_prime_utr","three_prime_utr")]
    inferred5,inferred3 = edge_utr(exons,parts,tx.strand)
    utr_state = lambda explicit,n: "explicit" if explicit else "unverified_inferred" if isinstance(n,int) and n>0 else "not_explicit"
    model = dict(base,transcript_id=tid,transcript_key=f"{key}|{tid}",raw_gff_transcript_id=tx.key,cds_fasta_id=did,
                 protein_fasta_id=pid,tx_type=tx.kind,tx_start=tx.start,tx_end=tx.end,transcript_span_bp=tx.size,
                 spliced_exon_nt=sum(f.size for f in exons) if exons else NA, exon_count=len(exons) if exons else NA,
                 exon_coordinates=intervals(exons),intron_count=len(introns) if exons else NA,
                 intron_lengths=compact(introns),cds_parts=len(parts) if parts else NA,
                 cds_coordinates_phase=intervals(parts,True),cds_nt=len(seq) if seq is not None else NA,
                 protein_aa=len(protein.removesuffix("*")) if protein is not None else NA,
                 utr5_explicit_coordinates=intervals(ordered(u5,tx.strand)),utr3_explicit_coordinates=intervals(ordered(u3,tx.strand)),
                 utr5_explicit_nt=sum(f.size for f in u5) if u5 else NA,utr3_explicit_nt=sum(f.size for f in u3) if u3 else NA,
                 utr5_inferred_candidate_nt=inferred5,utr3_inferred_candidate_nt=inferred3,
                 utr5_state=utr_state(u5,inferred5),utr3_state=utr_state(u3,inferred3),
                 start_codon=start,stop_codon=stop,first_phase=first_phase,phase_status=phase,frame_status="complete_frame" if full_frame else "partial_or_not_evaluable",
                 internal_stops=internal,ambiguous_nt=ambiguous,ambiguous_aa=ambiguous_aa,complete_model=full,
                 gff_partial_attributes=compact(f"{k}={v}" for f in [tx,*parts] for k,v in f.attrs.items()
                                                if k in {"partial","start_range","end_range","exception","transl_except"}),
                 frozen_model_integrity=evidence.get("model_integrity",NA),frozen_cds_integrity=evidence.get("cds_integrity",NA),
                 frozen_translation_status=evidence.get("translation_status",NA),
                 cds_exact=exact_cds,protein_exact=raw_protein_match,official_translation_exact=official_match,
                 gff_coords_ok=structure_ok,official_id_ok=upstream_ok and has_sequence,
                 official_cds_sha256=sha_text(official),official_protein_sha256=sha_text(peptide),
                 rebuilt_sha256=sha_text(rebuilt),observed_phases=compact(p.phase for p in parts),
                 expected_phases=compact(expected),translated_sha256=sha_text(aa.removesuffix("*").encode() if aa is not None else None),
                 translated_aa=len(aa.removesuffix("*")) if aa is not None else NA,terminal_star_removed=bool(aa and aa.endswith("*")),
                 codon_remainder=len(seq)%3 if seq is not None else NA,
                 alternative_start_only_diagnostic=alternative_start,
                 issue_codes=compact(issues))
    model["structure_eligible"] = structure_ok and upstream_ok and bool(parts)
    model["codon_eligible"] = (model["structure_eligible"] and full and exact_cds is True and raw_protein_match is True
                               and official_match is True and ambiguous==ambiguous_aa==0)
    model["model_qc"] = "PASS" if model["codon_eligible"] else "REVIEW" if structure_ok else "not_evaluable"
    return model


def base_row(r,payload):
    s = payload["sources"]
    return {k:r[k] for k in ("species_id","stable_locus_key","gene_id","assembly_version","annotation_version","SDR_family")} | {
        "source_gff3":s["gff3"]["local_path"], "source_genome":s["genome"]["local_path"],
        "source_cds":s["cds"]["local_path"], "source_protein":s["protein"]["local_path"]}


def structure_locus(r,asset,historical):
    base = base_row(r,asset)
    locus_key = r["stable_locus_key"]
    raw = asset["loci"].get(locus_key,[])
    if len(raw)!=1 or locus_key not in asset["windows"]:
        return dict(base,locus_mapping_status="gff_gene_missing_or_ambiguous",chromosome=r["chromosome"]), [], []
    gene = Feature(**raw[0])
    contig_class,sub = asset["component"][gene.seqid]
    match = (gene.seqid,gene.start,gene.end,gene.strand)==(r["chromosome"],int(r["start"]),int(r["end"]),r["strand"])
    base |= dict(raw_gff_gene_id=gene.key,chromosome=gene.seqid,locus_start=gene.start,locus_end=gene.end,
                 strand=gene.strand,gene_span_bp=gene.size,sequence_type=contig_class,subgenome=sub,
                 frozen_subgenome=r["subgenome"],seqid_span_bp=asset["sequence_lengths"][gene.seqid])
    records, errors, occupied = [],[],set()
    for entry in asset["transcripts"].get(gene.key,[]):
        tx = Feature(**entry)
        tid = tx_id(tx)
        if tid in occupied:
            errors.append((tid,"duplicate_transcript_id","多个 GFF3 转录本共用同一座内主键"))
            continue
        occupied.add(tid)
        try:
            children = [Feature(**f) for f in asset["children"].get(tx.key,[])]
            model = model_qc(base,gene,tx,children,asset["windows"][locus_key].encode(),asset,historical.get((locus_key,tid),{}))
        except (ValueError, KeyError, UnicodeError) as error:
            model = dict(base,transcript_id=tid,transcript_key=f"{locus_key}|{tid}",raw_gff_transcript_id=tx.key,
                         structure_eligible=False,codon_eligible=False,model_qc="not_evaluable",issue_codes="model_parse_failure")
            errors.append((tid,"model_parse_failure",str(error)))
        records.append(model)
    archived = {tid for key,tid in historical if key==locus_key}
    for tid in sorted(archived-occupied):
        errors.append((tid,"historical_transcript_not_in_local_gff","冻结异构体证据中的转录本未在官方 gene Parent 下定位"))
    locus = dict(base,locus_mapping_status="MATCH" if match else "frozen_coordinate_conflict",
                 official_transcript_count=len(records),frozen_isoform_count=int(r["isoform_count"]),
                 observed_coding_transcript_count=sum(isinstance(f.get("cds_parts"),int) for f in records),
                 historical_transcript_count=len(archived))
    return locus,records,errors
