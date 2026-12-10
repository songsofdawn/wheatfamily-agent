"""只读核查历史树、Pfam GA 及两个归档序列模式。"""

from collections import defaultdict
import re

from Bio import Phylo

from shared import C, FAMILIES, ISO, MAP, NA, PFAM, compact, fasta_records, rel, rows, sha_text, unique

MOTIFS = {"cofactor_like":r"TG...G.G","catalytic_YxxxK_like":r"Y...K"}


def load_history(frozen):
    keys = {r["stable_locus_key"] for r in frozen}
    iso = unique((r for r in rows(ISO) if r["stable_locus_key"] in keys),
                 lambda r:(r["stable_locus_key"],r["transcript_id"]))
    mappings = defaultdict(list)
    for r in rows(MAP):
        if r["stable_locus_key"] in keys:
            mappings[r["stable_locus_key"],r["transcript_id"]].append(r)
    assets, extras = {}, []
    for family in FAMILIES:
        path = C/family/"strict"
        members = list(rows(path/"members.tsv"))
        inputs = unique((dict(tip=h[0],seq=s) for h,s in fasta_records(path/"input.fasta")),lambda r:r["tip"])
        ali = unique((dict(tip=h[0],seq=s) for h,s in fasta_records(path/"alignment.fasta")),lambda r:r["tip"])
        tips = {leaf.name for leaf in Phylo.read(path/"ml.treefile","newick").get_terminals()}
        if set(inputs)!=set(ali) or set(inputs)!=tips or {r["tip_id"] for r in members}!=tips:
            raise ValueError(f"归档树资产 tip 集冲突 {family}")
        motifs = defaultdict(set)
        for row in rows(path/"motif_occurrences.tsv"):
            motifs[row["tip_id"]].add((row["pattern"],int(row["protein_from"]),int(row["protein_to"]),
                                       row["residue_string"],int(row["alignment_from"]),int(row["alignment_to"])))
        for member in members:
            key,tip = member["stable_locus_key"],member["tip_id"]
            data = (member,inputs[tip]["seq"],ali[tip]["seq"],motifs[tip],path)
            if member["role"]=="member" and key in keys:
                if key in assets:
                    raise ValueError(f"树归档重复座 {key}")
                assets[key] = data
            else:
                extras.append(dict(family=family,tip_id=tip,role=member["role"],species=member["species"],
                                   original_id=member["original_id"],sequence_sha256=sha_text(inputs[tip]["seq"]),
                                   archive_sha256=member["sequence_sha256"],alignment_matches=ali[tip]["seq"].replace(b"-",b"")==inputs[tip]["seq"],
                                   source=rel(path/"members.tsv"),strict_counted=False))
    pfam = {r["accession"].split(".")[0]+"."+r["model_version"]:r for r in rows(PFAM)}
    return iso,mappings,assets,extras,pfam


def check_tree(base, proteins, asset):
    if asset is None:
        return dict(status="tree_member_missing",tip_id=NA),None,set()
    member,seq,alignment,saved,path = asset
    official = proteins.get(member["transcript_id"],{})
    ungapped = alignment.replace(b"-",b"")
    digest = sha_text(seq)
    checks = (digest==member["sequence_sha256"], ungapped==seq,
              member["original_id"]==official.get("protein_fasta_id"), digest==official.get("official_protein_sha256"),
              member["family"]==base["SDR_family"],member["assembly_version"]==base["assembly_version"],
              member["annotation_version"]==base["annotation_version"])
    same = (member["transcript_id"],member["original_id"])==(base["evidence_transcript_id"],base["evidence_protein_id"])
    status = "tree_input_sequence_conflict" if not all(checks) else "MATCH" if same else "historical_tree_isoform_differs"
    row = dict(status=status,tip_id=member["tip_id"],tree_original_id=member["original_id"],
               tree_transcript_id=member["transcript_id"],tree_gff_transcript_id=official.get("raw_gff_transcript_id",NA),
               historical_focal=member["historical_focal"], actual_tree_aa=len(seq),
               member_sha256=member["sequence_sha256"],actual_input_sha256=digest,
               ungapped_alignment_sha256=sha_text(ungapped),official_tree_protein_sha256=official.get("official_protein_sha256",NA),
               member_hash_ok=checks[0],alignment_input_equal=checks[1],official_id_ok=checks[2],official_sha_ok=checks[3],
               frozen_family_agrees=checks[4],assembly_agrees=checks[5],annotation_agrees=checks[6],
               tree_input_same_evidence=same,tree_input_same_representative=member["original_id"]==base["representative_protein_id"]
               and member["transcript_id"]==base["representative_transcript_id"],source_members=rel(path/"members.tsv"),
               source_input=rel(path/"input.fasta"),source_msa=rel(path/"alignment.fasta"),source_tree=rel(path/"ml.treefile"))
    return row,alignment.decode() if all(checks) else None,saved


def domain_calls(serial, protein, pfam):
    hits, errors = [],[]
    for item in serial.split(";") if serial not in (NA,"") else ():
        try:
            version,span,coverage,bits,ga = item.split(":")
            start,end = map(int,span.split("-"))
            model = pfam[version]
            coverage, bits = float(coverage),float(bits)
            if not (1<=start<=end<=len(protein) and 0<=coverage<=1 and ga in ("True","False")):
                raise ValueError(item)
            hits.append(dict(pfam_version=version,start=start,end=end,coverage=coverage,domain_bits=bits,ga=ga=="True",
                             ga_sequence=model["ga_sequence"],ga_domain=model["ga_domain"],role=model["role"],
                             model_source=model["path"],model_sha256=model["local_sha256"]))
        except (ValueError,KeyError):
            errors.append(item)
    return hits,errors


def motif_hits(protein, aligned=None):
    columns = [i for i,ch in enumerate(aligned,1) if ch!="-"] if aligned else []
    if aligned and aligned.replace("-","")!=protein:
        raise ValueError("禁止跨异构体赋予 MSA 坐标")
    found = []
    for label,pattern in MOTIFS.items():
        for match in re.finditer(f"(?=({pattern}))",protein):
            start,end,seq = match.start()+1,match.start()+len(match[1]),match[1]
            found.append((label,start,end,seq,columns[start-1] if columns else NA,columns[end-1] if columns else NA))
    return found


def evidence_audit(model, protein, history, aligned, saved, pfam, roles):
    h = history or {}
    current = model.get("official_protein_sha256",NA)
    history_hash = h.get("sequence_sha256",NA)
    role = compact(roles)
    head = {k:model.get(k,NA) for k in ("species_id","stable_locus_key","gene_id","assembly_version",
                                        "annotation_version","SDR_family","transcript_id","protein_fasta_id",
                                        "official_protein_sha256","protein_aa")}
    head |= dict(model_roles=role,historical_sha256=history_hash,source=rel(ISO),
                 historical_pfam_sources=h.get("pfam_sources",NA),historical_family_assignment=h.get("SDR_family",NA),
                 family_blast=h.get("qualified_family_blast",NA),family_hmm=h.get("hmm_evidence",NA))
    if protein is None or not history or h.get("pfam_sources",NA)==NA:
        hits, errors, status = [], [], "evidence_unavailable"
    elif history_hash!=current:
        hits, errors, status = [], [], "historical_hash_conflict"
    else:
        hits,errors = domain_calls(h.get("pfam_evidence",NA),protein,pfam)
        status = ("domain_coordinate_or_registry_conflict" if errors else
                  "GA_supported" if any(hit["ga"] for hit in hits) else
                  "subthreshold_only" if hits else "not_detected_in_archived_search")
    motifs = motif_hits(protein,aligned) if protein else []
    motif_ok = set(motifs)==saved if aligned else NA
    head |= dict(domain_status=status,ga_domains=compact(f"{r['pfam_version']}:{r['start']}-{r['end']}" for r in hits if r["ga"]),
                 frozen_core_pass=h.get("core_domain_passed",NA),frozen_far_pair=h.get("far_pair",NA),
                 domain_errors=compact(errors),motif_status="scanned" if protein else "not_evaluable",
                 cofactor_hits=sum(m[0]=="cofactor_like" for m in motifs) if protein else NA,
                 yxxxk_hits=sum(m[0]=="catalytic_YxxxK_like" for m in motifs) if protein else NA,
                 msa_coordinates_for_actual_tree_model=bool(aligned),archived_motifs_agree=motif_ok,
                 function_evidence="sequence_pattern_and_domain_only")
    long_domains = [dict(head,**hit) for hit in hits]
    long_motifs = [dict(head,pattern=label,start=lo,end=hi,pattern_sequence=seq,msa_start=a,msa_end=b,
                        overlapping_ga_domains=compact(r["pfam_version"] for r in hits if r["ga"] and lo<=r["end"] and hi>=r["start"]),
                        contained_in_ga_domains=compact(r["pfam_version"] for r in hits if r["ga"] and r["start"]<=lo<=hi<=r["end"]))
                   for label,lo,hi,seq,a,b in motifs]
    return head,long_domains,long_motifs


def verify_sequence_map(model, mapping):
    answer = {}
    for name,digest in (("CDS","official_cds_sha256"),("protein","official_protein_sha256")):
        hit = [r["sha256"] for r in mapping if (r["collection"]=="evidence_CDS")== (name=="CDS")
               and r["protein_id"]==model.get("protein_fasta_id") and r["cds_id"]==model.get("cds_fasta_id")]
        answer[f"archived_map_{name}_hash_match"] = all(h==model.get(digest) for h in hit) if hit else NA
    return answer
