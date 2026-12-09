"""生成七物种候选名录、证据序列、成员矩阵和下游集合。"""
from collections import Counter, defaultdict
from contextlib import ExitStack
from hashlib import sha256 as hash_bytes

import yaml

from stage import (A, A1, B1, BT, NEW, OUT, ROOT, SDR, SPECIES, RULES, catalog, dump, emit, fasta_records,
                   indexed, read_json, relative, require, sha256, tsv)
from evidence import (ADMITTED, FORMAL, RANK, STATUSES, admitted_families, competing_families, grouping,
                      hypotheses, iso_family_level, iso_model, joined, original, present, read_domains,
                      read_hits, read_pfam_layers, representatives, translations, yes)
from inputs import pfam
from phase02b_benchmark import old_rows
from classify_species import hit_family


INTEGRATION = OUT/"integration"
COMPARISON = OUT/"comparison"
DATASETS = OUT/"datasets"
AUDIT = OUT/"audit"
AUX = {"SDR108E":"SDR108E/SDR115E 参考信号重叠，标签保持暂定",
       "SDR115E":"SDR108E/SDR115E 边界继续复核",
       "SDR93E":"留出校准的得分重叠，家族标签保持暂定"}


def bamodels(sid):
    paths = [A/"runs/family.tsv", A/"runs/old_hmm.tsv"] if sid=="Ta" else [original_paths(sid)[0].parent/"hmm_hits.tsv"]
    hits = grouping((r for path in paths for r in old_rows(path)),"protein_id")
    return hits, ";".join(relative(p) for p in paths)


def original_paths(sid):
    from evidence import source
    return source(sid)[1:]


def hsp_summary(hits):
    if not hits:
        return "NA"
    r = max(hits,key=lambda h:(h["bitscore"],-h["evalue"],h["query_id"]))
    return f"{r['query_id']}:{r['pident']}:{r['query_coverage']:.4f}:{r['target_coverage']:.4f}:{r['bitscore']}:{r['evalue']}:{r['sstart']}-{r['send']}"


def candidate_sequences(sid, isoforms, entry, reps):
    ids = {r["protein_id"] for rows in isoforms.values() for r in rows}
    wanted_cds = {r["cds_fasta_id"] for rows in isoforms.values() for r in rows}
    rep_ids = {reps[gid]["protein_id"] for gid in isoforms if reps[gid]["protein_id"]}
    require(rep_ids <= ids,f"{sid} 代表蛋白未包含于候选座的全部异构体")
    proteins = {h[0]:seq for h,seq in fasta_records(ROOT/entry["files"]["protein"]) if h[0] in ids}
    cds = {h[0]:seq for h,seq in fasta_records(ROOT/entry["files"]["cds"]) if h[0] in wanted_cds}
    require(proteins.keys()==ids and cds.keys()==wanted_cds,f"{sid} 蛋白或 CDS 序列不能完整回溯")
    return proteins,cds


def subgenome(sid, chrom, metadata):
    if sid not in {"Ta","Td","Tdic"}:
        return "NA"
    chromosomes = {str(c) for c in metadata[sid]["main_chromosomes"]}
    if chrom in chromosomes and chrom[-1] in {"A","B","D"}:
        return chrom[-1]
    return "unplaced_or_uncertain"


def named_family(row,sid,metadata,positive_hits):
    level = iso_family_level(row)
    alternatives = hypotheses(row)
    peaks = hit_family(positive_hits,metadata)
    if sid=="Ta":
        if peaks:
            maximum = max(h["bitscore"] for h in peaks.values())
            alternatives |= {f for f,h in peaks.items() if h["bitscore"]>=maximum-RULES["homology_score_margin"]}
        if row["identity_status"] in ADMITTED and len(alternatives)>1:
            level = "competing_family_evidence"
    return level,alternatives,peaks


def strict_reasons(locus, focal):
    return [reason for bad,reason in (
        (locus["audited_identity_status"]!="high_confidence","identity_below_high_confidence"),
        (locus["family_confidence"]!="formal_supported","insufficient_family_evidence"),
        (locus["isoform_conflict"] or locus["family_competition"],"family_competition"),
        (locus["non_SDR_conflict"],"non_sdr_competition"),
        (focal["model_integrity"]!="apparently_intact" or focal["cds_integrity"]!="complete","model_not_confirmed_complete"),
        (focal["protein_has_internal_stop"] or focal["uncertain_residues"],"sequence_integrity_warning"),
        (not (focal["core_domain_passed"] or focal["far_pair"]),"missing_compatible_core_or_FAR"),
    ) if bad]


def select_focal(admitted, fallback, family):
    if not admitted:
        return fallback
    return max(admitted,key=lambda r:(r["SDR_family"]==family, RANK[r["identity_status"]],
               r["family_confidence"]=="formal_supported", r["model_integrity"]=="apparently_intact",
               r["cds_integrity"]=="complete", r["protein_id"]==fallback["protein_id"], r["protein_id"]))


def integrate_species(sid, entry, species_config, audit_rows, historic_overlay, prior_bounded, canonical, seqfiles, seqindex):
    phase,gene_path,iso_path,genes,isoforms = original(sid)
    domains = read_domains(sid)
    hmms,hmm_source = bamodels(sid)
    (pos,neg,supp),blast_sources = read_hits(sid)
    reps = representatives(sid)
    proteins,cds = candidate_sequences(sid,isoforms,entry,reps)
    cds_qc = translations(sid,proteins.keys())
    differences = {(r["species"],r["gene_id"]) for r in tsv(AUDIT/"isoform_specific_member_audit.tsv")}
    review_queue = grouping((r for r in tsv(AUDIT/"remaining_manual_review_queue.tsv") if r["species"]==sid),"gene_id")
    models = pfam()
    ref_path = SDR/"phase02b/reference/sdr_reference_metadata.tsv" if sid=="Ta" else OUT/"config/query_reference_metadata.tsv"
    metadata = indexed(tsv(ref_path),"reference_id")
    gene_data, iso_data, memberships = [], [], []
    for gid,locus in sorted(genes.items()):
        row_group = isoforms[gid]
        orig_status = locus["identity_status"]
        audit = audit_rows.get((sid,gid),{})
        status = audit.get("audited_status",orig_status)
        previous = historic_overlay.get(gid,{}) if sid=="Ta" else {}
        assembly = entry["assembly_accession"]
        locus_key = f"{sid}|{assembly}|{gid}"
        rep = reps[gid]
        families = admitted_families(row_group)
        iso_conflict = len(families)>1
        group_comp = competing_families(row_group)
        original_label = locus["family_call"]
        historic = original_label if present(original_label) and not FORMAL.fullmatch(original_label) and status in ADMITTED else "NA"
        label = original_label if FORMAL.fullmatch(original_label) and not iso_conflict and status in ADMITTED else "NA"
        new_iso = []
        for raw in row_group:
            pid = raw["protein_id"]
            sequence = proteins[pid]
            seq_hash = hash_bytes(sequence).hexdigest()
            related = cds_qc[pid]
            ev_status = raw["identity_status"]
            level, other_families, peaks = named_family(raw,sid,metadata,pos[pid])
            called = raw["family_call"]
            group_comp |= ev_status in ADMITTED and level=="competing_family_evidence"
            model, flags = iso_model(raw,domains[pid],RULES,models)
            core = any(d["passed"] and d["hmm_coverage"]>=RULES["core_hmm_coverage"] and
                       models.get(d["model"].split(".")[0],{}).get("role")=="core" for d in domains[pid])
            audit_conflict = pid in audit.get("competition_proteins","").split(";")
            new_iso.append(dict(species_id=sid,assembly_version=assembly,gene_id=gid,stable_locus_key=locus_key,
                protein_id=pid,transcript_id=raw["transcript_id"],cds_fasta_id=raw["cds_fasta_id"],
                gff_transcript_id=related["gff_transcript_id"],sequence_sha256=seq_hash,
                cross_species_sequence_id=f"{sid}|{assembly}|{pid}", exact_sequence_group=f"{sid}|sha256_{seq_hash}",
                shared_search_id=pid,search_mode="all_official_isoforms",search_source_phase=phase,
                official_representative=related["gff_transcript_id"] in canonical.get(sid,set()),
                rule_selected_representative=pid==rep["protein_id"],is_original_evidence_protein=pid==locus["representative_protein"],
                direct_candidate=yes(raw["direct_candidate"]),identity_status=ev_status,audited_locus_status=status,
                SDR_family=called if FORMAL.fullmatch(called) else "NA",
                historical_family_group=called if present(called) and not FORMAL.fullmatch(called) else "NA",
                family_confidence=level,hypothesis_families=joined(other_families),
                qualified_family_blast=joined(f"{f}={h['bitscore']}" for f,h in peaks.items()),
                boundary_dual_qualified_blast={"SDR108E","SDR115E"} <= peaks.keys(),
                boundary_blast_bits_gap=abs(peaks["SDR108E"]["bitscore"]-peaks["SDR115E"]["bitscore"])
                   if {"SDR108E","SDR115E"} <= peaks.keys() else "NA",
                model_integrity=model,model_flags=flags,
                protein_has_internal_stop=bool(int(related["protein_internal_stops"])),uncertain_residues=int(related["uncertain_residues"]),
                cds_integrity=related["cds_status"],translation_status=related["translation_status"],
                core_domain_passed=core,far_pair=yes(raw["far_architecture"]),
                pfam_evidence=joined(f"{d['model']}:{d['protein_from']}-{d['protein_to']}:{d['hmm_coverage']:.5f}:{d['domain_bits']:.3f}:{d['passed']}"
                                     for d in domains[pid]),
                blast_sdr=hsp_summary(pos[pid]),blast_v03_negative=hsp_summary(neg[pid]),blast_supplemental_negative=hsp_summary(supp[pid]),
                hmm_evidence=joined(f"{h['model']}:{h['protein_from']}-{h['protein_to']}:{h['sequence_bits']:.3f}:{h['domain_bits']:.3f}:{h['passed']}"
                                     for h in hmms[pid]),
                far_evidence=joined(f"{d['model']}:{d['protein_from']}-{d['protein_to']}:{d['hmm_coverage']:.5f}:{d['passed']}"
                    for d in domains[pid] if d["model"].split(".")[0] in {"PF07993","PF03015"}),
                competing_pfam=raw["competing_pfam"],non_sdr_conflict=present(raw["competing_pfam"]) or audit_conflict,
                phylogeny_status=raw["phylogeny_status"],phylogeny_family=raw["phylogeny_family"],
                supporting_evidence=raw.get("supporting_methods",raw.get("discovery_routes","NA")),
                raw_reason=raw["reasons"],source_file=relative(iso_path),source_record_id=pid,
                pfam_sources=";".join(read_pfam_layers(sid)),blast_sources=";".join(blast_sources),hmm_sources=hmm_source))
        by_id = {r["protein_id"]:r for r in new_iso}
        accepted = [r for r in new_iso if r["identity_status"] in ADMITTED and status in ADMITTED]
        strong = [r for r in accepted if r["SDR_family"]==label and r["family_confidence"]=="formal_supported"]
        focal = select_focal(accepted,by_id[locus["representative_protein"]],label)
        family_level = ("unresolved_identity" if status=="ambiguous" else "not_admitted" if status=="rejected" else
                        "competing_family_evidence" if iso_conflict or group_comp else "formal_supported" if strong else
                        "formal_provisional" if present(label) else "historical_reference_group" if present(historic) else "unassigned")
        if group_comp:
            label = "NA"
        formal_or_history = label if present(label) else historic
        discordant = (sid,gid) in differences
        reasons = {r["review_type"] for r in review_queue[gid]}
        anomalous = any(r["model_integrity"] not in {"apparently_intact","insufficient_evidence"} or
                        present(r["model_flags"]) for r in new_iso)
        non_sdr = any(r["non_sdr_conflict"] for r in new_iso)
        if anomalous:
            reasons.add("model_anomaly")
        if status=="ambiguous":
            reasons.add("identity_unresolved")
        if iso_conflict or group_comp:
            reasons.add("family_competition")
        if status in ADMITTED and not present(formal_or_history):
            reasons.add("family_unassigned")
        row = dict(species_id=sid,scientific_name=entry["scientific_name"],cultivar=entry["cultivar"],assembly_version=assembly,
                   annotation_version=entry["annotation_version"],gene_id=gid,stable_locus_key=locus_key,chromosome=locus["seqid"],
                   subgenome=subgenome(sid,locus["seqid"],species_config),start=locus["start"],end=locus["end"],strand=locus["strand"],
                   representative_transcript_id=rep["transcript_id"],representative_protein_id=rep["protein_id"],
                   representative_status=rep["representative_status"],representative_rule=rep["selection_rule"],
                   original_evidence_protein=locus["representative_protein"],evidence_protein_id=focal["protein_id"],
                   evidence_transcript_id=focal["transcript_id"],evidence_cds_id=focal["cds_fasta_id"],
                   evidence_selection_rule="original_v03_source" if not accepted else
                         "matching_family_then_v03_identity_family_evidence_model_and_stable_id",
                   isoform_count=len(new_iso),unique_protein_count=len({r["sequence_sha256"] for r in new_iso}),
                   original_identity_status=orig_status,audited_identity_status=status,phase03a1_identity_status=previous.get("audited_status","NA"),
                   SDR_family=label,family_confidence=family_level,original_family=original_label,
                   phase03a1_family=previous.get("audited_family_label","NA"),historical_family_group=historic,
                   hypothesis_families=joined(f for r in new_iso for f in r["hypothesis_families"].split(";")),
                   model_integrity=focal["model_integrity"],model_anomaly=anomalous,model_flags=focal["model_flags"],
                   isoform_conflict=iso_conflict,family_competition=iso_conflict or group_comp,non_SDR_conflict=non_sdr,
                   nonrepresentative_evidence=discordant,review_status="rejected_with_concordant_evidence" if status=="rejected" else
                       "unresolved" if reasons else "provisional_no_priority_flag",review_reasons=joined(reasons),
                   supporting_evidence=focal["supporting_evidence"],source_phase=phase,source_file=relative(gene_path),
                   overlay_file=relative(AUDIT/"hard_negative_audit.tsv") if audit else "NA",
                   audit_reason=audit.get("reason","original_status_retained"),
                   protocol_version="v0.3_provisional")
        checks = strict_reasons(row,focal)
        strict = not checks
        member_b = status in ADMITTED
        unresolved = status=="ambiguous" or (status in ADMITTED and bool(reasons))
        tree_bounded = any(r["phylogeny_status"]=="supported" and r["phylogeny_family"]==label
                           for r in accepted if r["SDR_family"]==label)
        bounded_source = ("phase03a1_additional_family_review" if (gid,label) in prior_bounded and sid=="Ta" else
                          "v03_same_family_local_tree" if tree_bounded else "NA")
        bounded = member_b and present(label) and not row["family_competition"] and not row["non_SDR_conflict"] and (
            bounded_source!="NA") and focal["model_integrity"]=="apparently_intact"
        eligible = member_b and present(label) and not row["family_competition"] and not non_sdr and (
            focal["model_integrity"]=="apparently_intact" and focal["cds_integrity"]=="complete")
        row.update(strict_comparison=strict,provisional_accepted=member_b,unresolved_dataset=unresolved,
                   bounded_comparison=bounded,bounded_evidence=bounded_source if bounded else "NA",
                   evidence_fasta_eligible=eligible)
        gene_data.append(row)
        memberships.append({k:row[k] for k in ("species_id","gene_id","stable_locus_key","audited_identity_status","SDR_family",
            "evidence_protein_id","strict_comparison","provisional_accepted","unresolved_dataset","bounded_comparison")}
            | dict(strict_exclusion_reasons=joined(checks),unresolved_reasons=row["review_reasons"]))
        for item in new_iso:
            item["is_SDR_evidence_protein"] = item["protein_id"]==focal["protein_id"]
            iso_data.append(item)
            p = item["protein_id"]
            groups = []
            if item["rule_selected_representative"]:
                groups.append("representative")
            if item["identity_status"] in ADMITTED and member_b:
                groups.extend(("accepted", item["identity_status"]))
            if status in {"ambiguous","rejected"} and item["direct_candidate"]:
                groups.append(status)
            if p==focal["protein_id"] and eligible:
                groups.extend(("evidence","evidence_CDS"))
            for group in groups:
                nc = group=="evidence_CDS"
                sequence_id = f"{item['cross_species_sequence_id']}|CDS" if nc else item["cross_species_sequence_id"]
                seq = cds[item["cds_fasta_id"]] if nc else proteins[p]
                stream = seqfiles[group]
                stream.write(f">{sequence_id}\n")
                stream.writelines(seq[i:i+80].decode()+"\n" for i in range(0,len(seq),80))
                seqindex.append(dict(collection=group,sequence_id=sequence_id,stable_locus_key=locus_key,
                                     species_id=sid,gene_id=gid,protein_id=p,transcript_id=item["transcript_id"],
                                     cds_id=item["cds_fasta_id"],sha256=hash_bytes(seq).hexdigest(),
                                     source_file=entry["files"]["cds" if nc else "protein"]))
    return gene_data,iso_data,memberships


def official_canonical_transcripts():
    result = defaultdict(set)
    for folder in (BT,OUT):
        for r in tsv(folder/"inventory/gene_transcript_mapping.tsv"):
            if r["species"] in SPECIES and yes(r["canonical"]) and r["protein_id"]:
                result[r["species"]].add(r["gff_transcript_id"])
    return result


def family_registry(genes):
    ref = grouping(tsv(SDR/"phase02b/reference/sdr_reference_metadata.tsv"),"family")
    models = grouping(tsv(OUT/"config/hmm_model_policy.tsv"),"family")
    used = {f for r in genes for k in ("SDR_family","historical_family_group","hypothesis_families")
            for f in r[k].split(";") if present(f)}
    all_labels = (set(ref)|set(models)|used)-{"","NA","Unclassified"}
    rows = []
    for label in sorted(all_labels):
        evidence = joined(row["phase02c_status"] for row in models[label] if row["origin"]=="phase02b_rebuilt")
        formal = bool(FORMAL.fullmatch(label)) and bool(ref[label] or models[label])
        rows.append(dict(family=label,label_type="formal_SDR_number" if formal else "historical_reference_group",
                         original_labels=joined(r["family"] for r in ref[label]),
                         synonyms="NA", reference_records=len(ref[label]),model_calibration=evidence,
                         observed_in_stage=label in used,evidence_status="provisional",restriction=AUX.get(label,"NA")))
    rows.extend(dict(family=f,label_type="classification_state",original_labels="NA",synonyms="NA",
                     reference_records=0,model_calibration="NA",observed_in_stage=True,evidence_status="unresolved",
                     restriction="证据未收敛") for f in ("unassigned","competing_family_evidence"))
    emit(INTEGRATION/"SDR_family_registry.tsv",rows)
    return [r["family"] for r in rows if r["label_type"]=="formal_SDR_number"],models,ref


def build_matrices(genes, isoforms, families, models, refs):
    by_species = grouping(genes,"species_id")
    summaries, frequencies, subs = [], [], []
    inventories = indexed([r for r in tsv(BT/"inventory/transcript_inventory.tsv")]
                       + [r for r in tsv(OUT/"species_inventory.tsv")],"species")
    coverage = indexed(tsv(OUT/"search_coverage.tsv"),"species")
    counters = {kind:Counter() for kind in ("high_confidence","provisional_accepted","ambiguous","bounded_comparison",
                                            "strict_comparison")}
    boundary, boundary_rows = set(), []
    for r in isoforms:
        alternate = set(r["hypothesis_families"].split(";"))
        if r["boundary_dual_qualified_blast"]:
            boundary.add(r["stable_locus_key"])
        if r["boundary_dual_qualified_blast"] or {"SDR108E","SDR115E"} <= alternate:
            boundary_rows.append({k:r[k] for k in ("species_id","gene_id","stable_locus_key","protein_id","identity_status",
                 "SDR_family","hypothesis_families","qualified_family_blast","boundary_dual_qualified_blast",
                 "boundary_blast_bits_gap","hmm_evidence","source_file")})
    for sid in SPECIES:
        rows = by_species[sid]
        state = Counter(r["audited_identity_status"] for r in rows)
        original_state = Counter(r["original_identity_status"] for r in rows)
        baseline = (read_json(A/"run_manifest.json")["summary"]["official_proteins"] if sid=="Ta" else
                    read_json(B1/"runs"/sid/"search_status.json")["target_proteins"] if sid not in NEW else
                    int(coverage[sid]["searched_proteins"]))
        n = int(inventories[sid]["coding_genes"])
        accepted = sum(state[k] for k in ADMITTED)
        labeled = {r["SDR_family"] for r in rows if present(r["SDR_family"]) and r["audited_identity_status"] in ADMITTED
                   and not r["family_competition"]}
        summaries.append(dict(species=sid,coding_genes=n,official_protein_isoforms=inventories[sid]["protein_ids"],searched_proteins=baseline,
                          candidate_loci=len(rows), **{k:state[k] for k in STATUSES},
                          **{"original_"+k:original_state[k] for k in STATUSES},provisional_accepted=accepted,
                          formal_numbered_families=len(labeled),
                          historical_reference_groups=len({r["historical_family_group"] for r in rows if present(r["historical_family_group"])}),
                          family_unassigned=sum(r["audited_identity_status"] in ADMITTED and r["family_confidence"]=="unassigned" for r in rows),
                          competing_family_loci=sum(r["family_competition"] for r in rows),
                          admitted_isoform_family_conflicts=sum(r["isoform_conflict"] for r in rows),
                          model_anomaly_loci=sum(r["model_anomaly"] for r in rows),
                          nonrepresentative_supported_loci=sum(r["nonrepresentative_evidence"] for r in rows),
                          dual_SDR108E_SDR115E_evidence_loci=sum(r["stable_locus_key"] in boundary for r in rows),
                          strict_loci=sum(r["strict_comparison"] for r in rows),bounded_loci=sum(r["bounded_comparison"] for r in rows),
                          coding_protein_isoform_mean=inventories[sid]["coding_genes_proteins_mean"],
                          coding_protein_isoform_median=inventories[sid]["coding_genes_proteins_median"],
                          coding_protein_isoform_p95=inventories[sid]["coding_genes_proteins_p95"],
                          candidate_per_1000=round(len(rows)*1000/n,6),accepted_per_1000=round(accepted*1000/n,6),
                          high_confidence_per_1000=round(state["high_confidence"]*1000/n,6)))
        distribution = Counter()
        for r in rows:
            family = r["SDR_family"]
            admitted = r["audited_identity_status"] in ADMITTED
            if r["audited_identity_status"]=="ambiguous" or (admitted and r["family_competition"]):
                for f in set(r["hypothesis_families"].split(";")) & set(families):
                    counters["ambiguous"][sid,f] += 1
            if not admitted or r["family_competition"] or not present(family):
                group = "competing" if r["family_competition"] else r["historical_family_group"]
            else:
                counters["provisional_accepted"][sid,family] += 1
                counters["high_confidence"][sid,family] += (r["audited_identity_status"]=="high_confidence" and
                                                            r["family_confidence"]=="formal_supported")
                counters["strict_comparison"][sid,family] += r["strict_comparison"]
                counters["bounded_comparison"][sid,family] += r["bounded_comparison"]
                group = family
            if sid in {"Ta","Tdic","Td"}:
                distribution[r["subgenome"],group,r["audited_identity_status"]] += 1
        for (sub,fam,status),n_rows in sorted(distribution.items()):
            subs.append(dict(species=sid,subgenome=sub,family=fam,status=status,loci=n_rows))
        frequencies.extend(dict(species=sid,family=f,accepted_loci=counters["provisional_accepted"][sid,f],
                       all_accepted_loci=accepted,proportion=round(counters["provisional_accepted"][sid,f]/accepted,8))
                           for f in families if counters["provisional_accepted"][sid,f])
    emit(COMPARISON/"species_SDR_summary.tsv",summaries)
    emit(COMPARISON/"family_accepted_proportions.tsv",frequencies)
    emit(COMPARISON/"subgenome_family_distribution.tsv",subs)
    emit(COMPARISON/"SDR108E_SDR115E_boundary_evidence.tsv",boundary_rows)
    for name,counter in counters.items():
        emit(COMPARISON/f"family_{name}_matrix.tsv",
             [dict(family=f,**{sid:counter[sid,f] for sid in SPECIES}) for f in families])
    rows = []
    for f in families:
        detectable = bool(refs[f] or any(r["path"]!="NA" for r in models[f]))
        data = {}
        for sid in SPECIES:
            value = next((label for kind,label in (("high_confidence","confident_detected"),
                           ("provisional_accepted","provisionally_detected"),("ambiguous","ambiguous_only"))
                          if counters[kind][sid,f]),None)
            data[sid] = value or ("not_detected" if detectable else "insufficient_evidence")
        rows.append(dict(family=f,**data))
    emit(COMPARISON/"family_presence_status_matrix.tsv",rows)


def main():
    canonical = official_canonical_transcripts()
    catalog_rows = catalog()
    species_config = yaml.safe_load((ROOT/"config/species.yaml").read_bytes())
    negative = {(r["species"],r["gene_id"]):r for r in tsv(AUDIT/"hard_negative_audit.tsv")}
    overlay = indexed(tsv(A1/"Ta_SDR_audited_classification.tsv"),"gene_id")
    bounded = {(r["gene_id"],r["family"]) for r in tsv(A1/"family_bounded_comparison_members.tsv")}
    seqdir = INTEGRATION/"sequences"
    seqdir.mkdir(parents=True,exist_ok=True)
    fasta_names = ("accepted","high_confidence","probable","ambiguous","rejected","representative","evidence","evidence_CDS")
    sequence_map, gene_rows, iso_rows, membership = [], [], [], []
    with ExitStack() as stack:
        files = {name:seqdir/f"Triticeae_SDR_{name}{'' if name=='evidence_CDS' else '_proteins'}.fasta" for name in fasta_names}
        streams = {name:stack.enter_context(path.open("w",encoding="ascii",newline="\n")) for name,path in files.items()}
        for sid in SPECIES:
            a,b,c = integrate_species(sid,catalog_rows[sid],species_config,negative,overlay,bounded,canonical,streams,sequence_map)
            gene_rows.extend(a)
            iso_rows.extend(b)
            membership.extend(c)
            print(f"{sid} 整合 {len(a)} 个基因座和 {len(b)} 个异构体",flush=True)
    emit(INTEGRATION/"Triticeae_SDR_gene_catalog.tsv",gene_rows)
    emit(INTEGRATION/"Triticeae_SDR_isoform_evidence.tsv",iso_rows)
    emit(seqdir/"sequence_id_mapping.tsv",sequence_map)
    emit(INTEGRATION/"outgroup_benchmark_index.tsv",[dict(species_id=sid,assembly_version=catalog_rows[sid]["assembly_accession"],
         reference_material=catalog_rows[sid]["cultivar"],status="benchmark_only",protocol_context="phase02_02b_02c",
         source_file=relative(SDR/f"benchmark/{sid}/latest.json"),
         validation_overview=relative(SDR/"phase02c/benchmark/panel_metrics.tsv")) for sid in ("At","Os")])
    families,models,refs = family_registry(gene_rows)
    build_matrices(gene_rows,iso_rows,families,models,refs)
    emit(DATASETS/"dataset_membership_audit.tsv",membership)
    datasets = {}
    for name,key in (("strict_comparison_set","strict_comparison"),("provisional_accepted_set","provisional_accepted"),
                     ("unresolved_candidate_set","unresolved_dataset")):
        rows = [r for r in gene_rows if r[key]]
        path = DATASETS/f"{name}.tsv"
        emit(path,rows,list(gene_rows[0]))
        datasets[name] = dict(loci=len(rows),path=relative(path),sha256=sha256(path),
                              by_species=dict(Counter(r["species_id"] for r in rows)))
    dump(DATASETS/"dataset_manifest.json",dict(protocol="v0.3_provisional",datasets=datasets,
        strict_subset_of_provisional=True,unresolved_can_overlap_provisional=True,
        sequence_collections={name:dict(path=relative(path),sha256=sha256(path),
             records=sum(r["collection"]==name for r in sequence_map)) for name,path in files.items()}))


if __name__ == "__main__":
    main()
