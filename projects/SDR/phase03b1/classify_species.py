"""整合统一搜索证据，独立记录身份、家族和序列模型状态。"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
import re

from inputs import (OUT, ROOT, RUN, RULES, catalog, compression_open, dump, fasta, need, pfam, read_snapshot,
                    read_species, sha256, table, write_tsv)
from classify import load_blast, top_fields
from families.build_reference_catalog import write_fasta
from families.classify_candidates import group, sequence_integrity
from families.run_hmm_search import FIELDS as HMM_FIELDS
from families.run_blast_search import FIELDS as BLAST_FIELDS
from methods import joined, present
from phase02b_benchmark import ADMITTED, classify_protein, compatible, old_rows, pfam_id
from phase02b_phylogeny import apply_phylogeny
from review import decision, summarize
from validate_genomes import attribute, attributes, relation_values


FORMAL = re.compile(r"SDR[0-9]+[ACEDU]\Z")
MODEL_LEVELS = {"apparently_intact","suspected_truncated","incomplete_domain","possible_fusion",
                "annotation_uncertain","insufficient_evidence"}
MODEL_ALERTS = MODEL_LEVELS - {"apparently_intact","insufficient_evidence"}
NEGATIVE_MARKERS = {
    "alcohol dehydrogenase":"PF00107","malate dehydrogenase":"PF00056",
    "lactate dehydrogenase":"PF00056","aldo-keto":"PF00248","chalcone reductase":"PF00248",
}


def write(path, data, fields=None):
    data = list(data)
    write_tsv(path, fields or list(dict.fromkeys(k for r in data for k in r)), data)


def coord_audit(sid, relations):
    entry = catalog()[sid]
    identifiers = {r["gff_gene_id"] for r in relations.values()} | {r["gff_transcript_id"] for r in relations.values()}
    transcripts = {r["gff_transcript_id"] for r in relations.values()}
    features, segments, lengths = {}, defaultdict(set), {}
    counts, headers = Counter(), []
    with compression_open(ROOT/entry["files"]["gff3"]) as handle:
        for raw in handle:
            if raw.startswith(b"##sequence-region "):
                _, chrom, a, b = raw.decode().split()
                lengths[chrom] = int(a),int(b)
            if raw.startswith(b"#"):
                if raw.startswith((b"##genome-", b"#!genome-")):
                    headers.append(raw.decode().strip())
                continue
            chrom, _, kind, lo, hi, _, strand, phase, extra = raw.decode().rstrip("\r\n").split("\t")
            start,end = int(lo),int(hi)
            need(start>=1 and start<=end, f"{sid} GFF3 坐标无效：{chrom}:{lo}-{hi}")
            if chrom in lengths:
                low, high = lengths[chrom]
                need(low<=start<=end<=high, f"{sid} GFF3 坐标超过序列区域：{chrom}:{lo}-{hi}")
            else:
                counts["features_relying_on_phase01_genome_coordinate_check"] += 1
            if kind not in {"gene","mRNA","transcript","pseudogene","CDS"}:
                continue
            info = attributes(extra)
            ident = attribute(info,"ID")
            if kind == "CDS":
                for parent in relation_values(info,"Parent"):
                    if parent in transcripts:
                        segments[parent].add((ident,chrom,strand))
            if ident in identifiers:
                need(ident not in features, f"{sid} GFF3 主键重复：{ident}")
                features[ident] = dict(seqid=chrom,gff_id=ident,start=start,end=end,strand=strand,
                                       gff_parents=relation_values(info,"Parent"))
    need(any(entry["assembly_accession"] in h for h in headers), f"{sid} GFF3 组装头无对应 accession")
    need(set(features)==identifiers, f"{sid} GFF3 未覆盖蛋白编码映射的基因和转录本")
    for pid,r in relations.items():
        gene, transcript = features[r["gff_gene_id"]],features[r["gff_transcript_id"]]
        need(gene["seqid"] == transcript["seqid"] == r["seqid"] and gene["strand"]==transcript["strand"] and
             gene["start"]<=transcript["start"]<=transcript["end"]<=gene["end"] and
             r["gff_gene_id"] in transcript["gff_parents"], f"{sid} 基因与转录本坐标映射不符：{pid}")
        records = segments[r["gff_transcript_id"]]
        need(bool(records) and
             (r["gff_protein_id"] == "NA" or (r["gff_protein_id"],r["seqid"],transcript["strand"]) in records),
             f"{sid} GFF3 CDS 映射不符：{pid}")
    return features, dict(checked_protein_gff_mappings=len(relations), gff_mapped_features=len(features),
                          gff_assembly_headers=headers,gff_sequence_regions=len(lengths), **counts)


def homology(hit):
    return hit["pident"] >= RULES["homology_identity"] and (
        min(hit["query_coverage"],hit["target_coverage"]) >= RULES["homology_reciprocal_coverage"])


def hit_family(hits, metadata):
    peaked = {}
    for h in hits:
        family = metadata[h["query_id"]]["family"]
        if family not in ("NA","Unclassified") and homology(h) and (
                family not in peaked or h["bitscore"] > peaked[family]["bitscore"]):
            peaked[family] = h
    return dict(sorted(peaked.items(), key=lambda x:(-x[1]["bitscore"],x[0])))


def supplement(domains, supplemental, positives, positive, hard_meta):
    maximum = max((h["bitscore"] for h in positives if homology(h)), default=0)
    negatives = [h for h in supplemental if homology(h) and h["bitscore"] >= maximum+RULES["homology_score_margin"]]
    markers = []
    for h in negatives:
        name = hard_meta[h["query_id"]].lower()
        expected = {pf for key,pf in NEGATIVE_MARKERS.items() if key in name}
        for d in domains:
            if (d["passed"] and pfam_id(d) in expected and d["hmm_coverage"] >= RULES["competing_hmm_coverage"] and
                compatible(d,h,("sstart","send"))):
                markers.append(d["model"])
    return bool(negatives), joined(sorted(set(markers))), bool(markers) and not positive


def integrity(sequence, row, domains, best, pf_meta):
    core = [h for h in domains if h["passed"] and pf_meta.get(pfam_id(h),{}).get("role")=="core"]
    rival = [h for h in domains if h["passed"] and pf_meta.get(pfam_id(h),{}).get("role")=="confounder"]
    partial = any(h["hmm_coverage"] < RULES["core_hmm_coverage"] for h in core)
    full = any(h["hmm_coverage"] >= RULES["core_hmm_coverage"] for h in core)
    truncated = bool(best and core and best["pident"]>=RULES["homology_identity"] and best["target_coverage"]>=0.75 and
                     0.25<=best["query_coverage"]<0.60 and best["slen"]/best["qlen"]<0.60)
    fusion = any(a["protein_to"]<b["protein_from"] or b["protein_to"]<a["protein_from"] for a in core for b in rival)
    extra = bool(best and core and best["pident"]>=RULES["homology_identity"] and best["query_coverage"]>=0.70 and
                 best["target_coverage"]<0.50 and best["slen"]/best["qlen"]>1.75 and not row["far_architecture"])
    tags = []
    for flag, name in ((partial,"core_domain_partial"),(truncated,"truncated_vs_reference"),
                       (fusion,"disjoint_competing_domain"),(extra,"extra_region_vs_reference")):
        if flag:
            tags.append(name)
    disruption = sequence_integrity(sequence,row)
    if disruption != "no_detected_disruption":
        tags.append(disruption)
    model = ("suspected_truncated" if truncated else "possible_fusion" if fusion or extra else
             "annotation_uncertain" if disruption!="no_detected_disruption" else
             "incomplete_domain" if partial and not full else
             "apparently_intact" if row["status"] in ADMITTED else "insufficient_evidence")
    return model, joined(tags), bool(truncated or fusion or extra or partial or disruption!="no_detected_disruption")


def family_detail(row, family_models, reference):
    candidates = set(row["v03_family_evidence"].split(",")) - {"NA","Unclassified"}
    candidates |= set(row["near_reference_families"].split(";")) - {"NA"}
    family = row["family_call"]
    if present(family):
        candidates.add(family)
    if row["identity_status"] not in ADMITTED:
        return "unresolved_identity" if row["identity_status"]=="ambiguous" else "not_admitted", candidates
    if len(candidates)>1:
        return "competing_family_evidence", candidates
    if not present(family):
        return "family_unassigned", candidates
    if not FORMAL.fullmatch(family):
        return "historical_reference_group", candidates
    c_supported = any(family_models[m]["family"]==family for m in row["c_calibrated_models"].split(";") if m!="NA") and (
        reference.get(row["positive_query"],{}).get("family")==family)
    if c_supported or (row["far_architecture"] and family=="SDR117E"):
        return "formal_supported", candidates
    return "formal_provisional", candidates


def read_search(folder, output):
    pf_meta = pfam()
    metadata = {r["reference_id"]:r for r in table(OUT/"config/query_reference_metadata.tsv")}
    family_models = {(r["origin"],r["model"]):r for r in table(OUT/"config/hmm_model_policy.tsv") if r["path"]!="NA"}
    pref = {m:r for (origin,m),r in family_models.items() if origin=="phase02b_rebuilt"}
    multi = old_rows(folder/"multi.tsv")
    far = old_rows(folder/"far.tsv")
    sen = old_rows(folder/"pfam_sensitivity_ga.tsv")
    index = {(r["protein_id"],r["model"],r["protein_from"],r["protein_to"]) for r in multi if r["passed"]}
    sensitive = [r for r in sen if (r["protein_id"],r["model"],r["protein_from"],r["protein_to"]) not in index]
    family = old_rows(folder/"family.tsv")
    legacy = old_rows(folder/"old_hmm.tsv")
    positive, neg, supplement = [list(load_blast(folder/cohort/"blast.tsv")) for cohort in
                                 ("expanded_positive","v03_negative","supplemental_negative")]
    write(output/"pfam_hits.tsv", (r | {"profile_role":pf_meta[pfam_id(r)]["role"],"search_layer":layer}
             for layer, rows in (("standard_and_GA",multi),("sensitivity_GA",sensitive)) for r in rows),
          [*HMM_FIELDS,"profile_role","search_layer"])
    write(output/"hmm_hits.tsv", (r | {k: family_models[origin,r["model"]][k] for k in
              ("family","origin","phase02b_status","phase02c_status","identity_use")}
              for origin, rows in (("phase02b_rebuilt",family),("phase02_rebuilt",legacy)) for r in rows),
          [*HMM_FIELDS,"family","origin","phase02b_status","phase02c_status","identity_use"])
    write(output/"blastp_hits.tsv", (h | {"cohort":cohort, "sdr_homology_cutoff_passed":homology(h)} | {
             "reference_"+k:metadata[h["query_id"]][k] for k in ("family","species","label","partition")}
             for cohort, rows in (("expanded_reference",positive),("v03_negative",neg),("supplemental_negative",supplement))
             for h in rows),
          [*BLAST_FIELDS,"cohort","sdr_homology_cutoff_passed","reference_family","reference_species","reference_label","reference_partition"])
    return pf_meta,metadata,pref,multi+sensitive,far,family,legacy,positive,neg,supplement


def classify_species(sid):
    folder, output = RUN/sid,OUT/"results"/sid
    output.mkdir(parents=True,exist_ok=True)
    record = json.loads((folder/"search_status.json").read_bytes())
    need(record["status"]=="complete",f"{sid} 的全量搜索未完成")
    need(record["snapshot_sha256"]==sha256(OUT/"config/v03_execution_snapshot.yaml"),f"{sid} 快照与运行记录不一致")
    proteins, relations, qc = read_species(sid)
    coordinates, gff_qc = coord_audit(sid,relations)
    pf_meta,metadata,models,pfam_hits,far,family,legacy,positives,neg,extra_neg = read_search(folder,output)
    for data in (pfam_hits,far,family,legacy,positives,neg,extra_neg):
        need(all(r["protein_id"] in relations for r in data),f"{sid} 命中不在官方目标集")
    search_routes = defaultdict(set)
    for data,label in ((pfam_hits,"pfam"),(far,"far"),(family,"family_hmm"),(legacy,"legacy_hmm")):
        for r in data:
            if label!="pfam" or pf_meta[pfam_id(r)]["role"]!="confounder":
                search_routes[r["protein_id"]].add(f"{label}_{'threshold' if r['passed'] else 'reported'}")
    for h in positives:
        search_routes[h["protein_id"]].add("blast_qualified" if homology(h) else "blast_reported")
    candidate_genes = {relations[p]["gene_id"] for p in search_routes}
    pf_by,fam_by,old_by,pos_by,neg_by,extra_by = [group(h) for h in
                    (pfam_hits+far,family,legacy,positives,neg,extra_neg)]
    hard_meta = {r["panel_id"]:r["protein_name"] for r in table(OUT/"../phase02c/benchmark/hard_negative_panel.tsv")}
    aliases = [r["reference_id"] for r in metadata.values() if r["label"]!="hard_negative"]
    references = [metadata[p] | {"requested_cohort":"retained_v03"} for p in aliases]
    ref_sequences = {pid:seq for name in ("expanded_positive","v03_negative") for pid,seq in fasta(OUT/"config"/f"{name}.fasta")}
    direct, rows = {}, {}
    for pid, r in relations.items():
        if r["gene_id"] not in candidate_genes:
            continue
        seq = proteins[pid].removesuffix("*")
        raw = classify_protein(seq,pf_by[pid],fam_by[pid],pos_by[pid]+neg_by[pid],pf_meta,
                               {m:x["family"] for m,x in models.items()},metadata,RULES)
        raw.update(r)
        raw.update(scope=sid,species=sid,protein_id=pid,integrity=sequence_integrity(seq,r),
                   phylogeny_status="NA",phylogeny_family="NA",phylogeny_support="NA",phylogeny_membership="NA",
                   improved_combined=raw["status"] in ADMITTED,improved_phylogeny=raw["status"] in ADMITTED,
                   v03_family_evidence=raw["family_evidence"],
                   **{k:v for k,v in coordinates[r["gff_transcript_id"]].items() if k not in {"gff_parents","gff_id"}})
        raw["direct_candidate"] = pid in search_routes
        if raw["far_architecture"]:
            search_routes[pid].add("far_pair")
        if raw["direct_candidate"]:
            direct[pid] = raw
        raw["supporting_methods"] = joined(sorted(search_routes.get(pid,set())))
        best = max(pos_by[pid],key=lambda h:(h["bitscore"],-h["evalue"],h["query_id"]),default={})
        raw.update(top_fields(pos_by[pid],"best_sdr",metadata) | top_fields(neg_by[pid],"best_v03_negative",metadata) |
                   top_fields(extra_by[pid],"best_supplemental_negative",metadata) |
                   top_fields(neg_by[pid]+extra_by[pid],"best_non_sdr",metadata))
        raw["best_sdr_reference"] = raw["best_sdr_query_id"]
        raw["best_non_sdr_reference"] = raw["best_non_sdr_query_id"]
        raw["best_sdr_species"] = metadata.get(raw["best_sdr_reference"],{}).get("species","NA")
        peaks = hit_family(pos_by[pid],metadata)
        top_bits = max((h["bitscore"] for h in peaks.values()),default=0)
        raw["near_reference_families"] = joined(f for f,h in peaks.items() if h["bitscore"]>=top_bits-RULES["homology_score_margin"])
        raw["qualified_family_blast_scores"] = joined(f"{f}={h['bitscore']}" for f,h in peaks.items())
        raw["both_boundary_blast_qualified"] = {"SDR108E","SDR115E"} <= peaks.keys()
        raw["boundary_bits_gap"] = round(abs(peaks["SDR108E"]["bitscore"]-peaks["SDR115E"]["bitscore"]),3) if raw["both_boundary_blast_qualified"] else "NA"
        raw["boundary_hmm_reported_both"] = {"SDR108E","SDR115E"} <= {models[h["model"]]["family"] for h in fam_by[pid]}
        raw["hmm_families_reported"] = joined(sorted({models[h["model"]]["family"] for h in fam_by[pid]}))
        raw["hmm_families_passed"] = joined(sorted({models[h["model"]]["family"] for h in fam_by[pid] if h["passed"]}))
        raw["c_calibrated_models"] = joined(sorted({h["model"] for h in fam_by[pid] if h["passed"] and
                                                  models[h["model"]]["phase02c_status"]=="separated_in_development"}))
        raw["hmm_evidence"] = joined(f"{h['model']}:{h['sequence_bits']:.2f}/{h['domain_bits']:.2f}:{'pass' if h['passed'] else 'reported'}"
                                    for h in fam_by[pid]+old_by[pid])
        raw["pfam_evidence"] = joined(f"{h['model']}:{h['protein_from']}-{h['protein_to']}:{h['domain_bits']:.2f}:{'GA' if h['passed'] else 'reported'}"
                                     for h in pf_by[pid] if pfam_id(h) in pf_meta)
        raw["far_evidence"] = joined(f"{h['model']}:{h['protein_from']}-{h['protein_to']}:{h['hmm_coverage']:.3f}:{'GA' if h['passed'] else 'reported'}"
                                     for h in pf_by[pid] if pfam_id(h) in {"PF07993","PF03015"})
        has_pos = (raw["status"] in ADMITTED or raw["core_pfam"]!="NA" or raw["broad_pfam"]!="NA" or
                   raw["accepted_family_hmms"]!="NA" or any(homology(h) for h in pos_by[pid]))
        raw["supplemental_negative_dominant"],raw["supplemental_competitor_domain"],raw["supplemental_negative_clear_review"] = (
             supplement(pf_by[pid],extra_by[pid],pos_by[pid],has_pos,hard_meta))
        raw["model_integrity"],raw["model_flags"],raw["model_warning"] = integrity(seq,raw,pf_by[pid],best,pf_meta)
        raw["catalytic_evidence"] = "classical_sequence_patterns_only" if raw["motif_catalytic"] is True else "not_demonstrated"
        rows[pid] = raw
    tree = apply_phylogeny(ROOT,OUT,sid,direct,{p:proteins[p].removesuffix("*").replace("*","X") for p in direct},
                    {p:pos_by[p]+neg_by[p] for p in direct},references,ref_sequences,RULES)
    for row in rows.values():
        outcome = decision(row)
        row.update(identity_status=outcome["identity_status"] if row["direct_candidate"] else "not_candidate",
                   family_call=outcome["family_call"] if row["direct_candidate"] else "NA",
                   tree_membership_upgrade=outcome["tree_membership_upgrade"])
        row["identity_confidence"] = row["identity_status"]
        row["family_confidence"], potential = family_detail(row,models,metadata)
        row["family_assignment"] = row["family_call"] if row["identity_status"] in ADMITTED else "NA"
        row["hypothesis_family_labels"] = joined(sorted(potential))
        conflicts = []
        if row["competing_pfam"]!="NA":
            conflicts.append("competing_Pfam")
        if row["supplemental_negative_dominant"]:
            conflicts.append("supplemental_negative")
        if len(potential)>1:
            conflicts.append("competing_families")
        if row["phylogeny_status"]=="unresolved_or_conflicting":
            conflicts.append("local_tree_unresolved")
        row["conflicting_methods"] = joined(conflicts)
        row["review_required"] = row["direct_candidate"] and (row["identity_status"]=="ambiguous" or
            row["family_confidence"] not in {"formal_supported","not_admitted"} or row["model_warning"] or bool(conflicts))
        row["review_reason"] = joined([row["reasons"],row["family_confidence"],row["model_flags"],*conflicts])
    by_gene = group(rows.values(),"gene_id")
    loci = list(summarize(direct.values()))
    for row in loci:
        gid = row["gene_id"]
        all_rows = by_gene[gid]
        accepted = [r for r in all_rows if r["identity_status"] in ADMITTED]
        focal = rows[row["representative_protein"]]
        families = {r["family_call"] for r in accepted if present(r["family_call"])}
        family_label = row["family_call"]
        conflicting = len(families)>1 or any(r["family_confidence"]=="competing_family_evidence" for r in accepted)
        cf = ("unresolved_identity" if row["identity_status"]=="ambiguous" else "not_admitted" if not accepted else
             "competing_family_evidence" if conflicting else "family_unassigned" if not present(family_label) else
             "historical_reference_group" if not FORMAL.fullmatch(family_label) else
             "formal_supported" if any(r["family_confidence"]=="formal_supported" and r["family_call"]==family_label for r in accepted) else
             "formal_provisional")
        family_signals = set(x for r in all_rows if r["direct_candidate"] for x in r["hypothesis_family_labels"].split(";"))-{"NA"}
        family_patterns = joined(k for k in sorted({r["hmm_families_reported"] for r in all_rows}) if k!="NA")
        warnings = [r for r in all_rows if r["model_warning"]]
        row.update(**{k:v for k,v in coordinates[focal["gff_gene_id"]].items() if k!="gff_parents"},
                   identity_confidence=row["identity_status"], family_assignment=family_label,family_confidence=cf,
                   candidate_discovery=True, conflicting_assignment=conflicting,
                   supporting_methods=joined(sorted({x for r in all_rows for x in r["supporting_methods"].split(";") if x!="NA"})),
                   conflicting_methods=joined(sorted({x for r in all_rows for x in r["conflicting_methods"].split(";") if x!="NA"})),
                   family_hypotheses=joined(sorted(family_signals)), reported_family_models=family_patterns,
                   model_integrity=focal["model_integrity"], model_flags=focal["model_flags"], any_isoform_model_warning=bool(warnings),
                   model_warning_isoforms=len(warnings), protein_length=focal["protein_length"],
                   all_protein_ids=joined(r["protein_id"] for r in all_rows),protein_isoforms=len(all_rows),
                   hit_isoforms=sum(r["direct_candidate"] for r in all_rows),admitted_isoforms=len(accepted),
                   best_SDR_reference=focal["best_sdr_reference"],best_non_SDR_reference=focal["best_non_sdr_reference"],
                   pfam_evidence=focal["pfam_evidence"],hmm_evidence=focal["hmm_evidence"],far_evidence=focal["far_evidence"],
                   transcript_id=focal["transcript_id"],protein_id=focal["protein_id"],
                   review_required=any(r["review_required"] for r in all_rows),
                   review_reason=joined(sorted({r["review_reason"] for r in all_rows if r["review_required"]})),
                   supplemental_negative_dominant=any(r["supplemental_negative_dominant"] for r in all_rows),
                   supplemental_concordant_review=any(r["supplemental_negative_clear_review"] for r in all_rows),
                   gap_reference_candidate=any(r["core_pfam"]!="NA" and r["positive_query"]=="NA" and
                       r["far_architecture"] is False and r["competing_pfam"]=="NA" and r["identity_status"] in {"ambiguous","probable","high_confidence"}
                       for r in all_rows),
                   boundary_close=any(r["both_boundary_blast_qualified"] and r["boundary_bits_gap"]<=RULES["homology_score_margin"] for r in all_rows),
                   boundary_both_qualified=any(r["both_boundary_blast_qualified"] for r in all_rows),
                   boundary_hmm_both_reported=any(r["boundary_hmm_reported_both"] for r in all_rows))
    need({r["gene_id"] for r in loci}==candidate_genes and len(loci)==len(candidate_genes),f"{sid} 基因座并集对账失败")
    need(all(r["identity_status"] in {"high_confidence","probable","ambiguous","rejected"} and
         r["model_integrity"] in MODEL_LEVELS for r in loci),f"{sid} 非互斥分类状态")
    need(set(direct)==set(search_routes),f"{sid} 候选集合遗漏")
    write(output/"isoform_evidence.tsv", rows.values())
    write(output/"member_evidence.tsv",(r for r in rows.values() if r["direct_candidate"]),list(next(iter(rows.values()))))
    write(output/"final_classification.tsv",loci)
    write(output/"candidate_union.tsv",loci,"species gene_id seqid start end strand protein_ids all_protein_ids protein_isoforms hit_isoforms supporting_methods representative_protein identity_status".split())
    write(output/"far_hits.tsv",(h | {"isoform_paired_architecture":rows[h["protein_id"]]["far_architecture"]}
                  for h in far),[*HMM_FIELDS,"isoform_paired_architecture"])
    write_fasta(output/"candidate_proteins.fasta",((p,proteins[p]) for p in sorted(direct)))
    statuses = dict(Counter(r["identity_status"] for r in loci))
    dump(output/"quality_control.json", qc | gff_qc | dict(candidate_loci=len(loci), candidate_proteins=len(direct),
         candidate_locus_isoforms=len(rows), status_counts=statuses, gff_coordinate_check_passed=True,
         isoform_locus_join_passed=True, candidate_union_verified=True, unique_candidate_loci=True,
         tree_assessments=len(tree), tree_membership_upgrades=sum(r["membership_changed"] for r in tree)))
    print(f"{sid} 分类完成 {len(loci)} 座，{statuses}，局部树 {len(tree)}",flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--species",nargs="+")
    requested = parser.parse_args().species
    snap = read_snapshot()
    need(set(requested or [])<=set(snap["selected_species"]),"分类对象超出已冻结物种")
    for sid in requested or snap["selected_species"]:
        classify_species(sid)
