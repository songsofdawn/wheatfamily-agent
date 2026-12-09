"""逐基因座比较原始全异构体、代表蛋白与历史异构体救援。"""
from collections import Counter, defaultdict
from itertools import combinations
import time

from Bio.Align import PairwiseAligner

from audit import BASE, OUT, ROOT, SPECIES, dump, read_json, tsv, write_tsv
from screening_run import NAMES, SCREEN, RULES
from review import STATUS_RANK, summarize
from validate_genomes import fasta_records
from inputs import catalog, pfam


COMPARISON = OUT / "comparison"
ADMITTED = {"high_confidence", "probable"}
ABSENT = "not_candidate"
RANK = {ABSENT: -1} | STATUS_RANK
EVIDENCE = """protein_id transcript_id identity_status family_call family_confidence model_integrity model_flags
    best_sdr_query_id best_sdr_pident best_sdr_query_coverage best_sdr_target_coverage best_sdr_bitscore
    best_v03_negative_query_id best_v03_negative_bitscore best_supplemental_negative_query_id
    best_supplemental_negative_bitscore competing_pfam pfam_evidence hmm_evidence far_evidence far_architecture
    phylogeny_status phylogeny_support tree_membership_upgrade qualified_family_blast_scores
    supplemental_negative_dominant v03_family_evidence reasons""".split()
GENE_FIELDS = """species gene_id representative_protein representative_transcript selection_rule representative_status
    protein_isoforms a_status a_family a_protein b_status b_family b_protein projected_b_status projected_b_family
    c_status c_family c_protein candidate_comparison membership_comparison nonrepresentative_direct_ids
    nonrepresentative_admitted_ids c_added_isoforms c_rescued_admitted b_status_gain_via_rescue
    a_isoform_family_conflict c_isoform_family_conflict a_b_family_changed a_c_family_changed
    historical_conflicting_assignment b_conflicting_assignment c_conflicting_assignment""".split()


def by_key(path, key):
    return {row[key]: row for row in tsv(path)}


def group(rows, key):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row[key]].append(row)
    return grouped


def values(items):
    return ";".join(sorted(set(items)))


def status(row):
    return row.get("identity_status", ABSENT)


def family(row):
    return row.get("family_call", "NA")


def is_true(row, key):
    return row.get(key) == "True"


def admitted_families(rows):
    return {family(r) for r in rows if status(r) in ADMITTED and family(r) != "NA"}


def pair_state(a, b, predicate):
    if predicate(a):
        return "both" if predicate(b) else "all_isoforms_only"
    return "representative_only" if predicate(b) else "neither"


def domains(folder, meta):
    result = defaultdict(list)
    for row in tsv(folder / "pfam_hits.tsv"):
        if not is_true(row, "passed"):
            continue
        accession = row["model"].split(".")[0]
        coverage = float(row["hmm_coverage"])
        role = meta[accession]["role"]
        tier = ("core_at_v03_coverage" if coverage >= RULES["core_hmm_coverage"] else "core_below_v03_coverage"
                ) if role == "core" else role
        result[row["protein_id"]].append((int(row["protein_from"]), int(row["protein_to"]), accession, tier, coverage))
    for row in tsv(folder / "far_hits.tsv"):
        if is_true(row, "passed"):
            result[row["protein_id"]].append((int(row["protein_from"]), int(row["protein_to"]), row["model"].split(".")[0],
                                               "far", float(row["hmm_coverage"])))
    return result


def architecture(records):
    return tuple(f"{model}:{tier}" for _, _, model, tier, _ in sorted(set(records)))


def full_core(records):
    return any(tier == "core_at_v03_coverage" for _, _, _, tier, _ in records)


def describe_domains(records):
    return ";".join(f"{model}:{start}-{end}:{coverage:.4f}:{tier}"
                    for start, end, model, tier, coverage in sorted(set(records)))


def alignment(first, second):
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1)
    aligned = next(iter(aligner.align(first, second)))
    counts = aligned.counts()
    return dict(aligned_length=aligned.length, identical_residues=counts.identities, mismatches=counts.mismatches,
                gap_columns=counts.gaps, alignment_identity=round(counts.identities/aligned.length, 6),
                alignment_coordinates=";".join(",".join(map(str, row)) for row in aligned.coordinates))


def evidence(row, prefix):
    return {prefix + k: row.get(k, "NA") for k in EVIDENCE}


def rescue_reasons(rep, alternative, rep_domains, alternative_domains):
    reasons = []
    if status(rep) == ABSENT:
        reasons.append("representative_no_candidate")
    if RANK[status(alternative)] > RANK[status(rep)]:
        reasons.append("stronger_v03_identity")
    if family(rep) != family(alternative) and family(alternative) != "NA":
        reasons.append("alternative_family_evidence")
    if full_core(alternative_domains) and not full_core(rep_domains):
        reasons.append("alternative_core_at_v03_coverage")
    if is_true(alternative, "far_architecture") and not is_true(rep, "far_architecture"):
        reasons.append("alternative_far_pair")
    if architecture(rep_domains) != architecture(alternative_domains):
        reasons.append("GA_domain_architecture_changed")
    return ";".join(reasons)


def review_case(alternative, architecture_changed):
    if status(alternative) == "rejected":
        return "rejected_by_v03"
    if status(alternative) not in ADMITTED:
        return "unresolved_v03_evidence"
    if (alternative["conflicting_methods"] != "NA" or is_true(alternative, "model_warning")
            or architecture_changed):
        return "admitted_with_review_flags"
    return "admitted_by_v03"


def iter_species(sid, reps, meta):
    folder = SCREEN / NAMES[sid]
    a_dir, b_dir, p_dir = (folder / sub for sub in ("strategy_a_replay", "strategy_b", "historical_projection"))
    a, b, proj = [by_key(p / "final_classification.tsv", "gene_id") for p in (a_dir, b_dir, p_dir)]
    a_iso = group(tsv(a_dir / "isoform_evidence.tsv"), "gene_id")
    b_iso = by_key(b_dir / "isoform_evidence.tsv", "gene_id")
    a_domains, b_domains = (domains(p, meta) for p in (a_dir, b_dir))
    c_inputs = []
    by_gene = defaultdict(set)
    for row in tsv(OUT / "inventory/gene_transcript_mapping.tsv"):
        if row["species"] == sid and row["mapping_status"] == "mapped":
            by_gene[row["gene_id"]].add(row["protein_id"])
    all_candidate_ids = {p for gid in a.keys() | b.keys() for p in by_gene[gid]}
    sequences = {h[0]: seq.removesuffix(b"*").decode() for h, seq in fasta_records(ROOT / catalog()[sid]["files"]["protein"])
                 if h[0] in all_candidate_ids}
    c_sources, rescues, discordance, family_conflicts, queue = {}, [], [], [], []
    for gid in sorted(a.keys() | b.keys()):
        rep_pid = reps[gid]["protein_id"]
        rep = b_iso.get(gid, {})
        others = [r for r in a_iso[gid] if r["protein_id"] != rep_pid and is_true(r, "direct_candidate")]
        selected = [rep] if is_true(rep, "direct_candidate") else []
        # 保留 B 的独立代表蛋白判定，与已经按原规则重放的历史非代表候选合并。
        selected.extend(others)
        c_inputs.extend(selected)
        c_sources[gid] = selected
        rep_domains = b_domains[rep_pid]
        other_admitted = [r for r in others if status(r) in ADMITTED]
        review_locus = (gid in a and gid not in b) or (status(a.get(gid, {})) in ADMITTED and status(rep) not in ADMITTED)
        if review_locus:
            lead = max(others, key=lambda r: (RANK[status(r)], full_core(a_domains[r["protein_id"]]),
                                             is_true(r, "far_architecture"), r["protein_id"]), default={})
            queue.append(dict(species=sid, gene_id=gid, representative_protein=rep_pid, a_status=status(a[gid]),
                 b_status=status(rep), projected_b_status=status(proj.get(gid, {})), a_family=family(a[gid]),
                 any_alternative_full_core=any(full_core(a_domains[r["protein_id"]]) for r in others),
                 any_alternative_far_pair=any(is_true(r, "far_architecture") for r in others),
                 priority="high" if other_admitted else "ambiguous_or_rejected",
                 direct_alternative_proteins=values(r["protein_id"] for r in others),
                 admitted_alternative_proteins=values(r["protein_id"] for r in other_admitted),
                 evidence_review=review_case(lead, architecture(rep_domains) != architecture(a_domains[lead["protein_id"]]))
                                 if lead else "historical_representative_only",
                 human_review="pending", **evidence(lead, "lead_")))
        for row in others:
            pid = row["protein_id"]
            alt_domains = a_domains[pid]
            reasons = rescue_reasons(rep, row, rep_domains, alt_domains)
            if not reasons and not review_locus:
                continue
            changed = architecture(rep_domains) != architecture(alt_domains)
            coords = alignment(sequences[rep_pid], sequences[pid]) if rep_pid else {}
            data = dict(species=sid, gene_id=gid, representative_protein=rep_pid,
                        representative_status=status(rep), alternative_protein=pid, alternative_status=status(row),
                        reason=reasons, representative_domains=describe_domains(rep_domains),
                        alternative_domains=describe_domains(alt_domains),
                        alternative_v03_full_core=full_core(alt_domains), alternative_far_pair=is_true(row, "far_architecture"),
                        architecture_changed=changed, evidence_review=review_case(row, changed),
                        **evidence(rep, "rep_"), **evidence(row, "alt_"), **coords)
            rescues.append(data)
        historical = a_iso[gid]
        rep_a = next((r for r in historical if r["protein_id"] == rep_pid), {})
        for row in historical:
            pid = row["protein_id"]
            if pid == rep_pid:
                continue
            # 在同一历史搜索范围比较，避免把数据库大小效应记为异构体结构差异。
            pa, pb = a_domains[rep_pid], a_domains[pid]
            if (status(rep_a) != status(row) or family(rep_a) != family(row) or
                    architecture(pa) != architecture(pb) or rep_a.get("model_integrity") != row["model_integrity"]):
                discordance.append(dict(species=sid, gene_id=gid, representative_protein=rep_pid, other_protein=pid,
                     representative_status=status(rep_a), other_status=status(row), representative_family=family(rep_a),
                     other_family=family(row), representative_model=rep_a.get("model_integrity", "NA"),
                     other_model=row["model_integrity"], representative_domains=describe_domains(pa),
                     other_domains=describe_domains(pb), representative_far=is_true(rep_a, "far_architecture"),
                     other_far=is_true(row, "far_architecture")))
        # 每个冲突族对保留支持最强的一条蛋白，供逐座查验。
        for label, members in (("A", historical), ("C", selected)):
            families = admitted_families(members)
            for first, second in combinations(sorted(families), 2):
                leads = [max((r for r in members if status(r) in ADMITTED and family(r) == f),
                             key=lambda r: (RANK[status(r)], r["protein_id"])) for f in (first, second)]
                left, right = leads
                lp, rp = left["protein_id"], right["protein_id"]
                domain_map = lambda pid: b_domains if label == "C" and pid == rep_pid else a_domains
                family_conflicts.append(dict(species=sid, gene_id=gid, strategy=label,
                     left_domains=describe_domains(domain_map(lp)[lp]), right_domains=describe_domains(domain_map(rp)[rp]),
                     **evidence(left, "left_"), **evidence(right, "right_"), **alignment(sequences[lp], sequences[rp])))
    c = {r["gene_id"]: r for r in summarize(c_inputs)}
    loci = []
    for gid, rep in sorted(reps.items()):
        ar, br, pr, cr = (table.get(gid, {}) for table in (a, b, proj, c))
        nonrep = [r for r in c_sources.get(gid, ()) if r["protein_id"] != rep["protein_id"]]
        admissions = [r for r in nonrep if status(r) in ADMITTED]
        a_conflict = len(admitted_families(a_iso.get(gid, ()))) > 1
        c_conflict = len(admitted_families(c_sources.get(gid, ()))) > 1
        c_competing = c_conflict or any(r["family_confidence"] == "competing_family_evidence"
                                        for r in c_sources.get(gid, ()) if status(r) in ADMITTED)
        loci.append(dict(species=sid, gene_id=gid, representative_protein=rep["protein_id"],
                representative_transcript=rep["transcript_id"], selection_rule=rep["selection_rule"],
                representative_status=rep["representative_status"], protein_isoforms=len(by_gene[gid]),
                a_status=status(ar), a_family=family(ar), a_protein=ar.get("protein_id", ""),
                b_status=status(br), b_family=family(br), b_protein=br.get("protein_id", ""),
                projected_b_status=status(pr), projected_b_family=family(pr),
                c_status=status(cr), c_family=family(cr), c_protein=cr.get("representative_protein", ""),
                candidate_comparison=pair_state(ar, br, lambda r: bool(r)),
                membership_comparison=pair_state(ar, br, lambda r: status(r) in ADMITTED),
                nonrepresentative_direct_ids=values(r["protein_id"] for r in nonrep),
                nonrepresentative_admitted_ids=values(r["protein_id"] for r in admissions),
                c_added_isoforms=len(nonrep), c_rescued_admitted=bool(admissions) and status(br) not in ADMITTED,
                b_status_gain_via_rescue=RANK[status(cr)] > RANK[status(br)], a_isoform_family_conflict=a_conflict,
                c_isoform_family_conflict=c_conflict,
                a_b_family_changed=status(ar) in ADMITTED and status(br) in ADMITTED and family(ar) != family(br),
                a_c_family_changed=status(ar) in ADMITTED and status(cr) in ADMITTED and family(ar) != family(cr),
                historical_conflicting_assignment=is_true(ar, "conflicting_assignment"),
                b_conflicting_assignment=is_true(br, "conflicting_assignment"),
                c_conflicting_assignment=c_competing))
    write_tsv(folder / "strategy_c_members.tsv", list(c_inputs[0]), c_inputs)
    write_tsv(folder / "strategy_c_loci.tsv", list(next(iter(c.values()))), c.values())
    return loci, rescues, discordance, family_conflicts, queue


def summarize_strategy(sid, loci, queue):
    a_search = read_json(BASE / "runs" / sid / "search_status.json")
    b_search = read_json(SCREEN / NAMES[sid] / "strategy_b_search/search_status.json")
    dedup = by_key(OUT / "inventory/dedup_summary.tsv", "species")[sid]
    a_count = a_search["target_proteins"]
    b_count = b_search["target_proteins"]
    a_candidates = sum(r["a_status"] != ABSENT for r in loci)
    a_admitted = sum(r["a_status"] in ADMITTED for r in loci)
    assigned = [r for r in loci if r["a_status"] in ADMITTED and r["a_family"] != "NA"]
    for strategy in ("a", "b", "c"):
        states = Counter(r[f"{strategy}_status"] for r in loci)
        cand_overlap = sum(r["a_status"] != ABSENT and r[f"{strategy}_status"] != ABSENT for r in loci)
        admit_overlap = sum(r["a_status"] in ADMITTED and r[f"{strategy}_status"] in ADMITTED for r in loci)
        family_same = sum(r[f"{strategy}_family"] == r["a_family"] and r[f"{strategy}_status"] in ADMITTED for r in assigned)
        yield dict(species=sid, strategy=strategy.upper(), input_protein_ids=a_count if strategy == "a" else b_count,
                   searched_proteins=a_count if strategy == "a" else b_count, search_timing_scope="historical" if strategy == "a" else
                   "this_run" if strategy == "b" else "same_search_as_B_plus_historical_evidence",
                   historical_target_proteins_reused=a_count if strategy in {"a","c"} else 0,
                   new_search_proteins=b_count if strategy == "b" else 0,
                   historical_search_seconds=a_search["elapsed_seconds"] if strategy in {"a","c"} else "NA",
                   this_run_search_seconds=b_search["elapsed_seconds"] if strategy == "b" else "NA",
                   sampled_peak_tree_rss_bytes=b_search["sampled_peak_tree_rss_bytes"] if strategy == "b" else "NA",
                   candidate_loci=sum(n for k, n in states.items() if k != ABSENT),
                   **{k: states[k] for k in STATUS_RANK}, noncandidate_loci=states[ABSENT],
                   a_candidates_covered=cand_overlap, a_candidate_coverage=round(cand_overlap / a_candidates, 8),
                   a_admitted_covered=admit_overlap, a_admitted_coverage=round(admit_overlap / a_admitted, 8),
                   a_admitted_not_recaptured=a_admitted - admit_overlap,
                   exact_family_matches_among_a_assigned=family_same, a_assigned_denominator=len(assigned),
                   shared_admitted_both_assigned=sum(r[f"{strategy}_family"] != "NA" and
                                                    r[f"{strategy}_status"] in ADMITTED for r in assigned),
                   family_conflict_loci=sum(r[f"{strategy}_isoform_family_conflict"] for r in loci) if strategy != "b" else 0,
                   competing_assignment_loci=sum(r[{"a":"historical_conflicting_assignment","b":"b_conflicting_assignment",
                                                    "c":"c_conflicting_assignment"}[strategy]] for r in loci),
                   nonrepresentative_only_detected=sum(r["candidate_comparison"] == "all_isoforms_only" and
                       bool(r["nonrepresentative_direct_ids"]) and r[f"{strategy}_status"] != ABSENT for r in loci),
                   rescued_admitted_loci=sum(r["c_rescued_admitted"] for r in loci) if strategy == "c" else 0,
                   a_only_candidates=sum(r["candidate_comparison"] == "all_isoforms_only" for r in loci),
                   b_only_candidates=sum(r["candidate_comparison"] == "representative_only" for r in loci),
                   raw_to_unique_sequence_reduction=int(dedup["redundant_proteins"]),
                   a_to_b_sequence_reduction=a_count-b_count,
                   representative_dedup_reduction=b_count-int(dedup["representative_unique_sequences"]),
                   reviewed_missing_candidate_loci=sum(r["b_status"] == ABSENT for r in queue),
                   reviewed_admitted_loss_with_v03_core=sum(r["a_status"] in ADMITTED and r["any_alternative_full_core"] for r in queue))


def main():
    clock = time.perf_counter()
    reps = group(tsv(OUT / "representative/representative_transcripts.tsv"), "species")
    meta = pfam()
    outputs = defaultdict(list)
    summary_rows = []
    durations = {}
    for sid in SPECIES:
        started = time.perf_counter()
        loci, rescue, discordance, conflicts, queue = iter_species(sid, {r["gene_id"]: r for r in reps[sid]}, meta)
        outputs["gene_level_strategy_comparison"].extend(loci)
        outputs["representative_only_candidates"].extend(r for r in loci if r["candidate_comparison"] == "representative_only")
        outputs["isoform_only_candidates"].extend(r for r in loci if r["candidate_comparison"] == "all_isoforms_only")
        outputs["isoform_rescue_candidates"].extend(rescue)
        outputs["isoform_discordance"].extend(discordance)
        outputs["family_assignment_discordance"].extend(conflicts)
        outputs["manual_review_queue"].extend(queue)
        summary_rows.extend(summarize_strategy(sid, loci, queue))
        durations[sid] = round(time.perf_counter()-started, 3)
        print(f"{sid} 对照完成，{len(loci):,} 座，复核队列 {len(queue)} 座", flush=True)
    for name, rows in outputs.items():
        fields = list(dict.fromkeys(k for row in rows for k in row))
        write_tsv(COMPARISON / f"{name}.tsv", fields or GENE_FIELDS, rows)
    write_tsv(COMPARISON / "strategy_summary.tsv", list(summary_rows[0]), summary_rows)
    dump(COMPARISON / "comparison_receipt.json", dict(seconds=round(time.perf_counter()-clock, 3),
         by_species_seconds=durations, scope="integration and per-locus review, no new sequence searches"))


if __name__ == "__main__":
    main()
