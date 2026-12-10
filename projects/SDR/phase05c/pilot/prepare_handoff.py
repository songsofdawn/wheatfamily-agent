"""输出复制簇、可比较谱系槽和按实际先导更新的配对资格。"""

from collections import Counter, defaultdict, deque

from pilot_common import *


def components(edges):
    graph = defaultdict(set)
    for a,b in edges:
        graph[a].add(b)
        graph[b].add(a)
    unseen = set(graph)
    while unseen:
        queue = deque([min(unseen)])
        group = set()
        while queue:
            item = queue.popleft()
            if item in unseen:
                unseen.remove(item)
                group.add(item)
                queue.extend(sorted(graph[item]&unseen))
        yield sorted(group)


def duplication(registry):
    evidence = [r for r in get("pair_source_evidence") if r["source_table"]=="duplication_candidates.tsv"]
    lookup = {r["pair_key"]:r for r in registry}
    groups = defaultdict(list)
    output = []
    for r in evidence:
        p = lookup[r["pair_key"]]
        fields = ("pair_id","family","stable_locus_a","stable_locus_b","assembly_version_a","assembly_version_b",
                  "subgenome_a","subgenome_b","orthology_04D_strict","Ta_ABD_04D_strict")
        row = r | {k:p[k] for k in fields}
        row.update(event_interpretation="candidate_relationship_event_count_unresolved")
        if row["relationship"] in ("tandem_paralog_candidate","proximal_paralog_candidate"):
            groups[row["version"],row["cohort"],row["family"],row["species_a"],row["chromosome_a"]].append(row)
        else:
            row["cluster_id"] = "NA_release_segmental_edge"
        output.append(row)
    clusters = []
    for (version,cohort,family,species,chrom),items in sorted(groups.items()):
        for i,group in enumerate(components((r["stable_locus_a"],r["stable_locus_b"]) for r in items),1):
            members = set(group)
            chosen = [r for r in items if {r["stable_locus_a"],r["stable_locus_b"]}<=members]
            identifier = f"{version}_{cohort}_{family}_{species}_{chrom}_{i:03d}"
            for r in chosen:
                r.update(cluster_id=identifier)
            clusters.append(dict(cluster_id=identifier,version=version,cohort=cohort,family=family,species=species,
                chromosome=chrom,assembly_version=chosen[0]["assembly_version_a"],members=pack(group),
                member_n=len(group),physical_candidate_edges=len({r["pair_key"] for r in chosen}),
                tandem_edges=sum(r["relationship"]=="tandem_paralog_candidate" for r in chosen),
                proximal_edges=sum(r["relationship"]=="proximal_paralog_candidate" for r in chosen),
                pair_ids=pack(r["pair_id"] for r in chosen),event_count=NA,
                interpretation="connected_local_candidate_cluster"))
    table("duplication_candidate_registry",output)
    table("duplication_cluster_evidence",clusters)


def classify_slot(r,alternate):
    status,genomic = r["projection_status"],r["genomic_status"]
    if r["strict_retained_loci"]!=NA:
        return "detected_in_strict"
    if r["retained_loci"]!=NA:
        return "detected_in_provisional"
    if alternate or genomic=="annotation_gap_candidate":
        return "annotation_gap_candidate"
    if status=="search_interval" and genomic=="no_local_homology_detected_possible_loss":
        return "informative_window_no_detection"
    if status in ("multiple_equivalent_intervals","annotated_homolog_review") or genomic=="annotated_model_review":
        return "multicopy_or_model_review"
    if status=="source_unplaced":
        return "not_applicable_to_chromosome_projection"
    return "unresolved"


def slot_evidence():
    members = unique(rows(SENS/"cohort_membership.tsv"),lambda r:short(r))
    old_projections = PRE/"copy_slot_audit.tsv"
    region_context = {}
    for path in (ANN/"original_projections.tsv",ANN/"other_projections_into_same_windows.tsv"):
        for r in rows(path):
            region_context[r["window_id"]] = r["region"]
    region_status = {r["region"]:r["reviewed_state"] for r in rows(ANN/"region_decisions.tsv")}
    alternate = defaultdict(list)
    for r in rows(EVIDENCE_04E/"candidate_transcript_evidence.tsv"):
        alternate[r["region"]].append((r["model_id"],r["evidence_level"]))
    group_map = defaultdict(list)
    for r in get("group_membership_evidence"):
        if r["version"]=="04D" and r["group_type"]=="orthology":
            group_map[r[KEY],r["cohort"]].append(r["group_id"])
    relationships = defaultdict(set)
    for r in rows(SENS/"orthogroup_lineage_slots.tsv"):
        if r["group_slot_state"].startswith("observed"):
            relationships[r["group_id"],r["lineage"]].add(r["members"])
    result = []
    for i,r in enumerate(rows(old_projections),2):
        a = members.get(r["source_gene"])
        if not a or a["SDR_family"] not in FAMILIES or r["family"]!=a["SDR_family"]:
            continue
        region = region_context.get(r["window_id"],NA)
        alt = pack(f"{model}:{grade}" for model,grade in alternate.get(region,()))
        state = classify_slot(r,alt!=NA)
        gs = group_map[a[KEY],"strict"]
        gp = group_map[a[KEY],"provisional"]
        d_candidates = pack(value for g in gs+gp for value in relationships[g,r["target_lineage"]])
        result.append(r | dict(record_type="04A_projection_with_overlays",source_line=i,source_path=rel(old_projections),
            stable_locus_key=a[KEY],assembly_version=a["assembly_version"],slot_state=state,
            candidate_informative_slot=state in ("detected_in_strict","detected_in_provisional","informative_window_no_detection"),
            group_04D_S=pack(gs),group_04D_P=pack(gp),retained_04D_group_members=d_candidates,
            region_04D=region,region_04D_status=region_status.get(region,NA),alt_model_04E=alt,
            formal_retention_denominator="pending_projection_dedup_and_group_qc"))
    path = EVIDENCE_04E/"SDR117E_Independent_Locus_Models.tsv"
    for line,r in enumerate(rows(path),2):
        result.append(dict(r,record_type="04E_independent_locus_projection",source_line=line,source_path=rel(path),
                           family="SDR117E",slot_state="independent_assembly_detected_candidate",
                           formal_retention_denominator="separate_version_overlay"))
    context = EVIDENCE_04E/"SDR117E_Local_Synteny.tsv"
    focus_keys = {short(r) for r in members.values() if r["gene_id"] in FOCAL}
    rows_context = [r | dict(source_path=rel(context),source_line=i) for i,r in enumerate(rows(context),2)
                    if r["source"] in focus_keys and r["target"] in focus_keys]
    table("focal_local_synteny_anchors",rows_context)
    table("copy_slot_evidence",result)
    table("copy_slot_state_summary",[dict(record_type=typ,state=state,n=n)
        for (typ,state),n in sorted(Counter((r["record_type"],r["slot_state"]) for r in result).items())])


def update_eligibility(registry):
    qc = {r["pair_id"]:r for r in get("codon_alignment_qc") if r["scenario"]=="E"}
    rates = {r["pair_id"]:r for r in get("pairwise_rates") if r["scenario"]=="E" and r["method"]=="CODEML_F3x4"}
    result = []
    for r in registry:
        k = r["pair_id"]
        a,b = qc.get(k,{}),rates.get(k,{})
        r.update(pair_codon_qc=a.get("pair_codon_qc","not_run"),rate_qc=b.get("scientific_rate_qc","not_run"),
                 rate_flags=b.get("rate_flags",NA))
        result.append({f:r[f] for f in ("pair_id","pair_key","layer","relationship_04D","strict_04D","tree_27_flag",
                       "both_models_qc","in_pilot","pair_eligibility","pair_codon_qc","rate_qc","rate_flags",
                       "E_tree_closer_supported_competitors")})
    table("normalized_pair_registry",registry)
    table("pair_eligibility",result)


def main():
    registry = get("normalized_pair_registry")
    duplication(registry)
    slot_evidence()
    update_eligibility(registry)


if __name__=="__main__":
    main()
