"""按候选同源组汇总结构，连接 04D 主配对、04A 历史敏感性和投影证据。"""

from collections import Counter, defaultdict
from itertools import combinations

from analyze_cohorts import architecture, evidence_models, has_value, is_true, load, model_key, packed
from compute_structure import EXPANSION, FAMILIES, KEY, NA, OUT, ROOT, rel, rows, table, unique

SDR = OUT.parent.parent
D = SDR / "phase04d/01_methods/replayed"
A = SDR / "phase04/04A"
GROUPS = "orthology_group_members.tsv"
PAIRS = "pairwise_evolutionary_evidence.tsv"
SUPPORTED = {"collinear_orthology_candidate", "homeolog_phase03a_supported", "homeolog_collinear_candidate"}
LINEAGES = ("TaA","TaB","TaD","TdA","TdB","TdicA","TdicB","Tu","Aet","Hv","Sc")


def edge_key(row):
    return row["family"], row["cohort"], *sorted((row["gene_a"],row["gene_b"]))


def cohort_groups(source, eligible):
    groups = defaultdict(list)
    for r in rows(source / GROUPS):
        name = r["family"], r["cohort"]
        unit = f"{r['species']}|{r['gene_id']}"
        if name in eligible and unit in eligible[name]:
            groups[*name,r["group_id"]].append(r | dict(unit=unit))
    for family, cohort in eligible:
        items = [r["unit"] for (f,c,_), members in groups.items() if (f,c)==(family,cohort) for r in members]
        assert len(items) == len(set(items)) and set(items) == eligible[family,cohort], (source,family,cohort)
    return groups


def reconcile(groups_d, groups_a):
    by_unit = defaultdict(list)
    for key, group in groups_a.items():
        for member in group:
            by_unit[*key[:2],member["unit"]].append(key)
    for (family, cohort, group_id), members in sorted(groups_d.items()):
        key = family, cohort, group_id
        units = {r["unit"] for r in members}
        alternatives = {a for unit in units for a in by_unit[family,cohort,unit]}
        for alternative in sorted(alternatives):
            other = {r["unit"] for r in groups_a[alternative]}
            yield dict(family=family, cohort=cohort, version_a="04D", group_a=key[-1],
                       version_b="04A", group_b=alternative[-1], a_n=len(units), b_n=len(other),
                       shared_n=len(units & other), same_set=units==other,
                       a_members=packed(sorted(units)), b_members=packed(sorted(other)),
                       a_only=packed(sorted(units-other)), b_only=packed(sorted(other-units)),
                       source_a=rel(D/GROUPS), source_b=rel(A/GROUPS))


def summarize(groups, other, pairs, keys, e_models, coordinates, projections, overlays):
    comparisons, lineage_records, evidence_rows = [], [], []
    for (family, cohort, group_id), members in sorted(groups.items()):
        fixed = dict(family=family, cohort=cohort, group_id=group_id)
        units = sorted(m["unit"] for m in members)
        by_lineage = defaultdict(list)
        for member in members:
            by_lineage[member["lineage"]].append(member["unit"])
        edges, linked, reviewed = [], [], []
        for u,v in combinations(units, 2):
            e_key = family, cohort, u, v
            if e_key not in pairs:
                continue
            d = pairs[e_key]
            a = other.get(e_key, {})
            edges.append(d)
            if d["relationship"] in SUPPORTED and d["bilateral_support"] == "True":
                linked.append(d)
            else:
                reviewed.append(d)
            evidence_rows.append(fixed | d | dict(
                stable_locus_a=keys[d["gene_a"]], stable_locus_b=keys[d["gene_b"]],
                relation_04A=a.get("relationship", NA), tree_status_04A=a.get("tree_status", NA),
                source_04D=rel(D/PAIRS), source_04A=rel(A/PAIRS)))
        arr = [e_models[keys[u]] for u in units]
        valid = [(unit, m, d) for unit, (m,d) in zip(units,arr,strict=True) if is_true(m.get("structure_eligible"))]
        primary = ("singleton" if len(units)==1 else
                   "one_to_one_candidate" if len(units)==2 and len(linked)==1 else
                   "same_lineage_multicopy" if max(map(len,by_lineage.values()))>1 else
                   "multi_member_candidate" if len(units)>2 else "relationship_unclear")
        arch = [architecture(d) for _,d in arr if architecture(d)!=NA]
        homologous = [coordinates[keys[u]] for u in units if keys[u] in coordinates]
        common = set.intersection(*homologous) if len(homologous) >= 2 else set()
        union = set.union(*homologous) if homologous else set()
        row = fixed | dict(members=packed(units), member_count=len(units), lineage_count=len(by_lineage),
                           group_class=primary, same_lineage_multicopy=max(map(len,by_lineage.values()))>1,
                           unresolved_relationship=len(units)>1 and (not linked or bool(reviewed)),
                           documented_edges=len(edges), bilateral_candidate_edges=len(linked), other_evidence_edges=len(reviewed),
                           structure_n=len(valid), architecture_n=len(arch),
                           architectures=packed(sorted(set(arch))), architecture_agree=len(set(arch))==1 if len(arch)>=2 else NA,
                           homologous_motif_mapped_n=len(homologous), homologous_motif_shared=packed(sorted(common)),
                           homologous_motif_variable=packed(sorted(union-common)) if len(homologous)>=2 else NA,
                           motif_mapping_status="two_or_more_exact_E_as_T" if len(homologous)>=2 else "fewer_than_two",
                           all_members_motif_mapped=len(homologous)==len(units),
                           ta_ABD_present=all(by_lineage.get(x) for x in ("TaA","TaB","TaD")),
                           td_AB_present=all(by_lineage.get(x) for x in ("TdA","TdB")),
                           tdic_AB_present=all(by_lineage.get(x) for x in ("TdicA","TdicB")),
                           source_groups=rel(D/GROUPS), source_pairs=rel(D/PAIRS))
        for field in ("exon_count","cds_nt","protein_aa"):
            numbers = [int(m[field]) for _,m,_ in valid if has_value(m.get(field))]
            row[f"{field}_range"] = max(numbers)-min(numbers) if len(numbers)>=2 else NA
            row[f"{field}_n"] = len(numbers)
        comparisons.append(row)
        for lineage in LINEAGES:
            present = by_lineage.get(lineage, [])
            proj = [p for unit in units for p in projections.get((family,unit,lineage), ())]
            supported = [e for e in linked if e["gene_a"] in present or e["gene_b"] in present]
            status = ("observed_multicopy" if len(present)>1 else "observed_candidate" if present
                      else "absent_from_group_with_projection" if proj else "absent_from_group_no_projection")
            lineage_records.append(fixed | dict(lineage=lineage, group_slot_state=status, members=packed(present),
                structure=packed(f"{u}:{m.get('exon_count',NA)}:{m.get('cds_nt',NA)}:{m.get('protein_aa',NA)}"
                                 for u,m,_ in valid if u in present),
                candidate_evidence=packed(sorted({e["relationship"] for e in supported})),
                projected_states=packed(sorted({p["projection_status"]+"/"+(p["genomic_status"] or NA) for p in proj})),
                projected_windows=packed(sorted({p["window_id"] for p in proj})),
                phase04d_region_overlay=packed(sorted({overlays[p["window_id"]] for p in proj if p["window_id"] in overlays})),
                projected_retained=packed(sorted({p["retained_loci"] for p in proj})),
                source_projection=rel(A/"copy_slot_audit.tsv")))
    return comparisons,lineage_records,evidence_rows


def main():
    loci = load("locus_features")
    members = load("cohort_membership")
    model_rows = unique(load("isoform_features"), model_key)
    e_models = evidence_models(loci, model_rows, unique(load("motif_domain_evidence"),model_key))
    eligibility = unique(load("analysis_eligibility"),lambda r:r[KEY])
    index = unique(loci,lambda r:f"{r['species_id']}|{r['gene_id']}")
    keys = {k:r[KEY] for k,r in index.items()}
    eligible = defaultdict(set)
    for r in members:
        unit = f"{r['species_id']}|{r['gene_id']}"
        eligible[r["SDR_family"], "provisional"].add(unit)
        if is_true(r["in_S"]):
            eligible[r["SDR_family"], "strict"].add(unit)
    groups_d, groups_a = (cohort_groups(path,eligible) for path in (D,A))
    pair_indexes = [unique((r for r in rows(path / PAIRS) if (r["family"],r["cohort"]) in eligible),edge_key)
                    for path in (D,A)]
    reconciliation = list(reconcile(groups_d,groups_a))
    p_by_unit = {m["unit"]:(key, group) for key,group in groups_d.items() if key[1]=="provisional" for m in group}
    for (family,cohort,group_id), group in groups_d.items():
        if cohort!="strict":
            continue
        units = {r["unit"] for r in group}
        related = {p_by_unit[u][0]:p_by_unit[u][1] for u in units}
        for key, alt in sorted(related.items()):
            other = {r["unit"] for r in alt}
            reconciliation.append(dict(family=family, cohort="strict_vs_provisional", version_a="04D_strict",
                group_a=group_id, version_b="04D_provisional", group_b=key[-1], a_n=len(units), b_n=len(other),
                shared_n=len(units&other), same_set=units==other, a_members=packed(sorted(units)), b_members=packed(sorted(other)),
                a_only=packed(sorted(units-other)), b_only=packed(sorted(other-units)), source_a=rel(D/GROUPS), source_b=rel(D/GROUPS)))
    table("orthology_group_reconciliation",reconciliation)
    projections = defaultdict(list)
    for r in rows(A / "copy_slot_audit.tsv"):
        if r["family"] in FAMILIES:
            projections[r["family"],r["source_gene"],r["target_lineage"]].append(r)
    annotation = D.parents[1]/"02_annotation"
    decisions = {r["region"]:r["reviewed_state"] for r in rows(annotation/"region_decisions.tsv")}
    overlays = {r["window_id"]:f"{r['region']}:{decisions[r['region']]}" for r in rows(annotation/"original_projections.tsv")}
    coordinates = {r[KEY]:set() for r in loci if r.get("evidence_transcript_id")==r.get("tree_transcript_id")
                   and r.get("evidence_sequence_sha256")==r.get("tree_sequence_sha256")
                   and has_value(r.get("tree_sequence_sha256"))}
    for r in load("motif_occurrences"):
        if r[KEY] in coordinates and "evidence" in r["model_roles"].split(";") and has_value(r["msa_start"]):
            coordinates[r[KEY]].add(f"{r['pattern']}:{r['msa_start']}-{r['msa_end']}")
    result, lineage, edges = summarize(groups_d, pair_indexes[1], pair_indexes[0], keys, e_models, coordinates, projections, overlays)
    table("orthogroup_structure_comparison", result)
    table("orthogroup_lineage_slots", lineage)
    table("orthogroup_relationship_evidence", edges)
    observed = Counter(row["cohort"] for row in result)
    assert observed == {"strict":187,"provisional":227}, observed
    # 两版配对与复制证据分开保留，供 05C 再核查覆盖及密码子比对。
    handoff = []
    for version,path in (("04D",D),("04A",A)):
        for source in (PAIRS,"duplication_candidates.tsv","ABD_homeolog_pairs.tsv"):
            for r in rows(path/source):
                a,b = index.get(r["gene_a"]),index.get(r["gene_b"])
                if not a or not b or r["family"] not in FAMILIES:
                    continue
                ea, eb = (eligibility[x[KEY]] for x in (a,b))
                recommended = r["relationship"] in SUPPORTED and r["bilateral_support"]=="True"
                handoff.append(dict(r, version=version, pair_source=rel(path/source), stable_locus_a=a[KEY],stable_locus_b=b[KEY],
                    evidence_protein_a=a["evidence_protein_id"],evidence_protein_b=b["evidence_protein_id"],
                    evidence_CDS_a=a["evidence_cds_id"],evidence_CDS_b=b["evidence_cds_id"],
                    eligible_CDS_a=ea["codon_analysis_eligible"],eligible_CDS_b=eb["codon_analysis_eligible"],
                    both_model_QC=is_true(ea["codon_analysis_eligible"]) and is_true(eb["codon_analysis_eligible"]),
                    suggested_pilot_class="bilateral_candidate" if recommended else "duplication_or_review_control"))
    table("phase05c_candidate_pair_evidence", handoff)
    print("04D 核心候选同源组", dict(observed), flush=True)


if __name__ == "__main__":
    main()
