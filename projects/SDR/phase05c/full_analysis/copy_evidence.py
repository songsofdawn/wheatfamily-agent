"""对账既有复制边、槽位投影和 SDR117E 焦点证据。"""

from collections import Counter, defaultdict
import re
from statistics import median

from formal_compute import *


def parts(s):
    return set(s.split(";"))-{NA,""}


def chrom_number(chrom):
    match = re.fullmatch(r"(?:chr)?(\d+)[A-Z]*",chrom,re.I)
    return int(match[1]) if match else None


def one_group(membership, cohort, unit):
    return membership.get((cohort,unit),NA)


def copy_slots():
    projections = list(rows(PILOT/"copy_slot_evidence.tsv"))
    assert len(projections)==3939
    source_counts = Counter(r["slot_state"] for r in projections)
    tsv("copy_slot_source_counts",[dict(state=k,source_records=v) for k,v in sorted(source_counts.items())])
    loci = {short(r):r for r in rows(SENS/"locus_features.tsv")}
    assemblies = {r["species_id"]:r["assembly_version"] for r in loci.values()}
    groups = defaultdict(set)
    memberships = {}
    lineages = defaultdict(set)
    for r in rows(POST/GROUPS):
        if r["family"] not in FAMILIES:
            continue
        unit = f"{r['species']}|{r['gene_id']}"
        if unit not in loci:
            continue
        key = r["cohort"],r["group_id"]
        groups[key].add(unit)
        memberships[r["cohort"],unit] = r["group_id"]
        lineages[*key,r["lineage"]].add(unit)
    collinear = {}
    for r in rows(POST/"seven_species_collinearity.tsv"):
        if r["family"] in FAMILIES and r["bilateral_support"]=="True":
            collinear[frozenset((r["gene_a"],r["gene_b"]))] = r
    opposite = {(r["source_gene"],target) for r in projections if r["record_type"]=="04A_projection_with_overlays"
                for target in parts(r["retained_loci"])}
    slots = defaultdict(list)
    for r in projections:
        if r["record_type"]!="04A_projection_with_overlays":
            key = ("independent",r["alt_locus"],r["accession"],r["chromosome"],r["start"],r["end"])
            slots[key].append(r|dict(record_relation="independent_assembly_overlay"))
            continue
        unit = r["source_gene"]
        source = loci[unit]
        cohort = "strict" if r["source_in_strict"]=="True" else "provisional"
        membership = one_group(memberships,cohort,unit)
        if membership==NA:
            membership = one_group(memberships,"provisional",unit)
            cohort = "provisional"
        expected = chrom_number(source["chromosome"])
        group_set = pack(groups[cohort,membership])
        common = (r["family"],cohort,membership,assemblies[r["target_species"]],r["target_lineage"])
        details = dict(cohort=cohort,orthogroup_id=membership,member_set=group_set,
                       target_assembly=assemblies[r["target_species"]],expected_homoeologous_number=expected)
        retained = parts(r["retained_loci"])
        if len(retained)==1 and (target:=next(iter(retained))) in loci:
            loc = loci[target]
            relation = collinear.get(frozenset((unit,target)),{})
            reciprocated = (target,unit) in opposite
            pgroup = one_group(memberships,"provisional",unit)
            in_group = one_group(memberships,cohort,target)==membership!=NA
            provisional_supported = pgroup!=NA and one_group(memberships,"provisional",target)==pgroup
            candidate_other = lineages[cohort,membership,r["target_lineage"]]
            expected_chromosome = chrom_number(loc["chromosome"])==expected and expected is not None
            core_identity = target in parts(r["strict_retained_loci"])
            key = (*common,"target_locus",target)
            qualified = (cohort=="strict" and bool(relation) and reciprocated and expected_chromosome and len(candidate_other)<=1
                         and (in_group or (not core_identity and provisional_supported)))
            slots[key].append(r|details|dict(record_relation="verified_reciprocal" if qualified else "locus_evidence_review",
              target_locus=target,target_chr=loc["chromosome"],start=loc["locus_start"],end=loc["locus_end"],
              reciprocated_projection=reciprocated,matching_number=expected_chromosome,
              shared_analysis_group=in_group,shared_provisional_group=provisional_supported,group_target_lineage_count=len(candidate_other),
              bilateral_04D=bool(relation),anchors_04D_left=relation.get("left_anchors",NA),anchors_04D_right=relation.get("right_anchors",NA),
              left_anchor_n=relation.get("left_count",NA),right_anchor_n=relation.get("right_count",NA)))
        elif len(retained)>1:
            key = (*common,"multicopy",pack(retained))
            slots[key].append(r|details|dict(record_relation="multiple_retained_copies"))
        elif r["target_chr"]!=NA and r["left_flank"]!=NA and r["right_flank"]!=NA:
            # 独立投影可相互复核同一物理窗口。互相重叠但不同侧翼的投影保留为不同候选。
            key = (*common,"window",r["target_chr"],r["start"],r["end"],r["left_flank"],r["right_flank"])
            slots[key].append(r|details|dict(record_relation="window_without_reciprocal_target"))
        else:
            # 无物理标识的记录不强行并为一个可比槽。
            key = (*common,"no_target_interval",unit,r["projection_status"])
            slots[key].append(r|details|dict(record_relation="no_resolved_physical_slot"))
    targets_by_group = defaultdict(set)
    windows_by_group = defaultdict(set)
    for key,records in slots.items():
        if key[0]=="independent":
            continue
        if key[5]=="target_locus":
            targets_by_group[key[:5]].add(key[6])
        if key[5]=="window":
            windows_by_group[key[:5]].add(key[6:])
    hsp = Counter((r["source_gene"],r["window_id"]) for r in rows(PRE/"copy_slot_genomic_HSPs.tsv"))
    result,source = [],[]
    for idx,(key,records) in enumerate(sorted(slots.items()),1):
        slot_id = f"SLOT{idx:05d}"
        first = records[0]
        states = {r["slot_state"] for r in records}
        relations = {r["record_relation"] for r in records}
        target = first.get("target_locus",NA)
        physical = key[5] if key[0]!="independent" else "independent_assembly"
        if physical=="target_locus":
            one_target = len(targets_by_group[key[:5]])==1
            pass_qc = one_target and "verified_reciprocal" in relations
            state = ("reciprocal_strict_detected" if "detected_in_strict" in states else "reciprocal_provisional_detected"
                     ) if pass_qc else ("multiple_target_loci_review" if not one_target else "detected_locus_review")
        elif physical=="window":
            pass_qc = False
            no_match = all(r["slot_state"]=="informative_window_no_detection" and r["ambiguous_fraction"]!=NA
                           and float(r["ambiguous_fraction"])<.10 and float(r["translated_query_coverage"])==0
                           and not hsp[r["source_gene"],r["window_id"]] for r in records)
            gap = any(r["slot_state"]=="annotation_gap_candidate" for r in records)
            multiple = len(windows_by_group[key[:5]])>1 or bool(targets_by_group[key[:5]])
            state = ("candidate_annotation_gap" if gap else "competing_windows_or_detected_copy" if multiple
                     else "searched_no_detection_unconfirmed_slot" if no_match else "window_review")
        else:
            pass_qc = False
            state = {"multicopy":"multiple_target_loci_review","independent_assembly":"independent_assembly_detected",
                     "no_target_interval":"unresolved_or_not_applicable"}[physical]
        result.append(dict(slot_id=slot_id,family=first["family"],group_04D=first.get("orthogroup_id",NA),
            group_member_set=first.get("member_set",NA),cohort=first.get("cohort",NA),target_species=first["target_species"],
            target_lineage=first["target_lineage"],target_assembly=first.get("target_assembly",first["accession"]),
            target_chr=first["target_chr"] if physical!="independent_assembly" else first["chromosome"],
            target_start=first["start"],target_end=first["end"],target_locus=target,physical_evidence=physical,
            source_n=len(records),source_genes=pack(r["source_gene"] for r in records),source_states=pack(states),
            same_target_reciprocal=pass_qc,unique_slot_status=state,
            window_ids=pack(r["window_id"] for r in records),left_flanks=pack(r["left_flank"] for r in records),
            right_flanks=pack(r["right_flank"] for r in records),genomic_search_rows=sum(r["projection_status"]=="search_interval" for r in records),
            window_HSPs=sum(hsp[r["source_gene"],r["window_id"]] for r in records),
            ambiguous_fractions=pack(r["ambiguous_fraction"] for r in records),region_04D=pack(r["region_04D"] for r in records),
            overlay_04E=pack(r["alt_model_04E"] for r in records),
            confirmed_comparable_denominator=pass_qc,confirmed_ancestral_slot=False))
        source.extend(dict(r,slot_id=slot_id,unique_slot_status=state) for r in records)
    assert len(source)==len(projections)
    tsv("copy_slot_reconciliation",source)
    tsv("copy_slot_detection_audit",result)
    tsv("copy_slot_exceptions",[r for r in result if not r["confirmed_comparable_denominator"]])
    summaries = []
    for fam in (*FAMILIES,"all"):
        for species in (*assemblies,"all"):
            subset = [r for r in result if fam in ("all",r["family"]) and species in ("all",r["target_species"])]
            counts = Counter(r["unique_slot_status"] for r in subset)
            strict = counts["reciprocal_strict_detected"]
            provisional = counts["reciprocal_provisional_detected"]
            comparable = strict+provisional
            summaries.append(dict(family=fam,target_species=species,evidence_units=len(subset),raw_source_rows=sum(r["source_n"] for r in subset),
                comparable_detected_slots=comparable,strict_detected=strict,provisional_only_detected=provisional,
                strict_share_of_verified_detected=strict/comparable if comparable else NA,
                unresolved_or_separate_evidence=len(subset)-comparable,confident_absence=0,
                ancestral_retention_rate=NA,**counts))
    tsv("copy_retention_summary",summaries)
    shape = list(rows(SENS/"orthogroup_structure_comparison.tsv"))
    table = []
    for cohort in ("strict","provisional"):
        g = [r for r in shape if r["cohort"]==cohort]
        for sp,column in (("Ta","ta_ABD_present"),("Td","td_AB_present"),("Tdic","tdic_AB_present")):
            table.append(dict(cohort=cohort,species=sp,total_candidate_groups=len(g),
                  with_all_target_lineages=sum(r[column]=="True" for r in g),denominator_scope="candidate groups only"))
    tsv("homoeolog_cooccurrence",table)
    print(f"拷贝证据 {len(source)} 条，按可定位物理对象及未定位记录归并为 {len(result)} 个单位。",flush=True)


def duplication(rates=None):
    qualified = rates or {}
    loci = list(rows(SENS/"cohort_membership.tsv"))
    pairs = [r for r in rows(PILOT/"duplication_candidate_registry.tsv") if r["version"]=="04D" and r["cohort"]=="strict"]
    clusters = [r for r in rows(PILOT/"duplication_cluster_evidence.tsv") if r["version"]=="04D" and r["cohort"]=="strict"]
    assert Counter(r["relationship"] for r in pairs)=={"tandem_paralog_candidate":40,"proximal_paralog_candidate":83,
        "segmental_paralog_candidate":2} and len(clusters)==44
    for r in pairs:
        q = qualified.get(r["pair_id"],{})
        r.update({k:q.get(k,NA) for k in ("dN","dS","Ka_Ks","formal_rate_qc","formal_exclusion")})
    tsv("duplication_pair_registry",pairs)
    for r in clusters:
        valid = [qualified[p] for p in parts(r["pair_ids"]) if p in qualified and qualified[p]["formal_rate_qc"] in ("True",True)]
        r.update(rate_pairs=len(valid),**{f"median_{v}":median(float(q[v]) for q in valid) if valid else NA
                                         for v in ("dN","dS","Ka_Ks")})
    tsv("duplication_cluster_summary",clusters)
    summaries = []
    loc_by_key = {r[KEY]:r for r in loci}
    for fam in (*FAMILIES,"all"):
        for species in ("Ta","Td","Tdic","Tu","Aet","Hv","Sc","all"):
            subset = [r for r in pairs if fam in ("all",r["family"]) and species in ("all",r["species_a"])]
            totals = sum(r["in_S"]=="True" and fam in ("all",r["SDR_family"]) and species in ("all",r["species_id"]) for r in loci)
            participants = {r[f"stable_locus_{i}"] for r in subset for i in ("a","b")}
            n_clusters = sum(fam in ("all",r["family"]) and species in ("all",r["species"]) for r in clusters)
            summaries.append(dict(family=fam,species=species,candidate_pairs=len(subset),strict_denominator=totals,
                unique_participating_loci=len(participants),participation_fraction=(len(participants)/totals if totals else NA),
                local_clusters=n_clusters,
                formal_rate_pairs=sum(r["formal_rate_qc"] in ("True",True) for r in subset),
                **Counter(r["relationship"] for r in subset)))
    tsv("duplication_family_summary",summaries)
    chrom = Counter((loc_by_key[k]["SDR_family"],loc_by_key[k]["species_id"],loc_by_key[k]["chromosome"])
                    for k in {r[f"stable_locus_{i}"] for r in pairs for i in ("a","b")})
    tsv("duplication_chromosome_distribution",[dict(family=f,species=s,chromosome=c,participating_loci=n)
        for (f,s,c),n in sorted(chrom.items())])


def focal():
    data = []
    base = PILOT/"runs/P2112"
    e = fasta(base/"E_common/codon_alignment_filtered.fasta")
    t = fasta(base/"T_common/codon_alignment_filtered.fasta")
    coordinate = [r for r in rows(base/"T_common_mapping/coordinate_map.tsv") if r["retained"]=="True"]
    assert len(coordinate)==len(e["A"])//3==len(t["A"])//3==478 and e["A"]==t["A"]
    for i,r in enumerate(coordinate):
        partner,ev,alt = (seq[3*i:3*i+3] for seq in (e["A"],e["B"],t["B"]))
        assert all(x in CODONS for x in (partner,ev,alt))
        data.append(r|dict(common_codon_index=i+1,Ta7A=partner,Td7A_E=ev,Td7A_T=alt,partner_E_nucleotide_equal=partner==ev,
            partner_T_nucleotide_equal=partner==alt,partner_E_amino_acid_equal=CODONS[partner]==CODONS[ev],
            partner_T_amino_acid_equal=CODONS[partner]==CODONS[alt],E_T_amino_acid_equal=CODONS[ev]==CODONS[alt],
            E_T_synonymous_change=ev!=alt and CODONS[ev]==CODONS[alt]))
    tsv("focal_Td7A_common_codon_audit",data)
    result = [r|dict(evidence_kind="rate",source=rel(PILOT/"focal_SDR117E_rates.tsv")) for r in rows(PILOT/"focal_SDR117E_rates.tsv")]
    keys = {(s,g) for s,g in zip(("Ta","Ta","Td","Td"),FOCAL)}
    keystrings = {f"{s}|{g}" for s,g in keys}
    cons = defaultdict(list)
    for r in rows(EVIDENCE_04E/"SDR117E_Local_Synteny.tsv"):
        if r["source"] in keystrings and r["target"] in keystrings and r["scale"]=="50genes" and r["in_longest_collinear_chain"]=="True":
            cons[r["source"],r["target"]].append(r)
    for (a,b),pairs in sorted(cons.items()):
        left = sum(int(r["source_rank_offset"])<0 for r in pairs)
        result.append(dict(evidence_kind="local_synteny",locus_a=a,locus_b=b,left=left,right=len(pairs)-left,
                           source=rel(EVIDENCE_04E/"SDR117E_Local_Synteny.tsv")))
    for r in rows(TREE/"focal_split_comparison.tsv"):
        if r["historical_exact_split"]=="True":
            result.append(r|dict(evidence_kind="tree",source=rel(TREE/"focal_split_comparison.tsv")))
    for r in rows(SENS/"locus_features.tsv"):
        if (r["species_id"],r["gene_id"]) in keys:
            result.append({k:r[k] for k in (KEY,"gene_id","evidence_transcript_id","evidence_protein_aa",
                "evidence_exon_count","evidence_cds_coordinates_phase","tree_transcript_id")} |
                dict(evidence_kind="structure",source=rel(SENS/"locus_features.tsv")))
    tsv("focal_SDR117E_integrated_evidence",result)


if __name__=="__main__":
    copy_slots()
    duplication()
    focal()
