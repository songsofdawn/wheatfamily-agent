"""冻结分子、分母和性状描述统计。"""

from collections import Counter
from statistics import median, quantiles

from shared import FAMILIES, NA, SPECIES


def rate(n,d,scale):
    return round(n*scale/d,9) if d else NA


def distribution(loci, denominators):
    result = []
    for background in denominators:
        species,kind,group = (background[k] for k in ("species_id","group_type","group_id"))
        same = [r for r in loci if r["species_id"]==species]
        for family in FAMILIES:
            frozen = [r for r in same if r["SDR_family"]==family]
            eligible = [r for r in frozen if r["chromosome_analysis_eligible"]]
            if kind=="chromosome":
                selected = [r for r in eligible if r["chromosome"]==group]
            elif kind=="subgenome":
                selected = [r for r in eligible if r["subgenome"]==group and r["sequence_type"]=="chromosome"]
            elif kind=="total":
                selected = eligible
            else:
                selected = [r for r in eligible if r["sequence_type"]==kind]
            result.append({k:background[k] for k in ("species_id","assembly","annotation","group_type","group_id",
                                                    "subgenome","span_bp","coding_loci")} |
                          dict(family=family,frozen_species_family_loci=len(frozen),chromosome_eligible=len(eligible),
                               unknown_location_count=len(frozen)-len(eligible),strict_loci_in_group=len(selected),
                               strict_per_mb=rate(len(selected),background["span_bp"],1e6),
                               strict_per_1000_coding=rate(len(selected),background["coding_loci"],1000),
                               fraction_of_frozen=rate(len(selected),len(frozen),1)))
    return result


def sample_summary(values):
    if not values:
        return dict(n=0,minimum=NA,q25=NA,median=NA,q75=NA,maximum=NA)
    q = quantiles(values,n=4,method="inclusive") if len(values)>1 else values*3
    return dict(n=len(values),minimum=min(values),q25=q[0],median=median(values),q75=q[2],maximum=max(values))


def summarize(loci,isoforms,motifs,dens):
    count_map = {(r["species_id"],r["family"]):r for r in dens if r["group_type"]=="total"}
    traits = ("gene_span_bp","exon_count","intron_count","intron_bp","cds_nt","protein_aa",
              "official_transcript_count","utr5_explicit_nt","utr3_explicit_nt")
    stats, sizes = [],[]
    for species in (*SPECIES,"ALL"):
        for family in FAMILIES:
            group = [r for r in loci if r["SDR_family"]==family and species in ("ALL",r["species_id"])]
            cohort = {r["stable_locus_key"]:r for r in group}
            main = [r for r in isoforms if r["stable_locus_key"] in cohort and r.get("is_evidence")]
            domains = [r for r in motifs if r["stable_locus_key"] in cohort and "evidence" in r["model_roles"].split(";")]
            arch = Counter(r["domain_status"] for r in domains)
            eligible_domains = sum(arch[k] for k in ("GA_supported","subthreshold_only","not_detected_in_archived_search"))
            background = count_map.get((species,family),{})
            size = dict(species_id=species,family=family,frozen_loci=len(group),
                        structure_n=sum(r["structure_analysis_eligible"] for r in group),
                        codon_n=sum(r["codon_analysis_eligible"] for r in group),
                        domain_eligible_n=eligible_domains,n_with_ga=arch["GA_supported"],
                        far_n=sum(r["frozen_far_pair"]=="True" and r["domain_status"]=="GA_supported" for r in domains),
                        core_n=sum(r["frozen_core_pass"]=="True" and r["domain_status"]=="GA_supported" for r in domains),
                        motif_evaluable_n=sum(r["motif_status"]=="scanned" for r in domains),
                        yxxxk_n=sum(isinstance(r["yxxxk_hits"],int) and r["yxxxk_hits"]>0 for r in domains),
                        cofactor_n=sum(isinstance(r["cofactor_hits"],int) and r["cofactor_hits"]>0 for r in domains),
                        chromosome_eligible_n=sum(r["chromosome_analysis_eligible"] for r in group),
                        unplaced_n=sum(r.get("sequence_type")== "unplaced" and r["chromosome_analysis_eligible"] for r in group),
                        unplaced_fraction=rate(sum(r.get("sequence_type")=="unplaced" and r["chromosome_analysis_eligible"] for r in group),
                                               sum(r["chromosome_analysis_eligible"] for r in group),1),
                        coding_denominator=background.get("coding_loci",NA),sequence_denominator_bp=background.get("span_bp",NA),
                        strict_per_1000_coding=background.get("strict_per_1000_coding",NA),
                        strict_per_mb=background.get("strict_per_mb",NA))
            sizes.append(size)
            for trait in traits:
                if trait=="official_transcript_count":
                    vals = [r[trait] for r in group if isinstance(r.get(trait),int)]
                else:
                    field = "intron_lengths" if trait=="intron_bp" else trait
                    selected = [r.get(field,NA) for r in main if cohort[r["stable_locus_key"]]["structure_analysis_eligible"]]
                    if trait=="intron_bp":
                        vals = [int(v) for item in selected if item!=NA for v in item.split(";")]
                    else:
                        vals = [v for v in selected if isinstance(v,int)]
                per_locus_n = sum(r.get("intron_lengths",NA)!=NA for r in main if r["structure_eligible"]) if trait=="intron_bp" else len(vals)
                empty_intron = sum(r.get("intron_count")==0 for r in main if r["structure_eligible"]) if trait=="intron_bp" else 0
                stats.append(dict(species_id=species,family=family,metric=trait,unit="intron" if trait=="intron_bp" else "locus",
                                  frozen_loci=len(group),effective_loci=per_locus_n,zero_intron_loci=empty_intron,
                                  missing_loci=len(group)-per_locus_n-empty_intron,
                                  **sample_summary(vals)))
    return sizes,stats
