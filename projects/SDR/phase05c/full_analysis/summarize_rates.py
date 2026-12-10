"""正式速率资格、同源组汇总及版本和阈值敏感性。"""

from collections import Counter, defaultdict
from itertools import product
from random import Random
from statistics import correlation, median, quantiles
from math import isfinite

from formal_compute import *
from copy_evidence import duplication,parts

METHOD = "CODEML_F3x4"
METRICS = ("dN","dS","Ka_Ks")
BATCHES = ("A_priority","B","A_review","C","P_sensitivity")


def num(s):
    if s in (None,"",NA):
        return None
    v = float(s)
    return v if isfinite(v) else None


def summary(values):
    if not values:
        return dict(n=0,median=NA,q25=NA,q75=NA,minimum=NA,maximum=NA)
    q = quantiles(values,n=4,method="inclusive") if len(values)>1 else values*3
    return dict(n=len(values),median=median(values),q25=q[0],q75=q[-1],minimum=min(values),maximum=max(values))


def version(value):
    if value in REL_A:
        return "A"
    if value in REL_B:
        return "B"
    return "review" if value!=NA else "missing"


def formal_flags(r,q,min_codons=150,coverage=.8,ds_min=.01,ds_max=2):
    why = []
    effective = int(q["effective_codons"])
    if effective<min_codons or min(float(q["coverage_A"]),float(q["coverage_B"]))<coverage:
        why.append("alignment_threshold")
    dn,ds,omega = [num(r.get(k)) for k in ("dN","dS","native_omega")]
    if q["identical_comparable_CDS"]=="True":
        why.append("identical_comparable_CDS")
    if num(q["shortest_path_synonymous"])<5:
        why.append("synonymous_information_lt5")
    if r.get("estimate_extracted")!="True" or dn is None or ds is None:
        why.append("failed_or_nonfinite")
    else:
        if dn<0 or ds<0:
            why.append("negative_or_saturation")
        if ds==0:
            why.append("zero_dS")
        elif ds<ds_min:
            why.append("low_dS")
        elif ds>=ds_max:
            why.append("high_dS")
        if omega is not None and dn>=0 and ds>0 and abs(dn-omega*ds)>5e-6+abs(omega)*5e-6+ds*5e-5+1e-9:
            why.append("native_omega_incompatible")
    ks = num(r.get("kappa_estimate"))
    if (omega is not None and omega>=90) or (ks is not None and (ks<=.001 or ks>=90)):
        why.append("unexplained_parameter_boundary")
    if r.get("starting_point_unstable")=="True" or "convergence_warning" in r.get("rate_flags",""):
        why.append("convergence_or_start_conflict")
    return why


def formal_rates(registry,qc,raw):
    data = []
    formal = {}
    for r in raw:
        key = r["pair_id"]
        a = registry[key]
        q = qc[key]
        status = formal_flags(r,q) if r["method"]==METHOD else None
        record = r | dict(analysis_batch=a["analysis_batch"],short_source=a["history_gene_a"],short_target=a["history_gene_b"],
                          relationship_04D=a["relationship_04D"],group_04D_strict=a["orthology_04D_strict"],
                          group_04D_provisional=a["orthology_04D_provisional"],
                          formal_rate_qc=not status if status is not None else NA,
                          formal_exclusion=pack(status) if status is not None else NA)
        data.append(record)
        if record["method"]==METHOD:
            formal[key] = record
    tsv("pairwise_rates",data)
    eligible = []
    for key,a in registry.items():
        q = qc.get(key,{})
        rate = formal.get(key,{})
        eligible.append(dict(pair_id=key,pair_key=a["pair_key"],family=a["family"],layer_batch=a["analysis_batch"],
            model_QC=a["both_models_qc"],relation_primary=a["analysis_batch"]=="A_priority",
            relation_review_status=a["pair_eligibility"],alignment_completed=bool(q),
            alignment_qc=q.get("pair_codon_qc",NA),primary_alignment=q.get("pair_codon_qc")== "main_grid_pass",
            estimated=bool(rate),finite_ratio=num(rate.get("Ka_Ks")) is not None,
            formal_rate_qc=rate.get("formal_rate_qc",False),
            formal_exclusion=rate.get("formal_exclusion", "below_alignment_floor" if q else "model_QC_or_execution"),
            primary_relationship_and_rate=a["analysis_batch"]=="A_priority" and rate.get("formal_rate_qc",False)))
    tsv("formal_pair_eligibility",eligible)
    tsv("rate_estimation_failures",[r for r in data if r["estimate_extracted"]!="True" or r["rate_flags"]!=NA
                                   or r["formal_exclusion"]!=NA] +
        [r|dict(method="not_run") for r in eligible if r["model_QC"]=="True" and not r["estimated"]])
    return data,formal,eligible


def method_comparison(data):
    per_pair = defaultdict(dict)
    for r in data:
        per_pair[r["pair_id"]][r["method"]] = r
    contrasts = []
    for p,methods in per_pair.items():
        m = methods[METHOD]
        for name,r in methods.items():
            if name==METHOD:
                continue
            def differences(k):
                v = [num(x.get(k)) for x in (m,r)]
                return v, v[1]-v[0] if None not in v and min(v)>=0 else NA
            comp = {}
            for metric in METRICS:
                (x,y),d = differences(metric)
                comp |= {f"CODEML_{metric}":x,f"alternate_{metric}":y,f"delta_{metric}":d}
            a,b = (comp[k] for k in ("CODEML_Ka_Ks","alternate_Ka_Ks"))
            agreement = NA if None in (a,b) else "within_2x" if max(a,b)<=2*min(a,b) else "beyond_2x"
            contrasts.append(comp | dict(pair_id=p,family=m["family"],layer_batch=m["layer_batch"],method=name,
                ratio_agreement=agreement,formal_CODEML=m["formal_rate_qc"],alternate_flags=r["rate_flags"]))
    tsv("rate_method_comparison",contrasts)
    stats = []
    for method in ("PAML_YN00","Biopython_NG86"):
        for batch_name in (*BATCHES,"all","A_priority_formal"):
            selected = [r for r in contrasts if r["method"]==method and (batch_name in ("all",r["layer_batch"])
                       or batch_name=="A_priority_formal" and r["layer_batch"]=="A_priority" and r["formal_CODEML"])]
            for k in METRICS:
                subset = [r for r in selected if r[f"delta_{k}"]!=NA]
                a = [r[f"CODEML_{k}"] for r in subset]
                b = [r[f"alternate_{k}"] for r in subset]
                rho = correlation(a,b,method="ranked") if len(set(a))>1 and len(set(b))>1 else NA
                ratio_stats = summary([r[f"delta_{k}"] for r in subset])
                stats.append(dict(method=method,analysis_batch=batch_name,metric=k,spearman_rho=rho,
                    both_finite_ratio=sum(r["ratio_agreement"]!=NA for r in selected),
                    ratio_within_twofold=sum(r["ratio_agreement"]=="within_2x" for r in selected),**ratio_stats))
    tsv("rate_method_summary",stats)
    return stats


def grouped_metrics(items,key_func,unit):
    by_cluster = defaultdict(list)
    for r in items:
        for group in key_func(r):
            by_cluster[group].append(r)
    return [dict(group=g,unit=unit,pairs=len(x),**{f"median_{k}":median(float(r[k]) for r in x) for k in METRICS},
                 pair_ids=pack(r["pair_id"] for r in x)) for g,x in sorted(by_cluster.items())]


def rate_summaries(eligibility,formal,registry,qc):
    records = []
    for b in (*BATCHES,"all"):
        for f in (*FAMILIES,"all"):
            group = [r for r in eligibility if r["model_QC"]=="True" and b in ("all",r["layer_batch"])
                     and f in ("all",r["family"])]
            ids = [r["pair_id"] for r in group]
            compared = [qc[k] for k in ids if k in qc]
            tried = [formal[k] for k in ids if k in formal]
            valid = [r for r in tried if r["formal_rate_qc"]]
            excluded = [r for r in tried if not r["formal_rate_qc"]]
            if b=="A_priority":
                groups = {registry[k]["orthology_04D_strict"] for k in ids}
                passed = {r["group_04D_strict"] for r in valid}
            else:
                groups = passed = set()
            def queried(k):
                return sum(k in parts(r["formal_exclusion"]) for r in tried)
            records.append(dict(analysis_batch=b,family=f,model_QC=len(group),alignment_completed=len(compared),
                main_alignment=sum(r["primary_alignment"] for r in group),estimate_run=len(tried),
                finite_ratio=sum(r["finite_ratio"] for r in group),formal_qualified=len(valid),
                initial_candidate_groups=len(groups),formal_qualified_groups=len(passed),
                full_CDS_equal=sum(r["full_CDS_equal"]=="True" for r in compared),
                comparable_CDS_equal=sum(r["identical_comparable_CDS"]=="True" for r in compared),
                differences_outside_compared_region=sum(r["coding_differences_excluded"]=="True" for r in compared),
                low_dS=queried("low_dS"),high_dS=queried("high_dS"),zero_dS=queried("zero_dS"),
                insufficient_synonymous=queried("synonymous_information_lt5"),native_omega_incompatible=queried("native_omega_incompatible"),
                parameter_boundary=queried("unexplained_parameter_boundary"),failed=queried("failed_or_nonfinite"),
                start_or_convergence=queried("convergence_or_start_conflict"),
                retained_median_identity=summary([float(registry[r["pair_id"]]["history_protein_identity"]) for r in valid])["median"],
                excluded_median_identity=summary([float(registry[r["pair_id"]]["history_protein_identity"]) for r in excluded])["median"]))
    tsv("rate_coverage_summary",records)
    a = [r for r in formal.values() if r["analysis_batch"]=="A_priority" and r["formal_rate_qc"]]
    checked = []
    for r in a:
        g = parts(r["group_04D_strict"])
        assert len(g)==1
        checked.append(r | dict(group_id=next(iter(g))))
    agg_group = grouped_metrics(checked,lambda r: (r["group_id"],),"orthogroup")
    tsv("orthogroup_rate_summary",agg_group)
    families = []
    for f in FAMILIES:
        rset = [r for r in checked if r["family"]==f]
        gset = [r for r in agg_group if r["group"].startswith(f+"_")]
        for metric in METRICS:
            for unit,series in (("pair",[float(r[metric]) for r in rset]),("group_median",[r[f"median_{metric}"] for r in gset])):
                rng = Random(31523)
                sampling = [median(rng.choices(series,k=len(series))) for _ in range(2000)] if unit=="group_median" and len(series)>=3 else []
                q = quantiles(sampling,n=40,method="inclusive") if sampling else [NA]*39
                families.append(dict(family=f,metric=metric,unit=unit,ci025=q[0],ci975=q[-1],
                    bootstrap_iterations=len(sampling),max_pair_fraction_one_group=max((x["pairs"]/len(rset) for x in gset),default=0),
                    **summary(series)))
    tsv("family_rate_summary",families)
    stratum = defaultdict(list)
    for r in checked:
        pair = registry[r["pair_id"]]
        species = " × ".join(sorted((pair["species_id_a"],pair["species_id_b"])))
        lineage = " × ".join(sorted((pair["history_lineage_a"],pair["history_lineage_b"])))
        stratum[r["family"],species,lineage].append(r)
    lineage_rows = []
    for (fam,species,lineage),xx in sorted(stratum.items()):
        g = grouped_metrics(xx,lambda r:(r["group_id"],),"orthogroup")
        for k in METRICS:
            lineage_rows.append(dict(family=fam,species_pair=species,lineage_pair=lineage,metric=k,pairs=len(xx),
                                    **summary([r[f"median_{k}"] for r in g])))
    tsv("species_lineage_rate_summary",lineage_rows)
    return checked


def sensitivity(formal,registry,qc):
    filters = []
    by = defaultdict(list)
    for r in formal.values():
        by[r["analysis_batch"]].append(r)
    for (n,c,dlo,dhi),b in product(product(GRID_CODONS,GRID_COVERAGE,GRID_LOW,GRID_HIGH),BATCHES):
        passed = [r for r in by[b] if not formal_flags(r,qc[r["pair_id"]],n,c,dlo,dhi)]
        for f in (*FAMILIES,"all"):
            selected = [r for r in passed if f in ("all",r["family"])]
            groups = grouped_metrics(selected,lambda r:tuple(parts(r["group_04D_strict"])),"orthogroup") if b=="A_priority" else []
            filters.append(dict(analysis_batch=b,family=f,min_codons=n,min_coverage=c,low_dS=dlo,high_dS=dhi,
                estimations_in_batch=sum(f in ("all",r["family"]) for r in by[b]),rates=len(selected),groups=len(groups),
                pair_median_ratio=summary([float(r["Ka_Ks"]) for r in selected])["median"],
                group_median_ratio=summary([r["median_Ka_Ks"] for r in groups])["median"]))
    tsv("rate_filter_sensitivity",filters)
    vr,cr = [],[]
    raw_ver = {(r["pair_id"],r["cohort"]):r for r in rows(PILOT/"version_reconciliation.tsv")}
    for (pair,cohort),r in raw_ver.items():
        vr.append(r|dict(batch=registry[pair]["analysis_batch"],same_sequence_rate_reused=True if pair in formal else False,
                         formal_rate_qc=formal.get(pair,{}).get("formal_rate_qc",False),
                         dS=formal.get(pair,{}).get("dS",NA),Ka_Ks=formal.get(pair,{}).get("Ka_Ks",NA)))
    tsv("version_sensitivity",vr)
    ver_summary = []
    for cohort in ("strict","provisional"):
        basis = [r for r in vr if r["cohort"]==cohort]
        for v in ("04A","04D"):
            for rel_group in ("A","B","review","all"):
                present = [r for r in basis if r[f"relationship_{v}"]!=NA and
                           rel_group in ("all",version(r[f"relationship_{v}"]))]
                qualified = [r for r in present if r["formal_rate_qc"]]
                ver_summary.append(dict(cohort=cohort,version=v,history_relationship_group=rel_group,
                    candidate_pairs=len(present),common_pairs=sum(r["status"] in ("shared_stable","classification_change") for r in present),
                    formal_pairs=len(qualified),pair_median_dS=summary([float(r["dS"]) for r in qualified])["median"],
                    pair_median_Ka_Ks=summary([float(r["Ka_Ks"]) for r in qualified])["median"]))
    tsv("version_sensitivity_summary",ver_summary)
    for p,a in registry.items():
        q = formal.get(p,{})
        cr.append(dict(pair_id=p,family=a["family"],batch=a["analysis_batch"],strict=a["strict_04D"],
            both_endpoint_models_QC=a["both_models_qc"],has_provisional_only_endpoint=a["provisional_only_endpoint"],
            relationship_strict=a["relationship_04D"] if a["strict_04D"]=="True" else NA,
            relationship_provisional=a["relationship_04D_provisional"],same_rate_for_shared_pair=p in formal and a["strict_04D"]=="True",
            formal_rate_qc=q.get("formal_rate_qc",False),dS=q.get("dS",NA),Ka_Ks=q.get("Ka_Ks",NA)))
    tsv("cohort_sensitivity",cr)
    cohort_sum = []
    for batch_name in ("strict","provisional","provisional_new_pair","provisional_only_endpoint","provisional_strict_endpoints"):
        if batch_name=="strict":
            subset = [r for r in cr if r["strict"]=="True"]
        elif batch_name=="provisional":
            subset = cr
        elif batch_name=="provisional_new_pair":
            subset = [r for r in cr if r["strict"]=="False"]
        else:
            subset = [r for r in cr if r["strict"]=="False" and
                      (r["has_provisional_only_endpoint"]=="True")== (batch_name=="provisional_only_endpoint")]
        good = [r for r in subset if r["formal_rate_qc"]]
        cohort_sum.append(dict(cohort=batch_name,candidate_pairs=len(subset),
            model_QC=sum(r["both_endpoint_models_QC"]=="True" for r in subset),formal_pairs=len(good),
            pair_median_dS=summary([float(r["dS"]) for r in good])["median"],
            pair_median_Ka_Ks=summary([float(r["Ka_Ks"]) for r in good])["median"]))
    tsv("cohort_sensitivity_summary",cohort_sum)
    tsv("isoform_rate_sensitivity",[r|dict(reused_qc="05C-1",archived_input=rel(PILOT/"isoform_rate_sensitivity.tsv"))
                                  for r in rows(PILOT/"isoform_rate_sensitivity.tsv")])
    related = defaultdict(list)
    for p,r in registry.items():
        if p in qc:
            related[r["history_lineage_a"],r["history_lineage_b"],r["relationship_04D"]].append(p)
    out = []
    for (l,r,rel_type),pairs in sorted(related.items()):
        rr = [formal[p] for p in pairs if p in formal]
        ok = [x for x in rr if x["formal_rate_qc"]]
        out.append(dict(source_lineage=l,target_lineage=r,relationship=rel_type,alignment_n=len(pairs),estimated_n=len(rr),
            identical_compare_n=sum(qc[p]["identical_comparable_CDS"]=="True" for p in pairs),
            low_ds_n=sum("low_dS" in parts(x["formal_exclusion"]) for x in rr),formal_rate_n=len(ok),
            median_protein_id_formal=summary([float(registry[x["pair_id"]]["history_protein_identity"]) for x in ok])["median"],
            median_protein_id_excluded=summary([float(registry[x["pair_id"]]["history_protein_identity"])
                for x in rr if not x["formal_rate_qc"]])["median"]))
    tsv("shallow_divergence_and_filtering",out)


def main():
    reg = unique(load("formal_pair_registry"),lambda r:r["pair_id"])
    qc = unique(load("codon_alignment_qc"),lambda r:r["pair_id"])
    data,formal,eligible = formal_rates(reg,qc,load("pairwise_rates_raw"))
    method_comparison(data)
    rate_summaries(eligible,formal,reg,qc)
    sensitivity(formal,reg,qc)
    duplication(formal)
    dup = {r["pair_id"]:r for r in load("duplication_pair_registry")}
    values = []
    for label in sorted({r["relationship_04D"] for r in formal.values() if r["analysis_batch"] in ("A_priority","B")}):
        result = [r for r in formal.values() if r["analysis_batch"] in ("A_priority","B") and r["relationship_04D"]==label]
        accepted = [r for r in result if r["formal_rate_qc"]]
        def blocks(r):
            k = r["pair_id"]
            if k not in dup:
                return parts(r["group_04D_strict"])
            d = dup[k]
            return (k if d["relationship"]=="segmental_paralog_candidate" else d["cluster_id"],)
        g = grouped_metrics(accepted,blocks,"group_or_cluster")
        for metric in METRICS:
            for unit,series in (("pair",[float(r[metric]) for r in accepted]),("group_or_cluster",[r[f"median_{metric}"] for r in g])):
                values.append(dict(relationship=label,metric=metric,unit=unit,estimated_pairs=len(result),qualified_pairs=len(accepted),
                    qualified_units=len(g),**summary(series)))
    tsv("relationship_rate_summary",values)


if __name__=="__main__":
    main()
