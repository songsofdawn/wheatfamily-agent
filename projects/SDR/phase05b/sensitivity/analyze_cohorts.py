"""描述嵌套队列、精确追溯严格规则并对账 E/R/T 官方模型。"""

from collections import Counter, defaultdict
from itertools import combinations
from statistics import median

from Bio.Align import PairwiseAligner

from compute_structure import EXPANSION, KEY, NA, OUT, PROVISIONAL, ROOT, SPECIES, FAMILIES, ISO, MEMBERSHIP, rel, rows, table, unique
from adapters import collect_fasta
from shared import sha_text
from statistics_tables import distribution, rate, sample_summary
from pilot_sequences import SCORES

GROUPS = ("S", "P", "P-only")
EXTREME = ("TRITD2Bv1G183550", "AET5Gv21223100", "AET7Gv20235800",
           "TRITD1Bv1G004910", "TRIDC5AG008340", "TRITD7Av1G026230")
STRUCTURAL = ("exon_count", "intron_count", "cds_nt", "protein_aa")
COMMON = ("species_id", "SDR_family", KEY, "gene_id")


def load(name):
    return list(rows(OUT / (name + ".tsv")))


def is_true(value):
    return value is True or value == "True"


def has_value(value):
    return value not in (None, "", NA)


def packed(values):
    return ";".join(map(str, values)) or NA


def model_key(row):
    return row[KEY], row["transcript_id"]


def architecture(row):
    if row.get("domain_status") in ("GA_supported", "subthreshold_only", "not_detected_in_archived_search"):
        values = row["ga_domains"]
        if values == NA:
            return "no_GA_hit"
        domains = [item.split(":") for item in values.split(";")]
        return packed(domain for domain, _ in sorted(domains, key=lambda x: (int(x[1].split("-")[0]), x[0])))
    return NA


def strict_replay(row, model):
    checks = (
        (row["audited_identity_status"] != "high_confidence", "identity_below_high_confidence"),
        (row["family_confidence"] != "formal_supported", "insufficient_family_evidence"),
        (is_true(row["isoform_conflict"]) or is_true(row["family_competition"]), "family_competition"),
        (is_true(row["non_SDR_conflict"]), "non_sdr_competition"),
        (model["model_integrity"] != "apparently_intact" or model["cds_integrity"] != "complete", "model_not_confirmed_complete"),
        (is_true(model["protein_has_internal_stop"]) or int(model["uncertain_residues"]) != 0, "sequence_integrity_warning"),
        (not (is_true(model["core_domain_passed"]) or is_true(model["far_pair"])), "missing_compatible_core_or_FAR"),
    )
    return [reason for condition, reason in checks if condition]


def exclusion(cohort, new):
    keys = {r[KEY] for r in cohort}
    archive = unique((r for r in rows(MEMBERSHIP) if r[KEY] in keys), lambda r: r[KEY])
    models = unique((r for r in rows(ISO) if r[KEY] in keys and r["is_SDR_evidence_protein"] == "True"),
                    lambda r: r[KEY])
    result = []
    for r in cohort:
        member, model = archive[r[KEY]], models[r[KEY]]
        assert member["evidence_protein_id"] == model["protein_id"] == r["evidence_protein_id"]
        reasons = strict_replay(r, model)
        old = set(member["strict_exclusion_reasons"].split(";")) - {NA}
        assert set(reasons) == old and bool(reasons) == (r[KEY] in new), r[KEY]
        if not reasons:
            continue
        result.append({k:r[k] for k in COMMON} |
                      {k:r[k] for k in ("evidence_protein_id", "evidence_transcript_id", "evidence_cds_id",
                                       "audited_identity_status", "family_confidence", "hypothesis_families",
                                       "isoform_conflict", "family_competition", "non_SDR_conflict", "source_file",
                                       "review_reasons", "evidence_fasta_eligible", "supporting_evidence")} |
                      {k:model[k] for k in ("model_integrity", "model_flags", "cds_integrity", "protein_has_internal_stop",
                                            "uncertain_residues", "core_domain_passed", "far_pair", "pfam_evidence",
                                            "pfam_sources", "qualified_family_blast", "hmm_evidence", "source_record_id",
                                            "competing_pfam", "raw_reason", "sequence_sha256")} |
                      dict(reason_count=len(reasons), reasons=packed(reasons), frozen_gate_reproduced=True,
                           gate_source=rel(MEMBERSHIP), evidence_source=rel(ISO)))
    table("strict_exclusion_reasons", result)
    return result


def evidence_models(loci, models, domains):
    return {r[KEY]: (models.get((r[KEY], r["evidence_transcript_id"]), {}),
                     domains.get((r[KEY], r["evidence_transcript_id"]), {})) for r in loci}


def metrics(locus, model, domain):
    structure_ok = is_true(locus.get("structure_analysis_eligible"))
    result = {k: int(model[k]) for k in STRUCTURAL if structure_ok and has_value(model.get(k))}
    if locus["locus_mapping_status"] == "MATCH":
        result["official_transcript_count"] = int(locus["official_transcript_count"])
    if model.get("complete_model") in ("True", "False"):
        result["complete_model"] = int(is_true(model["complete_model"]))
        result["codon_eligible"] = int(is_true(locus["codon_analysis_eligible"]))
    if is_true(locus["chromosome_analysis_eligible"]):
        result["unplaced"] = int(locus["sequence_type"] == "unplaced")
    if is_true(locus["domain_analysis_eligible"]):
        result.update(family_architecture_pass=int(is_true(domain["frozen_far_pair" if locus["SDR_family"] == "SDR117E" else "frozen_core_pass"])),
                      ga_supported=int(domain["domain_status"] == "GA_supported"))
    if domain.get("motif_status") == "scanned":
        result.update(yxxxk_present=int(int(domain["yxxxk_hits"]) > 0), cofactor_present=int(int(domain["cofactor_hits"]) > 0))
    return result


def cohort_tables(loci, strict, e_models):
    background = [{k: int(v) if k in {"span_bp", "coding_loci", "sequence_count"} else v for k, v in r.items()}
                  for r in rows(EXPANSION / "chromosome_denominators.tsv")]
    comparison, distributions, traits, architecture_rows = [], [], [], []
    values_by_key = {r[KEY]: metrics(r, *e_models[r[KEY]]) for r in loci}
    table("locus_trait_data", [{k:r[k] for k in COMMON} | dict(in_S=r[KEY] in strict, sequence_type=r["sequence_type"],
                         domain_architecture=architecture(e_models[r[KEY]][1]),
                         structure_status=r["evidence_model_qc"], model_issue_codes=e_models[r[KEY]][0].get("issue_codes", NA),
                         domain_status=e_models[r[KEY]][1].get("domain_status", NA)) | values_by_key[r[KEY]] for r in loci])
    binary = ("complete_model", "codon_eligible", "unplaced", "family_architecture_pass", "ga_supported",
              "yxxxk_present", "cofactor_present")
    for cohort in GROUPS:
        selected = [r for r in loci if cohort == "P" or (r[KEY] in strict) == (cohort == "S")]
        normalized = distribution([r | dict(chromosome_analysis_eligible=is_true(r["chromosome_analysis_eligible"])) for r in selected], background)
        for r in normalized:
            entry = {k:v for k,v in r.items() if not k.startswith("strict_")} | dict(cohort=cohort,
                        loci_in_group=r["strict_loci_in_group"], per_mb=r["strict_per_mb"], per_1000_coding=r["strict_per_1000_coding"])
            distributions.append(entry)
            if r["group_type"] == "total":
                n = r["frozen_species_family_loci"]
                entry = entry | dict(per_mb=rate(n, r["span_bp"], 1e6), per_1000_coding=rate(n, r["coding_loci"], 1000))
                comparison.append(entry)
        for species in (*SPECIES, "ALL"):
            for family in (*FAMILIES, "ALL"):
                group = [r for r in selected if species in ("ALL", r["species_id"]) and family in ("ALL", r["SDR_family"])]
                for field in (*STRUCTURAL, "official_transcript_count", *binary):
                    values = [values_by_key[r[KEY]][field] for r in group if field in values_by_key[r[KEY]]]
                    missing = Counter()
                    if len(values) < len(group):
                        for r in group:
                            if field in values_by_key[r[KEY]]:
                                continue
                            model, domain = e_models[r[KEY]]
                            reason = (domain.get("domain_status", "domain_unavailable") if field in ("family_architecture_pass", "ga_supported")
                                      else domain.get("motif_status", "motif_unavailable") if field.endswith("_present")
                                      else model.get("issue_codes", r["locus_mapping_status"]))
                            missing[reason] += 1
                    traits.append(dict(cohort=cohort, species_id=species, family=family, metric=field,
                                       frozen_loci=len(group), missing_loci=len(group) - len(values),
                                       missing_reasons=packed(f"{k}={v}" for k, v in sorted(missing.items())),
                                       positive_n=sum(values) if field in binary and values else NA,
                                       proportion=sum(values) / len(values) if field in binary and values else NA,
                                       **sample_summary(values)))
                calls = Counter(architecture(e_models[r[KEY]][1]) for r in group)
                architecture_rows.extend(dict(cohort=cohort, species_id=species, family=family, architecture=key, n=n,
                                              effective_n=len(group)-calls[NA], frozen_n=len(group)) for key, n in sorted(calls.items()))
    totals = {(r["cohort"], r["species_id"], r["family"]): r for r in comparison}
    for r in comparison:
        s = totals["S", r["species_id"], r["family"]]
        r["delta_loci_from_S"] = r["frozen_species_family_loci"] - s["frozen_species_family_loci"]
        r["delta_per_1000_from_S"] = r["per_1000_coding"] - s["per_1000_coding"]
        r["delta_per_mb_from_S"] = r["per_mb"] - s["per_mb"]
    table("cohort_comparison", comparison)
    table("chromosome_subgenome_distribution", distributions)
    table("cohort_trait_statistics", traits)
    look = {(r["cohort"],r["species_id"],r["family"],r["metric"]):r for r in traits}
    effects = []
    for (c,s,f,m), strict in look.items():
        if c!="S":
            continue
        p,added = (look[x,s,f,m] for x in ("P","P-only"))
        field = "proportion" if m in binary else "median"
        effects.append(dict(species_id=s,family=f,metric=m,summary=field,S_n=strict["n"],P_n=p["n"],P_only_n=added["n"],
                            S_value=strict[field],P_value=p[field],P_only_value=added[field],
                            P_minus_S=p[field]-strict[field] if p[field]!=NA and strict[field]!=NA else NA))
    table("cohort_trait_effects",effects)
    table("domain_architecture_distribution", architecture_rows)
    return traits


def compare_values(left, right):
    return left != right if has_value(left) and has_value(right) else NA


def pair_models(loci, strict, models, domains, motifs):
    result = []
    motif_pos = defaultdict(list)
    for r in motifs:
        motif_pos[model_key(r)].append(f"{r['pattern']}:{r['start']}-{r['end']}:{r['pattern_sequence']}")
    for locus in loci:
        key = locus[KEY]
        role_ids = {x:locus.get(field, NA) for x, field in (("E", "evidence_transcript_id"), ("R", "representative_transcript_id"),
                                                           ("T", "tree_transcript_id"))}
        for a, b in (("E", "R"), ("T", "E"), ("T", "R")):
            if key not in strict and a == "T":
                continue
            ka, kb = (key, role_ids[a]), (key, role_ids[b])
            ma, mb = models.get(ka, {}), models.get(kb, {})
            da, db = domains.get(ka, {}), domains.get(kb, {})
            row = {k:locus[k] for k in COMMON} | dict(pair=f"{a}-{b}", in_S=key in strict,
                      id_changed=compare_values(ka[1], kb[1]), pair_model_available=bool(ma and mb))
            for label, model, domain, mk in ((a, ma, da, ka), (b, mb, db, kb)):
                for field in ("transcript_id", "protein_fasta_id", "cds_fasta_id", "official_protein_sha256",
                              "official_cds_sha256", *STRUCTURAL, "complete_model", "model_qc", "structure_eligible", "codon_eligible"):
                    row[f"{label}_{field}"] = model.get(field, NA)
                row.update({f"{label}_architecture":architecture(domain), f"{label}_ga_domains":domain.get("ga_domains", NA),
                            f"{label}_motif_positions":packed(motif_pos[mk]) if domain.get("motif_status") == "scanned" else NA})
            for field, label in (("protein_fasta_id","protein_id"), ("cds_fasta_id","cds_id"),
                                 ("official_protein_sha256","protein_sequence"), ("official_cds_sha256","cds_sequence"),
                                 ("protein_aa","protein_length"), ("exon_count","exon_count"), ("architecture","architecture"),
                                 ("ga_domains","domain_coordinates"), ("complete_model","completeness"), ("model_qc","model_qc"),
                                 ("structure_eligible","structure_eligibility"), ("codon_eligible","codon_eligibility")):
                row[f"{label}_changed"] = compare_values(row[f"{a}_{field}"], row[f"{b}_{field}"])
            if all(d.get("motif_status") == "scanned" for d in (da, db)):
                row["motif_pattern_counts_changed"] = any(da[k] != db[k] for k in ("cofactor_hits", "yxxxk_hits"))
                row["motif_positions_changed"] = motif_pos[ka] != motif_pos[kb]
            row["id_diff_protein_same"] = row["id_changed"] is True and row["protein_sequence_changed"] is False
            for field in STRUCTURAL:
                left, right = row[f"{a}_{field}"], row[f"{b}_{field}"]
                row[f"delta_{b}_minus_{a}_{field}"] = int(right) - int(left) if has_value(left) and has_value(right) else NA
            result.append(row)
    table("isoform_pair_sensitivity", result)
    stats = []
    for cohort in GROUPS:
        for family in (*FAMILIES, "ALL"):
            for pair in ("E-R", "T-E", "T-R"):
                pairs = [r for r in result if r["pair"] == pair and family in ("ALL", r["SDR_family"])
                         and (cohort == "P" or r["in_S"] == (cohort == "S"))]
                for subset in ("all_pairs", "changed_id", "changed_protein"):
                    selected = [r for r in pairs if subset == "all_pairs" or
                                r["id_changed" if subset == "changed_id" else "protein_sequence_changed"] is True]
                    for field in STRUCTURAL:
                        col = f"delta_{pair[-1]}_minus_{pair[0]}_{field}"
                        values = [r[col] for r in selected if r[col] != NA]
                        stats.append(dict(cohort=cohort, family=family, pair=pair, subset=subset, metric=field,
                                          total_pairs=len(selected), **sample_summary(values)))
    table("isoform_pair_statistics", stats)
    return result


def aligned_delta(left, right):
    alignment = PairwiseAligner(**SCORES).align(left, right)[0]
    coords = list(zip(*alignment.coordinates, strict=True))
    changes, identities, shared = [], 0, 0
    for (i, j), (k, l) in zip(coords, coords[1:]):
        if i != k and j != l:
            identities += sum(a == b for a, b in zip(left[i:k], right[j:l], strict=True))
            shared += k-i
        else:
            region = "N" if i == j == 0 else "C" if k == len(left) and l == len(right) else "internal"
            changes.append(f"{region}:left={i}-{k},right={j}-{l}")
    return dict(aligned_residues=shared, identical_residues=identities, substitutions=shared-identities,
                shared_identity=identities/shared if shared else NA, gap_segments_0based=packed(changes))


def extreme_audit(loci, models, domains):
    found = [r for r in loci if r["gene_id"] in EXTREME]
    assert len(found) == len(EXTREME)
    all_models, pairs = [], []
    by_species = defaultdict(list)
    for r in found:
        by_species[r["species_id"]].append(r)
    for group in by_species.values():
        selected = [m for m in models.values() if m[KEY] in {r[KEY] for r in group}]
        proteins = collect_fasta(ROOT / group[0]["source_protein"], {m["protein_fasta_id"] for m in selected})[1]
        cdss = collect_fasta(ROOT / group[0]["source_cds"], {m["cds_fasta_id"] for m in selected})[1]
        for m in selected:
            p = proteins.get(m["protein_fasta_id"])
            c = cdss.get(m["cds_fasta_id"])
            p_digest = sha_text(p.rstrip(b"*")) if p else NA
            assert (p_digest, sha_text(c)) == (m["official_protein_sha256"], m["official_cds_sha256"]), model_key(m)
            all_models.append(m | {"architecture":architecture(domains.get(model_key(m), {})),
                                   "ga_domains":domains.get(model_key(m), {}).get("ga_domains", NA)})
        for r in group:
            key = r[KEY]
            refs = ("evidence_transcript_id", "tree_transcript_id" if r["gene_id"] == "TRITD7Av1G026230"
                    else "representative_transcript_id")
            a, b = (models[key, r[role]] for role in refs)
            row = {k:r[k] for k in COMMON} | dict(contrast="E-T" if refs[1] == "tree_transcript_id" else "E-R")
            for label, model in (("left", a), ("right", b)):
                d = domains[model_key(model)]
                row.update({f"{label}_{k}": model[k] for k in ("transcript_id", "protein_fasta_id", "cds_fasta_id", "protein_aa",
                           "cds_nt", "exon_count", "exon_coordinates", "cds_coordinates_phase", "model_qc", "issue_codes",
                           "official_protein_sha256", "official_cds_sha256")})
                row.update({f"{label}_{k}":d[k] for k in ("ga_domains", "frozen_core_pass", "frozen_far_pair", "domain_status")})
            e, alt = (proteins[m["protein_fasta_id"]].decode().rstrip("*") for m in (a, b))
            c1, c2 = (cdss[m["cds_fasta_id"]].decode() for m in (a, b))
            summary = aligned_delta(e, alt)
            cds = {f"CDS_{k}": v for k, v in aligned_delta(c1, c2).items()}
            pairs.append(row | summary | cds | dict(interpretation="官方异构体的编码边界差异；转录本支持与功能差异仍待独立证据"))
    table("extreme_isoform_audit", pairs)
    table("extreme_isoform_all_models", all_models)


def robustness(traits):
    index = {(r["cohort"], r["species_id"], r["family"], r["metric"]):r for r in traits}
    rows_out = []
    for metric, mode, family in (("exon_count","highest","SDR117E"), ("exon_count","lowest","SDR368C"),
                                 ("protein_aa","highest","SDR117E"), ("cds_nt","highest","SDR117E")):
        parts = [[index[c,"ALL", f, metric] for f in FAMILIES] for c in ("S", "P")]
        scored = [sorted((r["median"], r["family"]) for r in group) for group in parts]
        if mode == "highest":
            scored = [list(reversed(r)) for r in scored]
        a, b = scored
        margin = [abs(group[0][0] - group[1][0]) for group in scored]
        status = ("数据不足或不可判定" if min(r["n"] for group in parts for r in group) < 5 else
                  "对队列定义明显敏感" if a[0][1] != family or b[0][1] != family or not all(margin) else
                  "方向一致但幅度敏感" if abs(margin[1]-margin[0])/margin[0] > .20 else "两个队列均支持")
        rows_out.append(dict(claim=f"{family}_{metric}_{mode}", strict_result=packed(f"{f}={v}" for v,f in a),
                             provisional_result=packed(f"{f}={v}" for v,f in b), status=status,
                             effect=f"与最近家族的中位数差 {margin[0]}→{margin[1]}"))
    for species, family, metric, target, label in (
        ("ALL","SDR368C","exon_count",1,"SDR368C 单外显子中位数"),
        ("ALL","SDR117E","family_architecture_pass",1,"SDR117E 证据模型全部通过 FAR 双域"),
        ("ALL","SDR117E","cofactor_present",0,"SDR117E 未发现 TG…G.G 样基序"),
        ("ALL","SDR368C","cofactor_present",0,"SDR368C 未发现 TG…G.G 样基序"),
    ):
        a, b = (index[c,species,family,metric] for c in ("S", "P"))
        field = "median" if metric == "exon_count" else "proportion"
        status = ("数据不足或不可判定" if min(a["n"],b["n"]) < 5 else "两个队列均支持"
                  if a[field] == b[field] == target else "对队列定义明显敏感")
        rows_out.append(dict(claim=label, strict_result=f"{a[field]} (n={a['n']})", provisional_result=f"{b[field]} (n={b['n']})",
                             status=status, effect=f"{a[field]}→{b[field]}"))
    for species in ("Tdic", "Aet"):
        a,b = (index[c,species,"SDR368C","exon_count"]["frozen_loci"] for c in ("S","P"))
        rows_out.append(dict(claim=f"{species} SDR368C 队列零计数", strict_result=a, provisional_result=b,
                             status="对队列定义明显敏感", effect="零转非零，物种级丢失不可判"))
    a,b = (index[c,"ALL","ALL","unplaced"] for c in ("S","P"))
    delta = b["proportion"] - a["proportion"]
    rows_out.append(dict(claim="四核心家族未定位比例低于 10%", strict_result=a["proportion"], provisional_result=b["proportion"],
                         status="两个队列均支持" if max(a["proportion"], b["proportion"]) < .10 else "对队列定义明显敏感",
                         effect=f"{100*delta:.2f} 个百分点"))
    table("claim_robustness", rows_out)


def main():
    cohort = load("cohort_membership")
    strict = {r[KEY] for r in cohort if is_true(r["in_S"])}
    exclusion(cohort, {r[KEY] for r in cohort} - strict)
    loci = load("locus_features")
    models = unique(load("isoform_features"), model_key)
    domains = unique(load("motif_domain_evidence"), model_key)
    traits = cohort_tables(loci, strict, evidence_models(loci, models, domains))
    pair_models(loci, strict, models, domains, load("motif_occurrences"))
    extreme_audit(loci, models, domains)
    robustness(traits)


if __name__ == "__main__":
    main()
