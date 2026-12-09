"""统一复核七个物种的困难阴性与异构体差异。"""
from collections import Counter
from hashlib import sha256 as hash_bytes
from itertools import combinations

from stage import A1, B1, BT, OUT, ROOT, SDR, SPECIES, RULES, catalog, emit, fasta_records, report, require, tsv, indexed, relative
from evidence import (ADMITTED, RANK, admitted_families, grouping, iso_model, joined, original, present,
                      read_domains, read_hits, read_pfam_layers, representatives, translations, yes)
from classify_species import homology
from inputs import pfam
from phase02b_benchmark import compatible


AUDIT = OUT/"audit"
PANEL = SDR/"phase02c/benchmark/hard_negative_panel.tsv"


def marker(name):
    """Phase 03A.1 已接受的有特征竞争域的阴性对照。"""
    name = name.lower()
    for model, keywords in (
        ("PF00107",("cinnamyl alcohol","sinapyl alcohol","alcohol dehydrogenase")),
        ("PF00056",("malate dehydrogenase","lactate dehydrogenase")),
        ("PF00248",("aldo-keto","chalcone reductase")),
    ):
        if any(word in name for word in keywords):
            return model
    return None


def best(hits):
    return max(hits,key=lambda h:(h["bitscore"],-h["evalue"],h["query_id"]),default={})


def negative_isoform(row, pos, neg, supplemental, domains, panel):
    qualified = best(h for h in pos if homology(h))
    positive_bits = qualified.get("bitscore",0.0)
    strong = [h for h in supplemental if homology(h) and h["bitscore"]>=positive_bits+RULES["homology_score_margin"]]
    pairs = [(h,d) for h in strong for d in domains if d["passed"] and
             d["model"].split(".")[0]==marker(panel[h["query_id"]]["protein_name"]) and
             d["hmm_coverage"]>=RULES["competing_hmm_coverage"] and compatible(d,h,("sstart","send"))]
    h,d = max(pairs, key=lambda pair:(pair[0]["bitscore"],pair[1]["domain_bits"],pair[0]["query_id"]),default=({},{}))
    rival = best(strong or supplemental)
    v03_negative = best(neg)
    positive = bool(qualified) or yes(row["far_architecture"]) or row["identity_status"] in ADMITTED or any(
        present(row[k]) for k in ("core_pfam","broad_pfam","accepted_family_hmms"))
    return dict(protein_id=row["protein_id"],transcript_id=row["transcript_id"],direct_candidate=yes(row["direct_candidate"]),
                original_isoform_status=row["identity_status"],original_family=row["family_call"],qualified_sdr=qualified.get("query_id","NA"),
                qualified_sdr_bits=qualified.get("bitscore","NA"),positive_sdr_evidence=positive,
                best_original_negative=v03_negative.get("query_id","NA"),best_original_negative_bits=v03_negative.get("bitscore","NA"),
                best_supplemental_negative=rival.get("query_id","NA"),best_supplemental_bits=rival.get("bitscore","NA"),
                supplemental_dominant=bool(strong),competing_pfam=row["competing_pfam"],concordant_competing_pfam=d.get("model","NA"),
                competing_domain_bounds=f"{d['protein_from']}-{d['protein_to']}" if d else "NA",
                concordant_negative=h.get("query_id","NA"),concordant_negative_bounds=f"{h['sstart']}-{h['send']}" if h else "NA",
                concordant_negative_coverage=d.get("hmm_coverage","NA"),concordant_negative_bits=h.get("bitscore","NA"),
                negative_gain=h["bitscore"]-positive_bits if h else "NA",concordant_non_sdr=bool(pairs) and not positive,
                far_pair=yes(row["far_architecture"]))


def negative_verdict(status, isoforms):
    direct = [r for r in isoforms if r["direct_candidate"]]
    opposing = any(r["positive_sdr_evidence"] for r in isoforms)
    explicit = bool(direct) and not opposing and all(r["concordant_non_sdr"] for r in direct)
    if explicit and status == "ambiguous":
        return "rejected","all_direct_isoforms_concordant_non_sdr_and_no_positive"
    if opposing:
        return status,"retained_due_to_same_or_other_isoform_sdr_support"
    return status,"unresolved_negative_or_competing_domain"


def negative_audit():
    panel = indexed(tsv(PANEL),"panel_id")
    historic_ta = indexed(tsv(A1/"hard_negative_audit.tsv"),"gene_id")
    results, details, changes, queue = [], [], [], []
    tallies = []
    for sid in SPECIES:
        phase,gene_path,iso_path,genes,isoforms = original(sid)
        domains = read_domains(sid)
        (pos,neg,supp),blasts = read_hits(sid)
        considered = Counter()
        for gid, locus in genes.items():
            candidates = isoforms[gid]
            evaluated = [negative_isoform(r,pos[r["protein_id"]],neg[r["protein_id"]],supp[r["protein_id"]],
                                         domains[r["protein_id"]],panel) for r in candidates]
            prior = historic_ta.get(gid,{}) if sid=="Ta" else {}
            previous_flag = yes(locus.get("supplemental_concordant_review"))
            if not (prior or previous_flag or any(r["supplemental_dominant"] or present(r["competing_pfam"])
                                                for r in evaluated)):
                continue
            previous = locus["identity_status"]
            audited, reason = negative_verdict(previous,evaluated)
            counts = Counter(r["concordant_non_sdr"] for r in evaluated if r["direct_candidate"])
            row = dict(species=sid,gene_id=gid,original_status=previous,audited_status=audited,
                       phase03a1_status=prior.get("audited_status","NA"), historical_b1_concordant=previous_flag,
                       direct_isoforms=sum(counts.values()),consistent_negative_direct_isoforms=counts[True],
                       sdr_supported_isoforms=sum(r["positive_sdr_evidence"] for r in evaluated),
                       dominant_negative_isoforms=sum(r["supplemental_dominant"] for r in evaluated),
                       competition_proteins=joined(r["protein_id"] for r in evaluated if
                           r["supplemental_dominant"] or present(r["competing_pfam"])),
                       fusion_flag=any(yes(r.get("possible_fusion_flag")) or r.get("model_integrity")=="possible_fusion"
                                       for r in candidates),
                       reason=reason,review_status="resolved_non_sdr_programmatically" if audited=="rejected" else "unresolved",
                       source_phase=phase,source_file=relative(gene_path),source_isoforms=relative(iso_path),
                       source_blast=";".join(blasts),source_domains=";".join(read_pfam_layers(sid)),
                       blast_search_scope="Ta_candidate_subset_supplemental" if sid=="Ta" else "full_proteome")
            results.append(row)
            details.extend(dict(species=sid,gene_id=gid,**r) for r in evaluated)
            if previous != audited:
                changes.append(row)
            considered["queued"] += 1
            considered["rejected"] += audited=="rejected"
            considered["historical_b1_concordant"] += previous_flag
            considered["historical_ta_comparable"] += bool(prior)
            considered["historical_ta_disagreement"] += bool(prior) and prior["audited_status"]!=audited
            if row["review_status"]=="unresolved":
                queue.append(dict(species=sid,gene_id=gid,reason=reason,review_type="hard_negative",human_review="pending",
                                  evidence_file=relative(AUDIT/"hard_negative_audit.tsv")))
        tallies.append(dict(species=sid,**{k:considered[k] for k in ("queued","rejected","historical_b1_concordant",
               "historical_ta_comparable","historical_ta_disagreement")}))
        print(f"{sid} 困难阴性统一复核 {considered['queued']} 座，排除 {considered['rejected']} 座",flush=True)
    emit(AUDIT/"hard_negative_review_queue.tsv",results)
    emit(AUDIT/"hard_negative_audit.tsv",results)
    emit(AUDIT/"hard_negative_isoform_evidence.tsv",details)
    emit(AUDIT/"classification_changes.tsv",changes,list(results[0]))
    emit(AUDIT/"hard_negative_summary.tsv",tallies)
    table = "\n".join(f"| {r['species']} | {r['queued']} | {r['rejected']} | {r['historical_b1_concordant']} | "
                      f"{r['historical_ta_comparable']} | {r['historical_ta_disagreement']} |" for r in tallies)
    report("Cross_Species_Negative_Audit_Report",f"""# 七物种困难阴性同口径复核

| 物种 | 复核基因座 | 审计 rejected | B-1 同区段标记座 | A.1 历史可对账座 | A.1 判定差异 |
|---|---:|---:|---:|---:|---:|
{table}

按 Phase 03A.1 的条件对七物种排队。所有直接检出异构体都必须具备达到原同源阈值的优势非 SDR HSP，且与通过 GA 和覆盖门槛的对应竞争域在同一蛋白区域重叠。任一异构体具有通过条件的正同源、SDR GA 域、家族 HMM、FAR 配对或接纳状态时，保留原判和冲突记录。融合预警与远端竞争域单列。审计叠加只将满足全部条件的 ambiguous 座改为 rejected。

普通小麦的补充阴性检索目标为全部候选座的异构体，其它六种用全蛋白组目标库。普通小麦原阳性查询集合与 Phase 03B-1 相差一个参考交换，v0.3 阴性和补充阴性集合的查询 ID 一致。保留证据范围差异及原始判定。以上是自动证据审计，独立人工及实验验证待完成。

[基因座审计](../audit/hard_negative_audit.tsv) · [逐异构体同区域证据](../audit/hard_negative_isoform_evidence.tsv) · [变更记录](../audit/classification_changes.tsv)
""")
    return queue


def profile(rows):
    return joined(f"{r['model']}:{r['protein_from']}-{r['protein_to']}:{r['hmm_coverage']:.4f}"
                  for r in rows if r["passed"])


def isoform_audit(queue):
    from Bio.Align import PairwiseAligner
    target = {k: r for r in tsv(BT/"comparison/manual_review_queue.tsv") if r["priority"]=="high"
              for k in [(r["species"],r["gene_id"])]}
    old_conflicts = {(r["species"],r["gene_id"]) for r in tsv(BT/"comparison/family_assignment_discordance.tsv")
                     if r["strategy"]=="A"}
    require(len(target)==72 and len(old_conflicts)==7, "历史救援或冲突位点的实测清单变化")
    catalog_rows = catalog()
    models = pfam()
    rescue, conflicts, differences = [], [], []
    aligner = PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
    for sid in SPECIES:
        phase,gene_path,iso_path,genes,isoforms = original(sid)
        domains = read_domains(sid)
        (pos,neg,supp), _ = read_hits(sid)
        reps = representatives(sid)
        protein_ids = {r["protein_id"] for rows in isoforms.values() for r in rows}
        cds_qc = translations(sid,protein_ids)
        require(protein_ids <= cds_qc.keys(),f"{sid} 缺少候选蛋白翻译审核")
        proteins = {h[0]:s for h,s in fasta_records(ROOT/catalog_rows[sid]["files"]["protein"]) if h[0] in protein_ids}
        require(proteins.keys()==protein_ids,f"{sid} 蛋白 FASTA 回溯不完整")
        for gid, rows in isoforms.items():
            rep = reps[gid]["protein_id"]
            rep_evidence = next((r for r in rows if r["protein_id"]==rep),{})
            rep_status = rep_evidence.get("identity_status","not_candidate")
            nonreps = [r for r in rows if r["protein_id"]!=rep and r["identity_status"] in ADMITTED]
            historical = target.get((sid,gid))
            families = admitted_families(rows)
            non_rep_only = rep_status not in ADMITTED and bool(nonreps)
            if len(rows)>1 and (non_rep_only or len(families)>1 or any(r["identity_status"]!=rep_status or
                    r["family_call"]!=rep_evidence.get("family_call","NA") or profile(domains[r["protein_id"]])!=profile(domains[rep])
                    for r in rows if r["protein_id"]!=rep)):
                differences.append(dict(species=sid,gene_id=gid,representative_protein=rep,representative_status=rep_status,
                          representative_family=rep_evidence.get("family_call","NA"),original_status=genes[gid]["identity_status"],
                          nonrepresentative_admitted=joined(r["protein_id"] for r in nonreps),
                          representative_misses_admitted=non_rep_only,isoform_family_conflict=len(families)>1,
                          families=joined(families),source_file=relative(iso_path)))
            if historical:
                require(set(historical["admitted_alternative_proteins"].split(";")) <= {r["protein_id"] for r in nonreps},
                        f"历史救援无法按异构体回查：{sid}/{gid}")
            if historical or non_rep_only:
                for r in nonreps:
                    p=r["protein_id"]
                    support = cds_qc[p]
                    core = any(x["passed"] and x["hmm_coverage"]>=RULES["core_hmm_coverage"] and
                               models.get(x["model"].split(".")[0],{}).get("role")=="core" for x in domains[p])
                    model, flags = iso_model(r,domains[p],RULES,models)
                    rescue.append(dict(species=sid,gene_id=gid,protein_id=p,transcript_id=r["transcript_id"],
                         cds_id=support["cds_fasta_id"],sequence_sha256=hash_bytes(proteins[p]).hexdigest(),
                         representative_protein=rep,representative_status=rep_status,historical_03bt=bool(historical),
                         priority="structure_supported" if core or yes(r["far_architecture"]) else "v03_admitted",
                         identity=r["identity_status"],family=r["family_call"],core_coverage_passed=core,far_pair=yes(r["far_architecture"]),
                         best_sdr_ref=best(pos[p]).get("query_id","NA"),best_sdr_bits=best(pos[p]).get("bitscore","NA"),
                         competing_pfam=r["competing_pfam"],best_non_sdr_ref=best(neg[p]+supp[p]).get("query_id","NA"),
                         domains=profile(domains[p]),family_hmm=r.get("hmm_evidence",r["accepted_family_hmms"]),
                         translation_status=support["translation_status"],cds_integrity=support["cds_status"],
                         model_integrity=model,model_flags=flags,review_basis="programmatic_raw_evidence",
                         human_review="pending",source_file=relative(iso_path)))
                queue.append(dict(species=sid,gene_id=gid,reason="admitted_nonrepresentative_isoform",
                                  review_type="isoform_specific",human_review="pending",
                                  evidence_file=relative(AUDIT/"isoform_specific_member_audit.tsv")))
            if len(families)>1:
                for left,right in combinations(sorted(families),2):
                    x,y = [max((r for r in rows if r["identity_status"] in ADMITTED and r["family_call"]==f),
                               key=lambda r:(RANK[r["identity_status"]],r["protein_id"])) for f in (left,right)]
                    a,b = x["protein_id"],y["protein_id"]
                    seqs = [proteins[p].removesuffix(b"*").decode() for p in (a,b)]
                    comparison = next(iter(aligner.align(*seqs)))
                    counts = comparison.counts()
                    mk = lambda p: profile(domains[p])
                    mx,my = [iso_model(r,domains[p],RULES,models) for r,p in ((x,a),(y,b))]
                    interpretation = ("possible_fusion" if "possible_fusion" in (mx[0],my[0]) else
                        "truncation_or_domain_coverage_difference" if {"suspected_truncated","incomplete_domain"} & {mx[0],my[0]} else
                        "different_domain_architecture_or_alignment" if mk(a)!=mk(b) else "competing_family_assignment")
                    conflicts.append(dict(species=sid,gene_id=gid,historical_03bt=(sid,gid) in old_conflicts,
                         left_protein=a,right_protein=b,left_family=left,right_family=right,left_aa=len(seqs[0]),right_aa=len(seqs[1]),
                         left_status=x["identity_status"],right_status=y["identity_status"],
                         left_domains=mk(a),right_domains=mk(b),left_flags=mx[1],right_flags=my[1],
                         left_hmm=x.get("hmm_evidence",x["accepted_family_hmms"]),right_hmm=y.get("hmm_evidence",y["accepted_family_hmms"]),
                         left_blast=best(pos[a]).get("query_id","NA"),right_blast=best(pos[b]).get("query_id","NA"),
                         identity_fraction=round(counts.identities/comparison.length,6),aligned_columns=comparison.length,
                         coordinates=";".join(",".join(map(str,part)) for part in comparison.coordinates),
                         interpretation=interpretation,review_status="unresolved", source_file=relative(iso_path)))
                queue.append(dict(species=sid,gene_id=gid,reason="admitted_isoforms_disagree_on_family",review_type="isoform_family",
                                  human_review="pending",evidence_file=relative(AUDIT/"isoform_family_conflict_audit.tsv")))
    require({(r["species"],r["gene_id"]) for r in rescue if r["historical_03bt"]}==target.keys(),
            "未完整覆盖历史 72 个异构体救援座")
    require({(r["species"],r["gene_id"]) for r in conflicts if r["historical_03bt"]}==old_conflicts,
            "未完整覆盖历史 7 个家族冲突座")
    emit(AUDIT/"isoform_specific_member_audit.tsv",rescue)
    emit(AUDIT/"isoform_family_conflict_audit.tsv",conflicts)
    emit(AUDIT/"representative_isoform_discordance.tsv",differences)
    emit(AUDIT/"remaining_manual_review_queue.tsv",queue)
    print(f"异构体自动证据复核 {len(rescue)} 条接纳蛋白，{len(conflicts)} 对家族冲突",flush=True)


if __name__ == "__main__":
    isoform_audit(negative_audit())
