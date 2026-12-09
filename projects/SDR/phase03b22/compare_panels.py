"""逐座及逐异构体比较三套面板和 Phase 03B-2.1 历史叠加。"""
from collections import Counter, defaultdict

from replay_panels import MODES, OUT, PRIOR, REPLAY, SPECIES, dump, emit, indexed, require, tsv
from evidence import ADMITTED, joined, yes


COMPARISON = REPLAY/"comparison"
PAIRS = (("baseline","primary"),("baseline","control"),("primary","control"))
GENE_FIELDS = ("candidate","raw_identity","audited_identity","raw_family","formal_family","family_confidence",
               "isoform_family_conflict","competing_family_evidence","best_positive","best_supplemental",
               "dominant_hard_negative_proteins","concordant_non_sdr_proteins")
ISO_FIELDS = ("identity_status","family_call","family_level","direct_candidate","best_positive","qualified_positive",
              "best_supplemental","supplemental_dominant","concordant_competing_pfam","concordant_non_sdr",
              "phylogeny_status","phylogeny_family","phylogeny_support")


def nested(rows, keys):
    data=defaultdict(dict)
    for row in rows:
        key=tuple(row[k] for k in keys)
        mode=row["panel"]
        require(mode not in data[key], f"重复面板结果 {key}/{mode}")
        data[key][mode]=row
    require(all(m.keys()==MODES.keys() for m in data.values()), "三套面板对比的复核范围不同")
    return data


def changed(values, a, b, fields):
    return [field for field in fields if values[a][field]!=values[b][field]]


def summarize():
    raw_locus=list(tsv(REPLAY/"locus_panel_evidence.tsv"))
    raw_iso=list(tsv(REPLAY/"isoform_panel_evidence.tsv"))
    genes=nested(raw_locus,("species","gene_id"))
    isoforms=nested(raw_iso,("species","gene_id","protein_id"))
    all_iso=defaultdict(dict)
    for (s,g,p),panels in isoforms.items():
        all_iso[s,g][p]=panels
    summary=[]
    comparisons=[]
    iso_comparisons=[]
    for reference,test in PAIRS:
        counts={species:Counter() for species in SPECIES}
        for (species,gene),panels in sorted(genes.items()):
            a,b=panels[reference],panels[test]
            diffs=changed(panels,reference,test,GENE_FIELDS)
            proteins=all_iso[species,gene]
            affected={p:changed(c,reference,test,ISO_FIELDS) for p,c in proteins.items()}
            iso_change=lambda field:any(field in modifications for modifications in affected.values())
            gains=a["audited_identity"] not in ADMITTED and b["audited_identity"] in ADMITTED
            losses=a["audited_identity"] in ADMITTED and b["audited_identity"] not in ADMITTED
            hneg=any(iso_change(f) for f in ("best_supplemental","supplemental_dominant",
                                           "concordant_competing_pfam","concordant_non_sdr"))
            flags=dict(candidate_changed="candidate" in diffs,raw_identity_changed="raw_identity" in diffs,
                audited_identity_changed="audited_identity" in diffs,admission_gain=gains,admission_loss=losses,
                raw_family_changed="raw_family" in diffs,formal_family_changed="formal_family" in diffs,
                identity_or_family_changed=bool(set(diffs)&{"audited_identity","formal_family"}),
                family_confidence_changed="family_confidence" in diffs,isoform_family_conflict_changed="isoform_family_conflict" in diffs,
                isoform_identity_changed=iso_change("identity_status"),isoform_family_changed=iso_change("family_call"),
                family_competition_changed="competing_family_evidence" in diffs,
                focal_best_positive_changed="best_positive" in diffs,any_isoform_best_positive_changed=iso_change("best_positive"),
                any_isoform_qualified_positive_changed=iso_change("qualified_positive"),
                any_isoform_hard_negative_evidence_changed=hneg,
                any_isoform_tree_evidence_changed=any(iso_change(f) for f in ("phylogeny_status","phylogeny_family","phylogeny_support")))
            comparisons.append(dict(species=species,gene_id=gene,stable_locus_key=a["stable_locus_key"],
                reference=reference,test=test,new_query_hit=a["new_query_hit"],historical_03b21_change=a["historical_03b21_change"],
                modified_locus_fields=joined(diffs),modified_isoform_proteins=joined(p for p,v in affected.items() if v),
                **flags,**{f"{key}_{f}":r[f] for key,r in (("before",a),("after",b)) for f in GENE_FIELDS}))
            count=counts[species]
            count["loci"]+=1
            count.update({k:int(v) for k,v in flags.items()})
            for pid,fields in affected.items():
                if not fields:
                    continue
                rr,tt=proteins[pid][reference],proteins[pid][test]
                iso_comparisons.append(dict(species=species,gene_id=gene,protein_id=pid,transcript_id=rr["transcript_id"],
                    reference=reference,test=test,modified_fields=joined(fields),
                    **{f"{p}_{f}":r[f] for p,r in (("before",rr),("after",tt)) for f in ISO_FIELDS}))
        for sid in SPECIES:
            row=counts[sid]
            summary.append(dict(reference=reference,test=test,species=sid,**row))
        total=Counter()
        for v in counts.values():
            total.update(v)
        summary.append(dict(reference=reference,test=test,species="all",**total))
    emit(COMPARISON/"three_panel_locus_comparison.tsv",comparisons)
    emit(COMPARISON/"three_panel_isoform_changes.tsv",iso_comparisons,
         ["species","gene_id","protein_id","transcript_id","reference","test","modified_fields",
          *(f"{p}_{k}" for p in ("before","after") for k in ISO_FIELDS)])
    emit(COMPARISON/"panel_change_summary.tsv",summary)
    return genes,all_iso,comparisons,summary


def audit_historical(genes, all_iso):
    path=PRIOR/"comparison/changed_loci.tsv"
    historic= {(r["species"],r["gene_id"]):r for r in tsv(path)}
    gene_review = indexed(tsv(PRIOR/"reassessment/ta_unified_gene_assessments.tsv"),"gene_id")
    old_iso = indexed(tsv(PRIOR/"reassessment/ta_unified_isoform_comparison.tsv"),"protein_id")
    output=[]
    for key,old in sorted(historic.items()):
        s,gid=key
        before=gene_review[gid]
        current=genes[key]["control"]
        old_isoforms=all_iso[key]
        previously_affected=set(old["affected_proteins"].split(";"))-{"NA",""}
        require(previously_affected<=old_isoforms.keys(),f"历史变化座的证据异构体缺失 {key}")
        ref_current=[]
        neg_discrepancies=[]
        ref_discrepancies=[]
        id_discrepancies=[]
        for pid,node in old_isoforms.items():
            r=node["control"]
            history=old_iso[pid]
            if r["best_positive"]!=history["after_best_positive_query_id"]:
                ref_discrepancies.append(pid)
            if r["best_supplemental"]!=history["after_best_hard_negative_query_id"]:
                neg_discrepancies.append(pid)
            if r["identity_status"]!=history["after_identity_status"] or r["family_call"]!=history["after_family_call"]:
                id_discrepancies.append(pid)
            if pid in previously_affected:
                ref_current.append(f"{pid}={r['best_positive']}/{r['best_supplemental']}")
        identity_match=current["audited_identity"]==before["audited_identity_status"]
        family_match=current["formal_family"]==before["formal_family"] and current["raw_family"]==before["raw_family"]
        output.append(dict(species=s,gene_id=gid,stable_locus_key=current["stable_locus_key"],
            prior_positive_reference_changed=yes(old["any_isoform_best_positive_changed"]),
            prior_supplemental_negative_changed=yes(old["any_isoform_best_hard_negative_changed"]),
            prior_affected_proteins=old["affected_proteins"],prior_audited_identity=before["audited_identity_status"],
            prior_formal_family=before["formal_family"],control_reproduces_prior_identity=identity_match,
            control_reproduces_prior_family=family_match,control_reproduces_prior_isoform_identity_family=not id_discrepancies,
            control_reproduces_prior_positive_best=not ref_discrepancies,
            control_reproduces_prior_supplemental_best=not neg_discrepancies,
            different_positive_best_proteins=joined(ref_discrepancies),different_supplemental_best_proteins=joined(neg_discrepancies),
            different_isoform_identity_family=joined(id_discrepancies),control_affected_protein_references=joined(ref_current),
            **{f"{mode}_{field}":r[field] for mode,r in genes[key].items() for field in
               ("audited_identity","formal_family","best_positive","best_supplemental","isoform_family_conflict")}))
    emit(COMPARISON/"historical_17_locus_review.tsv",output)
    return output


def flags(genes, all_iso, comparisons, historical):
    reviewed=[]
    weak={}
    for r in tsv(OUT/"new_single_query_hits.tsv"):
        p=(r["species"],r["gene_id"],r["protein_id"])
        if r["shared_291_hit"]=="False" and r["v03_homology_gate"]=="False":
            weak[p]=r
    require(len(weak)==3,"共享基准缺少直接命中的弱同源记录变化")
    for (sid,g,pid),hit in sorted(weak.items()):
        panels=all_iso[sid,g][pid]
        reviewed.append(dict(species=sid,gene_id=g,protein_id=pid,transcript_id=hit["transcript_id"],
            query_id=hit["query_id"],pident=hit["pident"],query_coverage=hit["query_coverage"],target_coverage=hit["target_coverage"],
            evalue=hit["evalue"],bitscore=hit["bitscore"],v03_homology_gate=False,
            **{f"{mode}_{field}":r[field] for mode,r in panels.items() for field in
               ("identity_status","family_call","qualified_positive","core_pfam","family_hmm","far_pair","phylogeny_status")}))
    emit(COMPARISON/"three_unqualified_hits_review.tsv",reviewed)
    self_hit=next(tsv(OUT/"hv_exact_match.tsv"))
    s,g,p=self_hit["species"],self_hit["gene_id"],self_hit["protein_id"]
    panels=all_iso[s,g][p]
    require(panels["primary"]["best_positive"]!="Q42850" and panels["primary"]["qualified_positive"]!="Q42850",
            "大麦精确自匹配进入身份判定")
    emit(COMPARISON/"hv_exact_match_replay_check.tsv",[self_hit | dict(
        included_in_identity_features=False,counted_as_novel_discovery=False,counted_as_independent_validation=False,
        **{f"{mode}_{k}":r[k] for mode,r in panels.items() for k in ("identity_status","family_call","best_positive","qualified_positive")})])
    queue=defaultdict(set)
    for r in comparisons:
        key=(r["species"],r["gene_id"])
        for k in ("candidate_changed","audited_identity_changed","admission_gain","admission_loss","raw_family_changed",
                  "formal_family_changed","family_confidence_changed","isoform_family_conflict_changed","family_competition_changed",
                  "any_isoform_hard_negative_evidence_changed","isoform_identity_changed","isoform_family_changed"):
            if r[k]:
                queue[key].add(k)
    for r in historical:
        if not all(v for k,v in r.items() if k.startswith("control_reproduces_prior_")):
            queue[r["species"],r["gene_id"]].add("historical_control_difference")
    for w in reviewed:
        statuses={w[f"{m}_identity_status"] for m in MODES}
        if statuses & ADMITTED and statuses-ADMITTED:
            queue[w["species"],w["gene_id"]].add("unqualified_hit_with_parallel_identity_change")
    require(all(k in genes for k in queue),"复核队列超出范围")
    emit(COMPARISON/"manual_review_queue.tsv",[
        dict(species=s,gene_id=g,stable_locus_key=genes[s,g]["baseline"]["stable_locus_key"],
             reason=joined(reasons),human_review="pending",**{f"{mode}_{k}":r[k] for mode,r in genes[s,g].items()
                                  for k in ("audited_identity","formal_family","family_confidence")})
        for (s,g),reasons in sorted(queue.items())],
        ["species","gene_id","stable_locus_key","reason","human_review",
         *(f"{mode}_{k}" for mode in MODES for k in ("audited_identity","formal_family","family_confidence"))])
    return queue


def main():
    genes,iso,compare,summary=summarize()
    historical=audit_historical(genes,iso)
    queue=flags(genes,iso,compare,historical)
    dump(COMPARISON/"comparison_receipt.json",dict(status="complete",loci=len(genes),historical_cases=len(historical),
        historical_reproduced=sum(all(v for k,v in r.items() if k.startswith("control_reproduces_prior_")) for r in historical),
        manual_review_loci=len(queue),pairs=[r for r in summary if r["species"]=="all"]))
    print(f"三面板比较完成，{len(genes)} 座，{len(historical)} 个历史复核座，{len(queue)} 座进入人工队列",flush=True)


if __name__=="__main__":
    main()
