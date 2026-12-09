"""基因座、家族、共线组和拷贝槽位逐条对账。"""
from collections import Counter
import re

from audit_common import ADMITTED, archive, check, collect, joined, save, subgenome, unique, values
from genome_qc import best_genomic_locus
from review import STATUS_RANK


STATUSES = ("high_confidence","probable","ambiguous","rejected")
PATTERNS = {
    "syntenic_triad": "triad", "syntenic_dyad": "dyad", "unlinked_singleton": "unlinked_singleton",
    "complex_multicopy": "multicopy_collinear_component", "incomplete_triad_evidence": "incomplete_collinear_component",
    "unplaced": "unplaced",
}
COPY = {
    "possible_missing_annotation": ("genomic_evidence_review", "candidate_annotation_omission"),
    "annotated_homolog_review": ("genomic_evidence_review", "overlaps_existing_annotation_validate_same_copy"),
    "no_qualifying_genomic_hit": ("limited_negative_detection", "no_qualifying_homology_in_searched_window"),
    "partial_genomic_homology_review": ("partial_homology", "subthreshold_collinear_fragment"),
    "assembly_gap_review": ("assembly_limit", "N_rich_window_and_no_qualifying_homology"),
    "no_unique_bilateral_interval": ("unlocalized", "no_unique_two_sided_anchor_interval"),
    "discordant_source_intervals": ("unlocalized_discordant", "source_intervals_disagree_or_do_not_intersect"),
}


def reconcile_candidates():
    sources = archive("final_classification")
    calls = unique(sources, "gene_id")
    union = unique(archive("candidate_union"), "gene_id")
    summary = unique(archive("isoform_summary"), "gene_id")
    proteins = unique(archive("member_evidence"), "protein_id")
    by_gene = collect(proteins.values(), "gene_id")
    check(calls.keys() == union.keys() == summary.keys() == by_gene.keys(), "候选、分类、异构体的基因座集合不同")
    details = []
    for gid,r in calls.items():
        status = r["identity_status"]
        check(status in STATUSES, f"分类标签无效：{gid}")
        admitted = status in ADMITTED
        check(admitted == (r["accepted"] == "True"), f"分类与接纳标志不一致：{gid}")
        check(r["representative_protein"] in {p["protein_id"] for p in by_gene[gid]}, f"代表序列映射不一致：{gid}")
        check({p["protein_id"] for p in by_gene[gid]} == set(values(r["all_protein_ids"])) and
              len(by_gene[gid]) == int(r["protein_isoforms"]), f"异构体索引不一致：{gid}")
        hits = {p["protein_id"] for p in by_gene[gid] if p["direct_candidate"] == "True"}
        ranked = [p["identity_status"] for p in by_gene[gid] if p["protein_id"] in hits]
        accepted_labels = {p["family_call"] for p in by_gene[gid] if p["identity_status"] in ADMITTED} - {"NA", "Unclassified"}
        resolved_family = next(iter(accepted_labels)) if len(accepted_labels) == 1 else "NA"
        check(ranked and max(ranked, key=STATUS_RANK.get) == status and resolved_family == r["family_call"],
              f"逐异构体重放得到不同的基因座身份或家族：{gid}")
        check(hits == set(values(r["protein_ids"])) and len(hits) == int(r["hit_isoforms"]) and
              union[gid]["identity_status"] == status and summary[gid]["identity_status"] == status and
              sum(p["identity_status"] in ADMITTED for p in by_gene[gid]) == int(r["admitted_isoforms"]),
              f"分类或直接命中不一致：{gid}")
        family = r["family_call"]
        kind = ("not_admitted" if not admitted else "unassigned" if family == "NA" else
                "formal_SDR_label" if re.fullmatch(r"SDR\d+[ACEDU]", family) else "historical_reference_label")
        details.append(dict(gene_id=gid, occurrences=1, original_status=status,
            **{s: status == s for s in STATUSES}, admitted=admitted, family=family, family_bucket=kind,
            subgenome=subgenome(r["seqid"]), seqid=r["seqid"], start=r["start"], end=r["end"],
            representative_protein=r["representative_protein"], official_isoforms=len(by_gene[gid]), hit_proteins=len(hits),
            reconciled=True))
    verified = Counter((r["family"],r["original_status"]) for r in details if r["admitted"])
    nominal = unique(archive("family_summary"), "family")
    check({f for f,_ in verified} == nominal.keys(), "历史家族表标签集合不一致")
    for f,r in nominal.items():
        check(verified[f,"high_confidence"] == int(r["high_confidence"]) and verified[f,"probable"] == int(r["probable"]) and
              verified[f,"high_confidence"] + verified[f,"probable"] == int(r["accepted"]), f"家族计数不一致：{f}")
    reject = unique(archive("rejected_members"),"gene_id")
    check(reject.keys() == {r["gene_id"] for r in details if r["rejected"]}, "拒绝基因座集合不一致")
    save("candidate_reconciliation", details)
    return calls


def reconcile_homeologs(calls):
    accepted = {g for g,r in calls.items() if r["identity_status"] in ADMITTED}
    groups = unique(archive("homeolog_groups"), "group_id")
    pair_rows = archive("homeolog_pair_evidence")
    edges = {frozenset((r["gene_a"], r["gene_b"])) for r in pair_rows if r["group_eligible"] == "True"}
    used, details, expected, memberships = set(), [], {}, {}
    for g,r in groups.items():
        pattern = r["pattern"]
        counts = {s: len(values(r[s])) for s in ("A","B","D","unplaced")}
        gids = set()
        for s,n in counts.items():
            for gid in values(r[s]):
                check(gid not in used and gid in accepted and subgenome(calls[gid]["seqid"]) == s,
                      f"重复或不相容的共线组成员：{gid}")
                used.add(gid)
                gids.add(gid)
                details.append(dict(gene_id=gid, group_id=g, original_group_pattern=pattern, audit_group=PATTERNS[pattern],
                    subgenome=s, chromosome=calls[gid]["seqid"], family=calls[gid]["family_call"],
                    component_loci=sum(counts.values()), A=counts["A"], B=counts["B"], D=counts["D"],
                    unplaced=counts["unplaced"], pair_edges=r["edges"], unresolved_partners=r["unresolved_partners"],
                    member_occurrences=1))
        n_edges = sum(e <= gids for e in edges)
        check(n_edges == int(r["edges"]), f"配对边数与组表不一致：{g}")
        expected_pattern = ("unplaced" if counts["unplaced"] else
             "complex_multicopy" if max(counts.values()) > 1 else
             "syntenic_triad" if len(gids)==3 and n_edges==3 else
             "incomplete_triad_evidence" if len(gids)==3 else
             "syntenic_dyad" if len(gids)==2 else "unlinked_singleton")
        check(pattern == expected_pattern, f"组构成与状态不符：{g}")
        memberships.update({member: g for member in gids})
        if pattern in {"syntenic_dyad","unlinked_singleton"}:
            for s in "ABD":
                if not counts[s]:
                    expected[g,s] = gids
    missing = accepted - used
    for gid in sorted(missing):
        details.append(dict(gene_id=gid, original_group_pattern="NA", audit_group="insufficient_unassigned",
                            subgenome=subgenome(calls[gid]["seqid"]), member_occurrences=0))
    check(not missing, f"接纳名单有未分组基因座：{sorted(missing)}")
    check(all(len({memberships[g] for g in e}) == 1 for e in edges),
          "存在跨组件边")
    save("homeolog_group_reconciliation", details)
    return expected


def reconcile_copies(calls, expected):
    rows = unique(archive("homeolog_copy_review"), "window_id")
    interval_rows = archive("homeolog_copy_intervals")
    coarse = {(r["group_id"],r["missing_subgenome"]): r for r in interval_rows}
    check(len(coarse) == len(interval_rows), "原始区间表存在重复槽位")
    hits = collect(archive("homeolog_genomic_hsps"),"window_id")
    check(set(hits) <= set(rows), "有未登记槽位的 HSP")
    details, observed = [], set()
    for slot,r in rows.items():
        axis = r["missing_subgenome"]
        key = r["group_id"],axis
        gids = set(values(r["sources"]))
        check(key not in observed and expected.get(key) == gids, f"槽位重复或来源与同源组不符：{slot}")
        observed.add(key)
        archived = coarse[key]
        check(all(archived[k] == r[k] for k in ("sources","seqid","start","end","flank_pairs","annotated_partners")),
              f"槽位区间两次登记不一致：{slot}")
        state = r["copy_status"]
        screened = r["hsps"] != "NA"
        best, representative, cov = {}, {}, "NA"
        if screened:
            check(archived["copy_status"] == "pending_genomic_check" and len(hits[slot]) == int(r["hsps"]),
                  f"搜索槽位与 HSP 数不一致：{slot}")
            coverage, bits, chain = best_genomic_locus(hits[slot])
            cov = round(coverage,4)
            check(cov == float(r["best_query_coverage"]) and bits == float(r["best_hsp_bits"]), f"最佳 HSP 链不可重现：{slot}")
            if chain:
                check(int(r["genomic_hit_start"]) == min(int(h["genome_start"]) for h in chain) and
                      int(r["genomic_hit_end"]) == max(int(h["genome_end"]) for h in chain), f"最佳 HSP 区间不一致：{slot}")
                best = max(chain, key=lambda h: float(h["bitscore"]))
                representative = best
            elif hits[slot]:
                representative = max(hits[slot], key=lambda h: float(h["bitscore"]))
            recomputed = (("annotated_homolog_review" if r["gff_genes_overlapping_hit"] != "NA" else "possible_missing_annotation")
                         if coverage >= 0.6 else "partial_genomic_homology_review" if chain else
                         "assembly_gap_review" if float(r["n_fraction"]) >= 0.05 else "no_qualifying_genomic_hit")
            check(state == recomputed, f"槽位状态无法重现：{slot}")
        else:
            check(not hits[slot] and state == archived["copy_status"], f"未搜索槽位与区间登记不一致：{slot}")
        grade, interpretation = COPY[state]
        if best:
            coordinate = f"{r['seqid']}:{r['genomic_hit_start']}-{r['genomic_hit_end']}"
            coverage = cov
        elif representative:
            coordinate = f"{r['seqid']}:{representative['genome_start']}-{representative['genome_end']}"
            coverage = round((int(representative["qend"])-int(representative["qstart"])+1)/int(representative["qlen"]), 4)
        else:
            coordinate, coverage = "NA", "NA"
        details.append(dict(slot_id=slot, group_id=key[0], source_gene_id=joined(sorted(gids)),
            source_subgenome=joined(subgenome(calls[g]["seqid"]) for g in sorted(gids)),
            expected_missing_subgenome=axis, genomic_search_status="searched" if screened else "unlocalized",
            best_hit=representative.get("qseqid","NA"), hit_identity=representative.get("pident","NA"),
            hit_identity_scope="best_chain_HSP" if best else "best_unqualified_raw_HSP" if representative else "NA",
            best_hit_evalue=representative.get("evalue","NA"), query_coverage=coverage,
            qualifying_chain_query_coverage=cov, genomic_coordinate=coordinate,
            expected_interval=f"{r['seqid']}:{r['start']}-{r['end']}" if r["seqid"]!="NA" else "NA",
            existing_gene_overlap=r["gff_genes_overlapping_hit"], anchor_intervals=r["flank_pairs"],
            genome_n_fraction=r["n_fraction"], hsp_count=r["hsps"],
            original_slot_status=state, evidence_level=grade, final_interpretation=interpretation,
            confirmed_gene_loss=False))
    check(observed == expected.keys() == coarse.keys(), "实际拷贝槽位与组表推导集合不同")
    save("copy_slot_reconciliation", details)
    return details


if __name__ == "__main__":
    loci = reconcile_candidates()
    expect = reconcile_homeologs(loci)
    copies = reconcile_copies(loci, expect)
    print(f"对账完成：{len(loci)} 个候选座，{len(copies)} 个拷贝槽位", flush=True)
