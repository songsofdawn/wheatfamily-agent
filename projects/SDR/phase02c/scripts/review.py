"""按 v0.3 暂定规则独立汇总已有异构体搜索证据。"""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

from common_c import B, OUT, flag, present, read_tsv, write_tsv
from methods import joined, one
from screen import CFG


STATUS_RANK = {"high_confidence":3,"probable":2,"ambiguous":1,"rejected":0}


def decision(row):
    status = row["status"]
    accepted = status in CFG["classification"]["admission_statuses"]
    switched = flag(row.get("improved_phylogeny")) and not accepted
    if switched:
        if row.get("phylogeny_status") != "supported" or present(row.get("competing_pfam")) or status=="rejected":
            raise ValueError(f"局部树晋级证据冲突 {row['protein_id']}")
        status = "probable"
    if status not in STATUS_RANK:
        raise ValueError(f"未知证据状态 {status}")
    family = row["phylogeny_family"] if row.get("phylogeny_status")=="supported" else row.get("family","NA")
    candidate = any(flag(row.get(m)) for m in ("legacy_multi_pfam","expanded_legacy_rule",
                    "improved_combined","improved_phylogeny","far_architecture")) or any(present(row.get(k))
                    for k in ("core_pfam","broad_pfam","accepted_family_hmms","positive_query"))
    review = (candidate and status == CFG["classification"]["unresolved_status"]) or (
              status in CFG["classification"]["admission_statuses"] and
              (not present(family) or row.get("integrity","NA") not in {"NA","no_detected_disruption"}))
    return dict(candidate_discovery=candidate, identity_status=status, family_call=family,
                accepted=status in CFG["classification"]["admission_statuses"],
                review_required=review, sequence_integrity=row.get("integrity","NA"),
                reasons=row.get("reasons","NA"), tree_membership_upgrade=switched)


def summarize(rows):
    grouped = defaultdict(list)
    for r in rows:
        record = {k:r[k] for k in ("protein_id","transcript_id","gene_id")} | decision(r)
        grouped[r["scope"],r["gene_id"]].append(record)
    for (sid,gid), rs in sorted(grouped.items()):
        chosen = max(rs,key=lambda r:(STATUS_RANK[r["identity_status"]],
                                      r["sequence_integrity"]=="no_detected_disruption",r["protein_id"]))
        accepted = [r for r in rs if r["accepted"]]
        family = one(r["family_call"] for r in accepted)
        yield dict(species=sid,gene_id=gid,protein_ids=joined(r["protein_id"] for r in rs),
                   transcript_ids=joined(r["transcript_id"] for r in rs),
                   representative_protein=chosen["protein_id"],identity_status=chosen["identity_status"],
                   accepted=bool(accepted),family_call=family,candidate_discovery=any(r["candidate_discovery"] for r in rs),
                   sequence_integrity=chosen["sequence_integrity"],review_required=any(r["review_required"] for r in rs) or
                   (bool(accepted) and family=="NA"),reasons=joined(r["reasons"] for r in rs))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--evidence",type=Path,default=B / "benchmark/sdr_member_evidence.tsv")
    parser.add_argument("--output",type=Path,default=OUT / "benchmark/provisional_locus_decisions.tsv")
    args = parser.parse_args()
    result = list(summarize(read_tsv(args.evidence)))
    if not result:
        raise SystemExit("证据表为空")
    write_tsv(args.output,list(result[0]),result)
