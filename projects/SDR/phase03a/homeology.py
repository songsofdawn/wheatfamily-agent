"""用蛋白同源、两侧共线锚点和 CDS 区分同源组与复制。"""
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv

from Bio.Align import PairwiseAligner

from classify import ADMITTED, emit, gff_positions, paths
from search import MAP, OUT, fasta_records, table
from synteny_search import SUBGENOMES, SYN, subgenome


WINDOW = 12


@dataclass(slots=True)
class Hit:
    target: str
    identity: float
    coverage: float
    bits: float


def protein_hits(groups, admitted, chroms):
    top = {}
    focal = defaultdict(list)
    for sg in (*SUBGENOMES, "unplaced"):
        with (SYN / f"{sg}.tsv").open(encoding="utf-8", newline="") as handle:
            for q, s, ident, qlen, slen, qs, qe, ss, se, _, bits in csv.reader(handle, delimiter="\t"):
                if q == s:
                    continue
                coverage = min((int(qe) - int(qs) + 1) / int(qlen), (int(se) - int(ss) + 1) / int(slen))
                identity = float(ident)
                if identity < 50 or coverage < 0.60:
                    continue
                hit = Hit(s, identity, coverage, float(bits))
                if (q in admitted or s in admitted) and (s in groups or q in groups):
                    focal[q, sg].append(hit)
                if (sg in SUBGENOMES and subgenome(chroms[q]) != sg and
                        identity >= 65 and coverage >= 0.70):
                    key = (q, sg)
                    best = top.get(key)
                    if best is None or hit.bits > best.bits:
                        top[key] = hit
                    elif hit.bits == best.bits:
                        top[key] = Hit("", best.identity, best.coverage, best.bits)
    return top, focal


def lis(points, direction):
    paths = []
    for point in points:
        previous = [chain for chain in paths if (point[1] - chain[-1][1]) * direction > 0]
        paths.append(max(previous, key=len, default=[]) + [point])
    return max(paths, key=len, default=[])


def compatible_chain(points, orientation, left_bound, right_bound):
    left = lis([p for p in points if p[0] < 0 and p[1] * orientation < left_bound], orientation)
    right = lis([p for p in points if p[0] > 0 and p[1] * orientation > right_bound], orientation)
    return left, right


def anchors_for(gid, target_sg, ordered, index, chroms, reciprocal):
    chrom = chroms[gid]
    if subgenome(chrom) == "unplaced":
        return {}
    rank = index[gid]
    by_chrom = defaultdict(list)
    for neighbor in ordered[chrom][max(0, rank-WINDOW):rank+WINDOW+1]:
        target = reciprocal.get((neighbor, target_sg))
        if neighbor == gid or not target:
            continue
        by_chrom[chroms[target]].append((index[neighbor]-rank, index[target], neighbor, target))
    return by_chrom


def local_evidence(points, rank):
    points = [p for p in points if 0 < abs(p[1] - rank) <= WINDOW]
    chains = [(orientation, *compatible_chain(points, orientation, orientation * rank, orientation * rank))
              for orientation in (1, -1)]
    return max(chains, key=lambda r: (min(len(r[1]), len(r[2])), len(r[1]) + len(r[2])))


def expected_interval(by_chrom, genes):
    candidates = []
    for chrom, points in by_chrom.items():
        for first in (p for p in points if p[0] < 0):
            for last in (p for p in points if p[0] > 0 and p[1] != first[1]):
                direction = 1 if last[1] > first[1] else -1
                if abs(last[1] - first[1]) > 2 * WINDOW:
                    continue
                mid = (first[1] + last[1]) / 2
                nearby = [p for p in points if abs(p[1] - mid) <= 2 * WINDOW]
                left = lis([p for p in nearby if p[0] <= first[0] and (p[1] - first[1]) * direction <= 0], direction)
                right = lis([p for p in nearby if p[0] >= last[0] and (p[1] - last[1]) * direction >= 0], direction)
                if len(left) < 2 or len(right) < 2:
                    continue
                lo, hi = sorted((first, last), key=lambda p: p[1])
                start, end = genes[lo[3]]["end"] + 1, genes[hi[3]]["start"] - 1
                if end < start:
                    continue
                distance = abs(first[0]) + abs(last[0]) + abs(first[1] - last[1])
                score = (min(len(left), len(right)), len(left) + len(right), -distance)
                candidates.append((score, chrom, start, end, lo[3], hi[3]))
    if not candidates:
        return None
    best_score = max(r[0] for r in candidates)
    best = sorted({r[1:] for r in candidates if r[0] == best_score})
    return best[0] if len(best) == 1 else None


def main():
    inputs = paths()
    genes, _ = gff_positions(inputs["gff3"])
    loci = {r["gene_id"]: r for r in table(OUT / "Ta_SDR_final_classification.tsv")}
    reps = {r["gene_id"]: r for r in table(SYN / "representatives.tsv")}
    admitted = {gid for gid, r in loci.items() if r["identity_status"] in ADMITTED}
    chroms = {gid: r["seqid"] for gid, r in reps.items()}
    ordered = defaultdict(list)
    for gid, chrom in chroms.items():
        ordered[chrom].append(gid)
    index = {}
    for chrom, gids in ordered.items():
        gids.sort(key=lambda g: (genes[g]["start"], genes[g]["end"], g))
        index.update({gid: rank for rank, gid in enumerate(gids)})
    top, focal = protein_hits(loci, admitted, chroms)
    reciprocals = {}
    for (gid, sg), hit in top.items():
        reverse = top.get((hit.target, subgenome(chroms[gid])))
        if reverse and reverse.target == gid:
            reciprocals[gid, sg] = hit.target
    anchors = {}
    pair_rows = {}
    duplicates = {}
    for gid in sorted(admitted):
        sg = subgenome(chroms[gid])
        for target_sg in (*SUBGENOMES, "unplaced"):
            other = anchors_for(gid, target_sg, ordered, index, chroms, reciprocals)
            anchors[gid, target_sg] = other
            for hit in focal[gid, target_sg]:
                target = hit.target
                key = tuple(sorted((gid, target)))
                if sg == target_sg:
                    if sg in SUBGENOMES and target in loci and chroms[gid] == chroms[target] and abs(index[gid] - index[target]) <= 10:
                        duplicates[key] = dict(gene_a=key[0], gene_b=key[1], seqid=chroms[gid],
                            gene_rank_distance=abs(index[gid] - index[target]), protein_identity=hit.identity,
                            protein_coverage=hit.coverage, pattern="tandem_candidate" if abs(index[gid]-index[target])==1 else "proximal_duplicate_candidate")
                    continue
                if sg == "unplaced" or target_sg == "unplaced":
                    continue
                direction, left, right = local_evidence(other.get(chroms[target], []), index[target])
                if target not in loci and min(len(left), len(right)) < 2:
                    continue
                previous = pair_rows.get(key)
                if previous and (previous["bilateral_min"], previous["anchor_count"]) >= (min(len(left), len(right)), len(left) + len(right)):
                    continue
                pair_rows[key] = dict(gene_a=gid, gene_b=target, chromosome_a=chroms[gid], chromosome_b=chroms[target],
                    start_a=genes[gid]["start"], end_a=genes[gid]["end"], start_b=genes[target]["start"],
                    end_b=genes[target]["end"], protein_identity=hit.identity, protein_coverage=hit.coverage,
                    protein_bits=hit.bits, orientation="parallel" if direction == 1 else "inverted",
                    anchor_count=len(left)+len(right), bilateral_min=min(len(left), len(right)),
                    left_anchor_pairs=";".join(f"{p[2]}={p[3]}" for p in left) or "NA",
                    right_anchor_pairs=";".join(f"{p[2]}={p[3]}" for p in right) or "NA",
                    reciprocal_protein_best=reciprocals.get((gid,target_sg)) == target)
    qualified = [r for r in pair_rows.values() if r["bilateral_min"] >= 2]
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1)
    def representative(gid):
        return loci.get(gid, {}).get("representative_protein", reps[gid]["protein_id"])

    pids = {representative(r[k]) for r in qualified for k in ("gene_a", "gene_b")}
    mapped = {r["protein_fasta_id"]: r["cds_fasta_id"] for r in table(MAP) if r["protein_fasta_id"] in pids}
    wanted = set(mapped.values())
    cds = {h[0]: s for h, s in fasta_records(inputs["cds"]) if h[0] in wanted}
    graph = defaultdict(set)
    cross_review = defaultdict(set)
    for r in qualified:
        a, b = r["gene_a"], r["gene_b"]
        left, right = (cds[mapped[representative(g)]] for g in (a, b))
        # 先筛长度覆盖，避免对异常长融合或严重截短执行无信息的全局对齐。
        ratio = min(len(left), len(right)) / max(len(left), len(right))
        r["cds_length_ratio"] = round(ratio, 4)
        counts = aligner.align(left.decode("ascii"), right.decode("ascii"))[0].counts() if ratio >= 0.60 else None
        r["cds_global_identity"] = round(counts.identities / (counts.identities + counts.mismatches + counts.gaps), 4) if counts else "NA"
        cds_ok = counts is not None and r["cds_global_identity"] >= 0.65
        fa, fb = (loci.get(g, {}).get("family_call", "NA") for g in (a, b))
        family_ok = fa in {"NA", fb} or fb == "NA"
        accepted = a in admitted and b in admitted
        r["group_eligible"] = cds_ok and family_ok and accepted
        r["reason"] = ("eligible" if r["group_eligible"] else
                       "outside_sdr_union" if a not in loci or b not in loci else
                       "candidate_status_review" if not accepted else
                       "conflicting_family" if not family_ok else "cds_review")
        if r["group_eligible"]:
            graph[a].add(b)
            graph[b].add(a)
        else:
            cross_review[a].add(b)
            cross_review[b].add(a)
    emit("Ta_SDR_homeolog_pair_evidence.tsv", (pair_rows[k] for k in sorted(pair_rows)),
         """gene_a gene_b chromosome_a chromosome_b start_a end_a start_b end_b protein_identity protein_coverage
         protein_bits orientation anchor_count bilateral_min left_anchor_pairs right_anchor_pairs reciprocal_protein_best
         cds_length_ratio cds_global_identity group_eligible reason""".split())
    emit("Ta_SDR_duplicate_candidates.tsv", (duplicates[k] for k in sorted(duplicates)),
         "gene_a gene_b seqid gene_rank_distance protein_identity protein_coverage pattern".split())
    seen, output = set(), []
    windows = []
    for gid in sorted(admitted):
        if gid in seen:
            continue
        component, pending = set(), [gid]
        while pending:
            member = pending.pop()
            if member not in component:
                component.add(member)
                pending.extend(graph[member] - component)
        seen.update(component)
        buckets = defaultdict(list)
        for member in sorted(component):
            buckets[subgenome(chroms[member])].append(member)
        counts = [len(buckets[s]) for s in SUBGENOMES]
        edges = sum(len(graph[g]) for g in component) // 2
        if buckets["unplaced"]:
            state = "unplaced"
        elif counts == [1, 1, 1] and edges == 3:
            state = "syntenic_triad"
        elif max(counts) > 1:
            state = "complex_multicopy"
        elif len(component) == 3:
            state = "incomplete_triad_evidence"
        elif len(component) == 2:
            state = "syntenic_dyad"
        else:
            state = "unlinked_singleton"
        group_id = f"TaHG{len(output)+1:05d}"
        output.append(dict(group_id=group_id, pattern=state, A=";".join(buckets["A"]) or "NA",
                           B=";".join(buckets["B"]) or "NA", D=";".join(buckets["D"]) or "NA",
                           unplaced=";".join(buckets["unplaced"]) or "NA", edges=edges,
                           family=";".join(sorted({loci[g]["family_call"] for g in component} - {"NA"})) or "NA",
                           unresolved_partners=";".join(sorted(set.union(*(cross_review[g] for g in component)))) or "NA"))
        if state not in {"syntenic_dyad", "unlinked_singleton"}:
            continue
        for target_sg in SUBGENOMES:
            if buckets[target_sg]:
                continue
            inferred = {g: expected_interval(anchors[g, target_sg], genes) for g in sorted(component)}
            found = {g: interval for g, interval in inferred.items() if interval is not None}
            row = dict(group_id=group_id, missing_subgenome=target_sg, sources=";".join(sorted(component)),
                       copy_status="no_unique_bilateral_interval")
            if found:
                chr_set = {interval[0] for interval in found.values()}
                start = max(r[1] for r in found.values())
                end = min(r[2] for r in found.values())
                if len(chr_set) != 1 or end < start:
                    row["copy_status"] = "discordant_source_intervals"
                else:
                    chrom = next(iter(chr_set))
                    row.update(seqid=chrom, start=start, end=end,
                               flank_pairs=";".join(f"{g}={r[3]},{r[4]}" for g, r in found.items()),
                               annotated_partners=";".join(sorted({s for g in component for s in cross_review[g]
                                   if chroms[s] == chrom and genes[s]["start"] <= end and genes[s]["end"] >= start})) or "NA",
                               copy_status="pending_genomic_check")
            windows.append(row)
    emit("Ta_SDR_homeolog_groups.tsv", output)
    emit("Ta_SDR_homeolog_copy_intervals.tsv", windows,
         "group_id missing_subgenome sources seqid start end flank_pairs annotated_partners copy_status".split())
    print("亚基因组分组", Counter(r["pattern"] for r in output), flush=True)


if __name__ == "__main__":
    main()
