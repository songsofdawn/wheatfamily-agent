"""七物种局部共线、同源组和复制候选。"""
import csv
from collections import defaultdict
from itertools import combinations
import json

from Bio import Phylo

from common import A, AUDIT, C, CORE, OUT, RUN, WINDOW, emit, joined, key, members, tsv

DEST = OUT / "04A"


def hit_rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        for q, s, ident, qlen, slen, qs, qe, ss, se, evalue, bits in csv.reader(handle, delimiter="\t"):
            if q != s:
                coverage = min((int(qe)-int(qs)+1)/int(qlen), (int(se)-int(ss)+1)/int(slen))
                yield q, s, float(ident), coverage, float(evalue), float(bits)


def lis(points, direction):
    paths = []
    for point in points:
        previous = [chain for chain in paths if (point[1] - chain[-1][1])*direction > 0]
        paths.append(max(previous, key=len, default=[]) + [point])
    return max(paths, key=len, default=[])


def chains(points, target_rank):
    points = [p for p in points if 0 < abs(p[1] - target_rank) <= WINDOW]
    candidates = []
    for direction in (1, -1):
        left = lis([p for p in points if p[0] < 0 and (p[1]-target_rank)*direction < 0], direction)
        right = lis([p for p in points if p[0] > 0 and (p[1]-target_rank)*direction > 0], direction)
        candidates.append((direction, left, right))
    return max(candidates, key=lambda r: (min(len(r[1]), len(r[2])), len(r[1])+len(r[2])))


def read_search(genes, focus):
    best = {}
    nearby = defaultdict(dict)
    for path in sorted(RUN.glob("*.hits.tsv")):
        if path.name == "focal.hits.tsv":
            continue
        for q, s, ident, cov, _, bits in hit_rows(path):
            if not (genes[q]["placed"] and genes[s]["placed"]):
                continue
            if q in focus and ident >= 35 and cov >= .55:
                nearby[q][s] = (ident, cov, bits)
            if ident < 50 or cov < .70:
                continue
            idx = q, genes[s]["lineage"]
            old = best.get(idx)
            if old is None or bits > old[0]:
                best[idx] = (bits, s)
            elif bits == old[0] and old[1] != s:
                best[idx] = (bits, None)
    return best, nearby


def direct_hits(focal_maps):
    protein_to_gene = {f'{r["species"]}|{r["original_id"]}': gid for group in focal_maps.values()
                       for gid, r in group.items()}
    hits = {}
    protein_hits = {}
    for q, s, ident, cov, evalue, bits in hit_rows(RUN / "focal.hits.tsv"):
        if ident < 35 or cov < .55:
            continue
        protein_hits[tuple(sorted((q,s)))] = ident, round(cov, 4), bits, evalue
        q, s = protein_to_gene.get(q), protein_to_gene.get(s)
        if q is None or s is None or q == s:
            continue
        pair = tuple(sorted((q,s)))
        if pair not in hits or bits > hits[pair][2]:
            hits[pair] = ident, round(cov, 4), bits, evalue
    return hits, protein_hits


def relation(a, b, genes):
    x, y = genes[a], genes[b]
    if x["species"] != y["species"]:
        return "cross_species"
    return "between_subgenomes" if x["lineage"] != y["lineage"] else "within_lineage"


def local_points(a, lineage, order, genes, best, reciprocal=True):
    x = genes[a]
    rank = x["rank"]
    points = defaultdict(list)
    for q in order[x["species"], x["chromosome"]][max(0,rank-WINDOW):rank+WINDOW+1]:
        if q == a:
            continue
        _, target = best.get((q, lineage), (0, None))
        if not target or target == a:
            continue
        if reciprocal and best.get((target, x["lineage"]), (0,None))[1] != q:
            continue
        y = genes[target]
        points[y["chromosome"]].append((genes[q]["rank"]-rank, y["rank"], q, target))
    return points


def anchor_string(points):
    return joined(f"{p[2]}={p[3]}" for p in points)


def pair_evidence(a, b, genes, order, best, old_rows, hit, excluded):
    x, y = genes[a], genes[b]
    orient, l, r = 1, [], []
    source = "DIAMOND_local"
    if x["placed"] and y["placed"]:
        points = local_points(a, y["lineage"], order, genes, best)[y["chromosome"]]
        orient, l, r = chains([p for p in points if p[3]!=b], y["rank"])
    old = old_rows.get((a,b))
    historical = []
    if old and int(old["bilateral_min"]) >= 2:
        for side in ("left","right"):
            pairs = [p.split("=") for p in old[f"{side}_anchor_pairs"].split(";")]
            historical.append([(f"Ta|{q}", f"Ta|{s}") for q,s in pairs
                               if f"Ta|{q}" not in excluded and f"Ta|{s}" not in excluded])
    if historical and min(map(len,historical)) >= 2:
        source = "Phase03A_ABD"
        ol, or_ = historical
        if f'Ta|{old["gene_a"]}' != a:
            ol, or_ = (or_, ol) if old["orientation"] == "inverted" else (ol,or_)
            ol, or_ = [[(s,q) for q,s in pairs] for pairs in (ol,or_)]
        left, right = len(ol), len(or_)
        orient_label = old["orientation"]
        anchors = [joined(f"{q}={s}" for q,s in c) for c in (ol,or_)]
    else:
        left, right = len(l), len(r)
        anchors = list(map(anchor_string, (l,r)))
        orient_label = "parallel" if orient == 1 else "inverted"
    dist = abs(x["rank"]-y["rank"]) if (x["species"],x["chromosome"]) == (y["species"],y["chromosome"]) else None
    bp_dist = max(0, max(x["start"], y["start"]) - min(x["end"], y["end"]) - 1) if dist is not None else None
    kind = relation(a,b,genes)
    # 同染色体区间重叠的邻域不能作为片段复制证据。
    bilateral = min(left,right) >= 2 and (dist is None or dist > 2*WINDOW)
    return dict(gene_a=a, gene_b=b, species_a=x["species"], species_b=y["species"],
                lineage_a=x["lineage"], lineage_b=y["lineage"], chromosome_a=x["chromosome"],
                chromosome_b=y["chromosome"], start_a=x["start"], end_a=x["end"], start_b=y["start"],
                end_b=y["end"], relationship_context=kind, orientation=orient_label if left+right else "NA",
                left_count=left,right_count=right,left_anchors=anchors[0],right_anchors=anchors[1],
                bilateral_support=bilateral, source=source, rank_distance=dist if dist is not None else "NA",
                intergenic_distance_bp=bp_dist if bp_dist is not None else "NA",
                protein_identity=hit[0], protein_bidirectional_coverage=hit[1], protein_bits=hit[2],
                evalue=hit[3], phase03a_group_eligible=old["group_eligible"] if old else "NA",
                phase03a_cds_identity=old["cds_global_identity"] if old else "NA")


def tree_data(family, cohort):
    path = C / family / cohort
    ms = {key(r): r for r in members(family, cohort)}
    ids = {r["tip_id"]: k for k, r in ms.items()}
    tree = Phylo.read(path / "ml.treefile", "newick")
    terminals = {c.name: c for c in tree.get_terminals()}
    distances = {(a,b): tree.distance(terminals[ms[a]["tip_id"]], terminals[ms[b]["tip_id"]])
                 for a,b in combinations(sorted(ms),2)}
    splits = []
    for r in tsv(path / "branch_support.tsv"):
        if r["joint_support_80_95"] == "True":
            sides = [{ids[k] for k in r[s].split("|") if k in ids} for s in ("side_a","side_b")]
            splits.append((r["edge"], *sides))
    return ms, distances, splits


def edge_tree(row, distances, splits, by_lineage):
    a, b = row["gene_a"], row["gene_b"]
    dist = distances[a,b]
    exclusive = [edge for edge, s1,s2 in splits if {a,b} in (s1,s2)]
    def competitors(x, y, line):
        return {g for g in by_lineage[line] if g not in (x,y)
                and distances[tuple(sorted((x,g)))] + 1e-8 < dist
                and any((x in s1 and g in s1 and y in s2) or (x in s2 and g in s2 and y in s1)
                        for _,s1,s2 in splits)}
    alternatives = (competitors(a,b,row["lineage_b"]) | competitors(b,a,row["lineage_a"])
                    if row["lineage_a"] != row["lineage_b"] else set())
    return dict(tree_patristic_distance=round(dist,8), exclusive_dual_support_edges=joined(exclusive),
                tree_closer_supported_competitors=joined(sorted(alternatives)),
                tree_status="closer_competitor_review" if alternatives else
                "exclusive_dual_supported" if exclusive else "no_exclusive_pair_edge")


def components(loci, edges):
    parents = {gene: gene for gene in loci}

    def root(gene):
        while gene != parents[gene]:
            parents[gene] = parents[parents[gene]]
            gene = parents[gene]
        return gene

    for a,b in edges:
        parents[root(b)] = root(a)
    groups = defaultdict(list)
    for g in sorted(loci):
        groups[root(g)].append(g)
    return sorted(groups.values())


def run():
    DEST.mkdir(exist_ok=True)
    genes = {key(r): {**r, **{k:int(r[k]) for k in ("rank","start","end")}, "placed":r["placed"]=="True"}
             for r in tsv(RUN / "coordinates.tsv")}
    order = defaultdict(list)
    for gid, r in genes.items():
        order[r["species"],r["chromosome"]].append(gid)
    focus = {f: {key(r):r for r in members(f,"provisional")} for f in (*CORE, AUDIT)}
    all_targets = set().union(*focus.values())
    best, nearby = read_search(genes, all_targets)
    best = {idx: hit for idx, hit in best.items() if idx[0] not in all_targets and hit[1] not in all_targets}
    hits, exact_hits = direct_hits(focus)
    old_rows = {tuple(sorted((f'Ta|{r["gene_a"]}', f'Ta|{r["gene_b"]}'))):r
                for r in tsv(A / "Ta_SDR_homeolog_pair_evidence.tsv")}
    old_tandem = {tuple(sorted((f'Ta|{r["gene_a"]}', f'Ta|{r["gene_b"]}'))):r
                  for r in tsv(A / "Ta_SDR_duplicate_candidates.tsv")}
    rows, groups, memberships, duplicated, blocks, homeologs, homeolog_groups = [], [], [], [], [], [], []
    for family, focal in focus.items():
        raw = []
        for a,b in combinations(sorted(focal),2):
            if (a,b) not in hits and (a,b) not in old_rows and (a,b) not in old_tandem:
                continue
            old = old_rows.get((a,b))
            hit = hits.get((a,b))
            if hit is None and old:
                hit = float(old["protein_identity"]), float(old["protein_coverage"]), float(old["protein_bits"]), "NA"
            if hit is None:
                t = old_tandem[a,b]
                hit = float(t["protein_identity"]), float(t["protein_coverage"]), "NA", "NA"
            row = pair_evidence(a,b,genes,order,best,old_rows,hit,all_targets)
            row["family"] = family
            raw.append(row)
            if row["bilateral_support"]:
                blocks.append(row.copy())
        for cohort in (("provisional","strict") if family in CORE else ("provisional","evidence_rich")):
            ms, distances, splits = tree_data(family,cohort)
            lines = defaultdict(set)
            for g in ms:
                lines[genes[g]["lineage"]].add(g)
            cohort_rows = [dict(r, cohort=cohort) for r in raw if r["gene_a"] in ms and r["gene_b"] in ms]
            context = defaultdict(set)
            for r in raw:
                if r["bilateral_support"] and r["relationship_context"] == "cross_species":
                    context[r["gene_a"],r["lineage_b"]].add(r["gene_b"])
                    context[r["gene_b"],r["lineage_a"]].add(r["gene_a"])
            cross, ta = [], []
            for r in cohort_rows:
                a,b = r["gene_a"],r["gene_b"]
                pair = tuple(sorted(f'{ms[g]["species"]}|{ms[g]["original_id"]}' for g in (a,b)))
                r["cohort_protein_hit"] = joined(exact_hits.get(pair, ()))
                r.update(edge_tree(r,distances,splits,lines))
                r.update(protein_a=ms[a]["original_id"], protein_b=ms[b]["original_id"])
                kind = r["relationship_context"]
                state = "homology_only"
                if kind == "cross_species" and r["bilateral_support"]:
                    mult = max(len(context[a,r["lineage_b"]]),len(context[b,r["lineage_a"]])) > 1
                    state = "collinear_multicopy_review" if mult else "collinear_orthology_candidate"
                    if r["tree_status"] == "closer_competitor_review":
                        state = "collinear_tree_discordance_review"
                    if state == "collinear_orthology_candidate":
                        cross.append((a,b))
                if kind == "between_subgenomes":
                    state = "homeolog_collinear_candidate" if r["bilateral_support"] else "homeology_unresolved"
                    if r["phase03a_group_eligible"] == "True" and r["bilateral_support"]:
                        state = "homeolog_phase03a_supported"
                    if genes[a]["species"] == "Ta":
                        if state == "homeolog_phase03a_supported" and r["tree_status"] != "closer_competitor_review":
                            ta.append((a,b))
                        if r["bilateral_support"]:
                            homeologs.append(r | {"relationship":state})
                if kind == "within_lineage":
                    n = r["rank_distance"]
                    if n == 1:
                        state = "tandem_paralog_candidate"
                    elif n != "NA" and 1 < n <= 10:
                        state = "proximal_paralog_candidate"
                    elif r["bilateral_support"]:
                        state = "segmental_paralog_candidate"
                    if state.endswith("paralog_candidate"):
                        duplicated.append(r | {"relationship":state})
                r["relationship"] = state
                rows.append(r)
            for number, group in enumerate(components(ms,cross),1):
                gid = f"{family}_{cohort}_{number:03d}"
                lineages = [genes[g]["lineage"] for g in group]
                ge = {frozenset(e) for e in cross if set(e) <= set(group)}
                expected = sum(genes[a]["species"] != genes[b]["species"] for a,b in combinations(group,2))
                split = [edge for edge,s1,s2 in splits if set(group) in (s1,s2)]
                state = ("singleton" if len(group)==1 else "multicopy_component_review" if len(set(lineages))<len(group)
                         else "direct_multi_species_candidate" if len(ge)==expected else "transitive_component_review")
                groups.append(dict(family=family, cohort=cohort, group_id=gid, status=state,
                                   species_count=len({genes[g]["species"] for g in group}),
                                   n_loci=len(group), direct_cross_species_edges=len(ge),
                                   possible_cross_species_edges=expected, exclusive_dual_support_edges=joined(split),
                                   lineage_slots=joined(lineages), genes=joined(group)))
                memberships.extend(dict(family=family,cohort=cohort,group_id=gid,species=genes[g]["species"],
                                        gene_id=genes[g]["gene_id"],lineage=genes[g]["lineage"],
                                        chromosome=genes[g]["chromosome"],start=genes[g]["start"],end=genes[g]["end"],
                                        protein_id=ms[g]["original_id"],transcript_id=ms[g]["transcript_id"]) for g in group)
            ta_loci = {g for g in ms if genes[g]["species"]=="Ta"}
            for number, group in enumerate(components(ta_loci,ta),1):
                slots = {s: [genes[g]["gene_id"] for g in group if genes[g]["lineage"] == "Ta"+s] for s in "ABD"}
                edges = sum({a,b} <= set(group) for a,b in ta)
                state = ("triad" if edges==3 and all(len(slots[s])==1 for s in "ABD") else
                         "dyad" if edges==1 and len(group)==2 else "singleton" if len(group)==1 else "complex_review")
                homeolog_groups.append(dict(family=family,cohort=cohort,group_id=f"{family}_{cohort}_Ta_{number:03d}",
                                           A=joined(slots["A"]),B=joined(slots["B"]),D=joined(slots["D"]),
                                           group_status=state,edges=edges, genes=joined(group)))
    emit(DEST / "seven_species_collinearity.tsv",blocks)
    emit(DEST / "pairwise_evolutionary_evidence.tsv",
         [r for r in rows if r["bilateral_support"] or r["relationship"].endswith("paralog_candidate")])
    emit(DEST / "orthology_groups.tsv",groups)
    emit(DEST / "orthology_group_members.tsv",memberships)
    emit(DEST / "ABD_homeolog_pairs.tsv",homeologs)
    emit(DEST / "ABD_homeolog_groups.tsv",homeolog_groups)
    emit(DEST / "duplication_candidates.tsv",duplicated)
    return genes, order, best, nearby, focus, blocks


if __name__ == "__main__":
    run()
