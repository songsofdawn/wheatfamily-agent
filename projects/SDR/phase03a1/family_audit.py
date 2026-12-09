"""对重点家族作局部序列比对、参考对照和代表蛋白树。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from statistics import median

from Bio import AlignIO, Phylo
import numpy as np

from audit_common import (A, ADMITTED, B, C, FOCUS, OUT, ROOT, RUN, RULES, archive, best_hit, check,
                          collect, family_models, fasta, joined, load_blast, model_hits, protein_sequences,
                          qualified, save, subgenome, table, unique, values)
from families.build_reference_catalog import write_fasta
from phase02b_models import align
from phase02b_phylogeny import nj_tree


BOOT = 80
TREE_BOOT = 40


def references():
    rows = unique(table(B / "reference/sdr_reference_metadata.tsv"), "reference_id")
    seqs = dict(fasta(B / "reference/sdr_reference_expanded.fasta"))
    experimental = dict(fasta(C / "runs/panel_sequences.fasta"))
    for r in table(C / "benchmark/independent_positive_panel.tsv"):
        if r["representative"] != "True" or r["SDR_family"] == "NA" or r["panel_id"] in rows:
            continue
        rid = r["panel_id"]
        seqs[rid] = experimental[rid]
        rows[rid] = dict(reference_id=rid, family=r["SDR_family"], label="positive", species=r["species"],
                          cluster="panel_" + r["cluster"], partition=r["partition"], source=r["source_asset"],
                          publication=r["publication"], pdb=rid.split("_")[0] if r["source_database"].startswith("wwPDB") else "NA",
                          original_protein=r["accession"])
    return rows, seqs


def construct_panel(family, focal, blasts, refs, seqs, calibration):
    votes = Counter()
    competing = Counter()
    for pid in focal:
        by_ref_family = {}
        for h in blasts[pid]:
            rid = h["query_id"]
            label = refs[rid]["family"]
            if h["length"] >= 60 and label not in {"NA", "Unclassified"}:
                best = by_ref_family.get(label)
                if best is None or h["bitscore"] > best["bitscore"]:
                    by_ref_family[label] = h
        for h in sorted(by_ref_family.values(), key=lambda r: -r["bitscore"])[:5]:
            rid = h["query_id"]
            votes[rid] += 1
            if refs[rid]["family"] != family:
                competing[refs[rid]["family"]] += 1
    prior = [r["strongest_other_family"] for r in calibration.get(family, []) if r["strongest_other_family"] not in {"NA", ""}]
    competitors = list(dict.fromkeys(prior + [label for label, _ in competing.most_common()]))[:5]
    anchors = {}
    seen_sequences = set()
    for label in [family, *competitors]:
        pool = [r for r in refs.values() if r["family"] == label and r["reference_id"] in seqs and r["label"] != "negative"
                    and 100 <= len(seqs[r["reference_id"]]) <= 1000 and "*" not in seqs[r["reference_id"]]]
        pool.sort(key=lambda r: (r["label"] != "positive", r["partition"] != "strict_observed_holdout",
                                 -votes[r["reference_id"]], r["reference_id"]))
        selected_clusters = set()
        selected_originals = set()
        for r in pool:
            rid, cluster = r["reference_id"], r["cluster"]
            original = r["original_protein"]
            if (cluster in selected_clusters or seqs[rid] in seen_sequences or
                    (original != "NA" and original in selected_originals)):
                continue
            selected_clusters.add(cluster)
            selected_originals.add(original)
            seen_sequences.add(seqs[rid])
            anchors[rid] = r
            if len(selected_clusters) == (12 if label == family else 4):
                break
    check(sum(r["family"] == family for r in anchors.values()) >= 2 and
          sum(r["family"] != family for r in anchors.values()) >= 2, f"家族的局部比对锚点不足：{family}")
    return anchors


def score_aligned(target, references, ids, metadata, indices):
    valid = (references != "-") & (target != "-") & (references != "X") & (target != "X")
    same = (references == target) & valid
    lengths = (references != "-").sum(axis=1)
    compared = valid.sum(axis=1)
    target_len = max(1, (target != "-").sum())
    coverage = np.minimum(compared / lengths, compared / target_len)
    identities = np.divide(same.sum(axis=1), compared, out=np.zeros(len(ids)), where=compared > 0)
    # 只在可比较覆盖达到 v0.3 同源覆盖界限的锚点中作排序。
    eligible = coverage >= RULES["homology_reciprocal_coverage"]
    sim = np.divide(same[:, indices].sum(axis=2), valid[:, indices].sum(axis=2),
                    out=np.zeros((len(ids), len(indices))), where=valid[:, indices].sum(axis=2) > 0)
    sim[~eligible] = -1
    return coverage, identities, eligible, sim


def choose_metrics(target, ref_array, ids, metadata, family, boot_indexes):
    coverage, identity, eligible, points = score_aligned(target, ref_array, ids, metadata, boot_indexes)
    yes = [i for i, r in enumerate(ids) if eligible[i] and metadata[r]["family"] == family]
    no = [i for i, r in enumerate(ids) if eligible[i] and metadata[r]["family"] != family]
    if not yes or not no:
        return dict(focal_reference="NA", focal_reference_label="NA", focal_identity="NA", focal_coverage="NA",
                    focal_anchor_count=len(yes), competing_anchor_count=len(no), alternative_reference="NA",
                    alternative_family="NA", alternative_identity="NA", alternative_coverage="NA",
                    resampling_support="NA", proximity_result="insufficient_aligned_reference_coverage")
    a = max(yes, key=lambda i: (identity[i], coverage[i], ids[i]))
    b = max(no, key=lambda i: (identity[i], coverage[i], ids[i]))
    support = float(np.mean(np.max(points[yes], axis=0) > np.max(points[no], axis=0)))
    if identity[a] >= RULES["homology_identity"]/100 and support >= 0.90 and identity[a] > identity[b]:
        outcome = "focal_supported"
    elif identity[b] >= RULES["homology_identity"]/100 and support <= 0.10 and identity[b] > identity[a]:
        outcome = "alternative_supported"
    else:
        outcome = "unresolved"
    return dict(focal_reference=ids[a], focal_reference_label=metadata[ids[a]]["label"],
                focal_identity=round(float(identity[a]), 4), focal_coverage=round(float(coverage[a]), 4),
                focal_anchor_count=len(yes), competing_anchor_count=len(no),
                alternative_reference=ids[b], alternative_family=metadata[ids[b]]["family"],
                alternative_identity=round(float(identity[b]), 4), alternative_coverage=round(float(coverage[b]), 4),
                resampling_support=round(support, 4), proximity_result=outcome)


def diagnostic_sites(family, matrix, anchors, site_observations):
    array = np.array([matrix[k] for k, r in anchors.items() if r["family"] == family])
    foreign = np.array([matrix[k] for k, r in anchors.items() if r["family"] != family])
    sites = []
    for i in range(array.shape[1]):
        observed = [c for c in array[:,i] if c not in {"-", "X"}]
        other = [c for c in foreign[:,i] if c not in {"-", "X"}]
        if len(observed) < 0.8*len(array) or len(other) < 0.6*len(foreign):
            continue
        amino, count = Counter(observed).most_common(1)[0]
        if count / len(observed) >= 0.8 and other.count(amino) / len(other) <= 0.30:
            sites.append((i, amino, "reference_panel_conserved", "not_functionally_inferred"))
    for key, position, residue, source in sorted(site_observations):
        if key not in matrix:
            continue
        columns = np.flatnonzero(matrix[key] != "-")
        if 0 < position <= len(columns) and matrix[key][columns[position-1]] == residue:
            sites.append((int(columns[position-1]), residue, f"{key}:{position}", source))
    return sites


def diversity(matrix, pids):
    values = []
    for a,b in combinations(pids, 2):
        left, right = matrix[a], matrix[b]
        good = (left != "-") & (right != "-") & (left != "X") & (right != "X")
        n = int(good.sum())
        if n >= 60 and n / max(int((left != "-").sum()), int((right != "-").sum())) >= RULES["homology_reciprocal_coverage"]:
            values.append(float((left[good] == right[good]).sum())/n)
    return (len(values), round(min(values),4), round(median(values),4), round(max(values),4)) if values else (0, "NA", "NA", "NA")


def splits(tree, labels):
    found = set()
    all_names = frozenset(labels)
    for clade in tree.get_nonterminals():
        side = frozenset(t.name for t in clade.get_terminals())
        other = all_names - side
        if len(side) > 1 and len(other) > 1:
            found.add(tuple(sorted((tuple(sorted(side)), tuple(sorted(other)))))[0])
    return found


def local_tree(family, directory, matrix, anchors, members, accepted_primary):
    selected = []
    # 优先覆盖不同参考近邻和长度，随后保留争议代表。
    groups = collect(sorted(accepted_primary, key=lambda r: (r["proximity_result"] == "focal_supported", r["protein_id"])),
                     "focal_reference")
    while len(selected) < 10 and any(groups.values()):
        for group in groups.values():
            if group and len(selected) < 10:
                selected.append(group.pop(0)["protein_id"])
    chosen = set(selected)
    for r in members:
        if r["role"] == "ambiguous_neighbor" and r["protein_id"] not in chosen and len(selected) < 13:
            chosen.add(r["protein_id"])
            selected.append(r["protein_id"])
    by_family = collect(anchors.values(), "family")
    anchor_ids = [r["reference_id"] for r in by_family[family][:7]]
    outgroups = [label for label in by_family if label != family][:4]
    anchor_ids += [r["reference_id"] for label in outgroups for r in by_family[label][:3]]
    names = selected + anchor_ids
    array = np.array([matrix[k] for k in names])
    keep = (array != "-").sum(axis=0) >= max(3, len(names) // 2)
    filtered = array[:,keep]
    check(filtered.shape[1] >= 60, f"局部 NJ 树可对比列不足：{family}")
    tree = nj_tree(names, filtered)
    base_splits = splits(tree, names)
    rng = np.random.default_rng(310)
    counts = Counter()
    for _ in range(TREE_BOOT):
        indices = rng.integers(0, filtered.shape[1], filtered.shape[1])
        counts.update(splits(nj_tree(names, filtered[:, indices]), names) & base_splits)
    for clade in tree.get_nonterminals():
        side = tuple(sorted(t.name for t in clade.get_terminals()))
        other = tuple(sorted(set(names) - set(side)))
        key = min(side, other)
        if key in base_splits:
            clade.confidence = 100*counts[key]/TREE_BOOT
    Phylo.write(tree, directory / "local_nj_bootstrap.nwk", "newick")
    rows, support_by = [], {}
    for key in sorted(base_splits):
        for side in (set(key), set(names)-set(key)):
            targets = set(selected).intersection(side)
            focal_refs = {r for r in side if r in anchors and anchors[r]["family"] == family}
            competitors = {r for r in side if r in anchors and anchors[r]["family"] != family}
            if not targets or not focal_refs or competitors:
                continue
            support = counts[key]/TREE_BOOT
            rows.append(dict(family=family, wheat_members=joined(sorted(targets)), anchor_ids=joined(sorted(focal_refs)),
                             support=support, bootstraps=TREE_BOOT, columns=filtered.shape[1]))
            for pid in targets:
                support_by[pid] = max(support, support_by.get(pid, 0))
    return rows, support_by, chosen


def family_review(family, jobs, shared):
    loci, blasts, refs, refseqs, calibration, all_proteins, model_hits_by, models, sites_by_family, groups, duplicates, synteny = shared
    members = jobs[family]
    focal_pids = {r["protein_id"] for r in members}
    anchors = construct_panel(family, sorted(focal_pids), blasts, refs, refseqs, calibration)
    directory = RUN / "families" / family
    directory.mkdir(parents=True, exist_ok=True)
    p_path = OUT / f"{family}_candidate_proteins.fasta"
    write_fasta(p_path, ((p, all_proteins[p]) for p in sorted(focal_pids)))
    query = directory / "panel.fasta"
    alignment = directory / "panel.afa"
    write_fasta(query, [(p, all_proteins[p].removesuffix("*").replace("*","X")) for p in sorted(focal_pids)] +
                [(r, refseqs[r]) for r in anchors])
    align(ROOT, directory, query, alignment)
    matrix = {r.id: np.array(list(str(r.seq).upper()), dtype="U1") for r in AlignIO.read(alignment, "fasta")}
    check(set(matrix) == focal_pids | set(anchors), f"家族比对成员不符：{family}")
    ids = list(anchors)
    reference_array = np.array([matrix[rid] for rid in ids])
    # 只自专用参考占据的列抽样，避免长插入或候选特有列混入复采样。
    occupied = np.flatnonzero((reference_array != "-").sum(axis=0) >= max(3, len(ids)//3))
    boot_indexes = np.random.default_rng(311).choice(occupied, size=(BOOT, len(occupied)), replace=True)
    sites = diagnostic_sites(family, matrix, anchors, sites_by_family[family])
    details, site_rows = [], []
    for row in members:
        pid, gid = row["protein_id"], row["gene_id"]
        matched_sites, compared_sites = 0, 0
        for i, aa, standard, source in sites:
            assigned = matrix[pid][i]
            compared_sites += assigned not in {"-", "X"}
            matched_sites += assigned == aa
            site_rows.append(dict(family=family, protein_id=pid, msa_column=i+1, expected_residue=aa,
                candidate_residue=assigned, candidate_position=int((matrix[pid][:i+1] != "-").sum()) if assigned != "-" else "NA",
                site_basis=standard, source=source))
        placement = choose_metrics(matrix[pid], reference_array, ids, anchors, family, boot_indexes)
        same_hits = [h for h in blasts[pid] if refs[h["query_id"]]["family"] == family]
        other_hits = [h for h in blasts[pid] if refs[h["query_id"]]["family"] != family]
        positive = best_hit(h for h in same_hits if qualified(h))
        competitor = best_hit(h for h in other_hits if qualified(h))
        hmms = [h for h in model_hits_by[pid] if models[h["model"]]["family"] == family]
        best_model = max(hmms, key=lambda h: float(h["domain_bits"]), default={})
        support = (row["identity_status"] in ADMITTED and row["competing_pfam"] == "NA" and
                   (row["core_pfam"] != "NA" or row["broad_pfam"] != "NA" or row["far_architecture"] == "True") and
                   row["integrity"] == "no_detected_disruption" and positive and
                   (not competitor or positive["bitscore"] >= competitor["bitscore"] + RULES["homology_score_margin"]) and
                   placement["proximity_result"] == "focal_supported" and placement["focal_anchor_count"] >= 2)
        group = groups.get(gid, {})
        details.append(dict(family=family, gene_id=gid, protein_id=pid, transcript_id=row["transcript_id"], role=row["role"],
            original_locus_status=loci[gid]["identity_status"], original_isoform_status=row["identity_status"],
            original_family=loci[gid]["family_call"], representative=row["primary"], subgenome=subgenome(row["seqid"]),
            coordinates=f"{row['seqid']}:{row['start']}-{row['end']}", protein_length=row["protein_length"],
            core_pfam=row["core_pfam"], broad_pfam=row["broad_pfam"], competing_pfam=row["competing_pfam"],
            far_pair=row["far_architecture"], motif_cofactor=row["motif_cofactor"], motif_catalytic=row["motif_catalytic"],
            reference_panel_sites=len(sites), compared_sites=compared_sites, matching_sites=matched_sites,
            audit_family_hmm=best_model.get("model","NA"), hmm_sequence_bits=best_model.get("sequence_bits","NA"),
            hmm_domain_bits=best_model.get("domain_bits","NA"), hmm_domain_coverage=best_model.get("hmm_coverage","NA"),
            hmm_phase02c_state=models[best_model["model"]]["phase02c_status"] if best_model else "NA",
            best_target_blast=positive.get("query_id","NA"), best_target_bits=positive.get("bitscore","NA"),
            best_alternative_blast=competitor.get("query_id","NA"), best_alternative_bits=competitor.get("bitscore","NA"),
            previous_tree_support=row["phylogeny_support"], inherited_group=group.get("group_id","NA"),
            group_pattern=group.get("pattern","NA"), tandem_partners=joined(sorted(duplicates[gid])),
            collinear_partners=joined(sorted(synteny[gid])), **placement,
            audit_evidence=("sdr_identity_and_family_supported" if support else
                  "sdr_identity_supported_family_unresolved" if row["identity_status"] in ADMITTED else "sdr_identity_disputed")))
    accepted_primary = [r for r in details if r["role"] == "original_family" and r["representative"]]
    branches, tree_support, tree_members = local_tree(family, directory, matrix, anchors, details, accepted_primary)
    for row in details:
        p = row["protein_id"]
        row["representative_tree_used"] = p in tree_members
        row["bootstrap_branch_support"] = tree_support.get(p, 0) if p in tree_members else "NA"
    ecount = Counter(r["audit_evidence"] for r in accepted_primary)
    lengths = [int(r["protein_length"]) for r in accepted_primary]
    profiles = Counter(r["core_pfam"] + "/" + r["broad_pfam"] for r in accepted_primary)
    distribution = Counter(r["subgenome"] for r in accepted_primary)
    d = diversity(matrix, [r["protein_id"] for r in accepted_primary])
    tree_wheat = [r for r in accepted_primary if r["protein_id"] in tree_members]
    tree_anchored = sum(tree_support.get(r["protein_id"], 0) >= 0.70 for r in tree_wheat)
    row = dict(family=family, accepted_loci=len(accepted_primary), checked_isoforms=len(details),
               archived_ambiguous_neighbors=len({r["gene_id"] for r in details if r["role"] == "ambiguous_neighbor"}),
               supported_subset=ecount["sdr_identity_and_family_supported"],
               family_uncertain=ecount["sdr_identity_supported_family_unresolved"],
               min_length=min(lengths), median_length=median(lengths), max_length=max(lengths),
               paired_alignment_count=d[0], within_family_min_identity=d[1], within_family_median_identity=d[2],
               within_family_max_identity=d[3], A=distribution["A"], B=distribution["B"], D=distribution["D"],
               unplaced=distribution["unplaced"], tandem_loci=sum(r["tandem_partners"] != "NA" for r in accepted_primary),
               collinear_loci=sum(r["collinear_partners"] != "NA" for r in accepted_primary),
               assessed_accepted_tree_representatives=len(tree_wheat), tree_anchored_accepted_representatives=tree_anchored,
               most_common_pfam_combinations=joined(f"{p}:{n}" for p,n in profiles.most_common(4)),
               phases02c_model_states=joined(sorted({r["phase02c_status"] for r in calibration[family]})),
               experimental_anchor_count=sum(r["family"] == family and r["label"] == "positive" for r in anchors.values()),
               formal_full_family_release="retain_provisional")
    return row, details, branches, site_rows, [dict(review_family=family) | r for r in anchors.values()]


def main():
    loci = unique(archive("final_classification"), "gene_id")
    annotated = collect(archive("member_evidence"), "gene_id")
    blasts = collect(load_blast(A / "runs/expanded_blast/blast.tsv"), "protein_id")
    refs, refseqs = references()
    calibration = collect(table(C / "benchmark/hmm_family_calibration.tsv"), "family")
    branches = archive("homeolog_groups")
    groups = {g:r for r in branches for axis in ("A","B","D","unplaced") for g in values(r[axis])}
    duplicates, synteny = defaultdict(set), defaultdict(set)
    for r in archive("duplicate_candidates"):
        if r["pattern"] == "tandem_candidate":
            duplicates[r["gene_a"]].add(r["gene_b"])
            duplicates[r["gene_b"]].add(r["gene_a"])
    for r in archive("homeolog_pair_evidence"):
        if r["group_eligible"] == "True":
            synteny[r["gene_a"]].add(r["gene_b"])
            synteny[r["gene_b"]].add(r["gene_a"])
    sites_by_family = defaultdict(set)
    for r in table(B / "benchmark/family_site_observations.tsv"):
        sites_by_family[r["family"]].add((r["anchor"], int(r["anchor_position"]), r["anchor_residue"], r["source"]))
    jobs = defaultdict(list)
    for gid, locus in loci.items():
        for r in annotated[gid]:
            if locus["identity_status"] in ADMITTED and locus["family_call"] in FOCUS:
                jobs[locus["family_call"]].append(r | dict(role="original_family",
                    primary=r["protein_id"] == locus["representative_protein"]))
            if r["identity_status"] != "ambiguous":
                continue
            adjacent = (set(values(r["family_evidence"])) | {r["family_call"], r["best_positive_family"]}) & set(FOCUS)
            for family in sorted(adjacent):
                if locus["family_call"] != family:
                    jobs[family].append(r | dict(role="ambiguous_neighbor", primary=False))
    pids = {r["protein_id"] for rs in jobs.values() for r in rs}
    seqs = protein_sequences(pids)
    check(seqs.keys() == pids, "候选蛋白 FASTA ID 对账失败")
    shared = loci, blasts, refs, refseqs, calibration, seqs, model_hits(), family_models(), sites_by_family, groups, duplicates, synteny
    summaries, details, trees, sites, anchors = [], [], [], [], []
    with ThreadPoolExecutor(max_workers=3) as executor:
        for result in executor.map(lambda f: family_review(f, jobs, shared), FOCUS):
            a,b,c,d,e = result
            summaries.append(a)
            details.extend(b)
            trees.extend(c)
            sites.extend(d)
            anchors.extend(e)
            print(f"家族复核 {a['family']}，接纳成员 {a['accepted_loci']}，比对异构体 {a['checked_isoforms']}", flush=True)
    save("family_review_summary", summaries)
    save("family_review_member_evidence", details)
    save("family_local_tree_branches", trees, "family wheat_members anchor_ids support bootstraps columns".split())
    save("family_reference_sites", sites)
    save("family_reference_anchors", anchors,
         "review_family reference_id family species partition cluster label original_protein pdb source publication".split())


if __name__ == "__main__":
    main()
