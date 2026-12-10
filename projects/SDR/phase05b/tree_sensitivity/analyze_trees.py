"""比较无根树、双支持分割、焦点枝和分支位置。"""

from collections import Counter, defaultdict, deque
from itertools import combinations
from statistics import median
import re

from Bio import Phylo
from run_trees import C, FAMILIES, FOCAL, OUT, ROOT, column_signatures, fasta, rel, rows, sha_file, table

NA = "NA"
AMINO = set("ACDEFGHIKLMNPQRSTVWY")
FOCUSES = ("L014", "L026", "L055", "L064")
FOCAL_SETS = {"Ta_Td_4A": {"L014","L055"}, "Ta_Td_7A": {"L026","L064"},
              "within_species": {"L014","L026"}, "cross_chromosome": {"L014","L064"}}
PAIRS = OUT.parent.parent / "phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv"


def cut(side, tips):
    return min(tuple(sorted(side)), tuple(sorted(tips-side)), key=lambda x:(len(x),x))


def strong(edge):
    return edge and edge["sh_alrt"] != NA and edge["sh_alrt"] >= 80 and edge["ufboot"] >= 95


def splits(tree, replacements=()):
    leaves = {node.name:node for node in tree.get_terminals()}
    tips = set(leaves)
    parents = {child:node for node in tree.find_clades() for child in node.clades}
    steps = {leaves[t]:0 for t in replacements}
    queue = deque(steps)
    while queue:
        node = queue.popleft()
        neighbors = [*node.clades, *([parents[node]] if node in parents else [])]
        for other in neighbors:
            if other not in steps:
                steps[other] = steps[node]+1
                queue.append(other)
    result = {}
    for node, parent in parents.items():
        side = {leaf.name for leaf in node.get_terminals()}
        if min(len(side),len(tips-side))<2:
            continue
        k = cut(side,tips)
        match = re.fullmatch(r"([0-9.]+)/([0-9.]+)", node.name or "")
        support = tuple(map(float,match.groups())) if match else (NA,NA)
        edge = dict(sh_alrt=support[0], ufboot=support[1], branch_length=node.branch_length,
                    nearest_replacement_edges=min(steps[node],steps[parent]) if steps else NA)
        if k in result:
            # 二度根两侧是同一个无根枝，枝长相加。
            prior = result[k]
            edge["branch_length"] = (prior["branch_length"] or 0) + (edge["branch_length"] or 0)
            if prior["ufboot"] != NA and (support[1]==NA or prior["ufboot"]>support[1]):
                edge.update(sh_alrt=prior["sh_alrt"],ufboot=prior["ufboot"])
            if steps:
                edge["nearest_replacement_edges"] = min(prior["nearest_replacement_edges"],edge["nearest_replacement_edges"])
        result[k] = edge
    return result,tips


def alignment_qc(r):
    directory = ROOT / r["path"]
    msa = fasta(directory / "alignment.fasta")
    n = len(msa)
    columns, informative, variable, constant, gaps = [],0,0,0,0
    for i,col in enumerate(zip(*msa.values(),strict=True),1):
        amino = Counter(aa for aa in col if aa in AMINO)
        gap_n = col.count("-")
        occupied = n-gap_n
        is_info = sum(count>=2 for count in amino.values())>=2
        informative += is_info
        variable += len(amino)>1
        constant += len(amino)==1
        gaps += gap_n
        columns.append(dict(family=r["family"],scenario=r["scenario"],alignment_column=i,non_gap_n=occupied,
                            occupancy=occupied/n,canonical_aa_n=sum(amino.values()),gap_n=gap_n,
                            distinct_states=len(amino),parsimony_informative=is_info))
    occupancy = [r["occupancy"] for r in columns]
    summary = dict(family=r["family"],scenario=r["scenario"],tips=n,alignment_columns=len(columns),gap_fraction=gaps/(n*len(columns)),
                   occupancy_min=min(occupancy),occupancy_median=median(occupancy),occupancy_one=sum(x==1 for x in occupancy),
                   occupancy_at_least_80=sum(x>=.8 for x in occupancy),variable_sites=variable,constant_sites=constant,
                   parsimony_informative_sites=informative,source=rel(directory/"alignment.fasta"),
                   alignment_sha256=sha_file(directory/"alignment.fasta"))
    return summary,columns


def compare(family,label,left,right,trees,replacements):
    a,tips = splits(trees[family,left], replacements)
    b,rtips = splits(trees[family,right], replacements)
    assert tips==rtips,(family,left,right)
    left_only,right_only = a.keys()-b.keys(), b.keys()-a.keys()
    both = a.keys()&b.keys()
    high_a = {k for k in a if strong(a[k])}
    high_b = {k for k in b if strong(b[k])}
    rf = len(left_only)+len(right_only)
    head = dict(family=family,contrast=label,left=left,right=right)
    summary = head | dict(tips=len(tips),left_splits=len(a),right_splits=len(b),retained_splits=len(both),
                          lost_splits=len(left_only),gained_splits=len(right_only),RF=rf,RF_normalized=rf/(len(a)+len(b)),
                          left_joint_high=len(high_a),right_joint_high=len(high_b),left_joint_high_topology_retained=len(high_a&both),
                          left_joint_high_both_high=len(high_a&high_b),
                          high_topology_retention=len(high_a&both)/len(high_a) if high_a else NA,
                          high_dual_retention=len(high_a&high_b)/len(high_a) if high_a else NA,
                          replaced_tips=len(replacements))
    for name,table_,changed in (("left",a,left_only),("right",b,right_only)):
        for subset,keys in (("changed",changed),("shared",both)):
            values = [table_[k]["nearest_replacement_edges"] for k in keys if replacements]
            summary[f"{name}_{subset}_near_n"] = sum(x<=2 for x in values) if values else NA
            summary[f"{name}_{subset}_near_denominator"] = len(values)
    edges = []
    for key in sorted(a.keys()|b.keys()):
        e1,e2 = a.get(key,{}),b.get(key,{})
        edges.append(head | dict(split_side=";".join(key),split_other=";".join(sorted(tips-set(key))),split_size=len(key),
                                 split_status="retained" if key in both else "lost" if key in left_only else "gained",
                                 left_joint_high=bool(strong(e1)), right_joint_high=bool(strong(e2))) |
                     {f"{side}_{field}":edge.get(field,NA) for side,edge in (("left",e1),("right",e2))
                      for field in ("sh_alrt","ufboot","branch_length","nearest_replacement_edges")})
    return summary,edges


def focal(family, scenario, tree, tip_ids):
    cuts,tips = splits(tree)
    focus = set(FOCUSES)
    detailed = []
    for label, selected in FOCAL_SETS.items():
        expected = cut(selected,focus)
        hits = [(k,v) for k,v in cuts.items() if min(len(set(k)&focus),len(focus-set(k))) == 2
                and cut(set(k)&focus,focus)==expected]
        if label == "Ta_Td_4A":
            history = {"L014","L055"}
        elif label == "Ta_Td_7A":
            history = {"L026","L064","L080","L091"}
        else:
            history = set()
        def order(entry):
            side, edge = entry
            actual = set(side) if selected <= set(side) else tips-set(side)
            # 优先显示与该同号组最小的排他分割，完整列表保留所有诱导关系。
            return len(actual), -(edge["ufboot"] if edge["ufboot"] != NA else -1), side
        head = dict(family=family,scenario=scenario,focus=label,induced_quartet_supported=bool(hits),
                    intended_pair=";".join(sorted(selected)), historical_exact_set=";".join(sorted(history)) or NA)
        for i,(key,edge) in enumerate(sorted(hits,key=order),1):
            actual = set(key) if selected<=set(key) else tips-set(key)
            detailed.append(head | edge | dict(status="present", rank_by_focus_side_size=i, supported_side=";".join(sorted(actual)),
                 supported_loci=";".join(tip_ids[t].get("stable_locus_key",NA) for t in sorted(actual)),
                 same_chromosome_pair_exclusive=len(actual)==2, historical_exact_split=actual==history, joint_high=bool(strong(edge))))
        if not hits:
            detailed.append(head | dict(status="absent",joint_high=False,historical_exact_split=False))
    distances = []
    for a,b in combinations(FOCUSES,2):
        distances.append(dict(family=family,scenario=scenario,tip_a=a,tip_b=b,gene_a=tip_ids[a]["gene_id"],
                              gene_b=tip_ids[b]["gene_id"],patristic_distance=tree.distance(a,b)))
    return detailed,distances


def analyze_candidate_pairs(trees, tip_index):
    member_names = {(r["family"], f"{r['species']}|{r['gene_id']}"):r["tip_id"]
                    for r in tip_index if r["role"]=="member"}
    data = []
    groups = defaultdict(list)
    for r in rows(PAIRS):
        if r["cohort"]=="strict" and r["family"] in FAMILIES:
            groups[r["family"]].append(r)
    for (family,scenario),tree in trees.items():
        if scenario not in ("archive","control","evidence"):
            continue
        cuts,tips = splits(tree)
        for r in groups[family]:
            a,b = (member_names[family,r[field]] for field in ("gene_a","gene_b"))
            edge = cuts.get(cut({a,b},tips),{})
            data.append(dict(family=family,scenario=scenario,gene_a=r["gene_a"],gene_b=r["gene_b"],tip_a=a,tip_b=b,
                             relationship_04D=r["relationship"],bilateral_04D=r["bilateral_support"],tree_status_04D=r["tree_status"],
                             source=rel(PAIRS),direct_two_tip_split=bool(edge),direct_joint_support=bool(strong(edge)),
                             patristic_distance=tree.distance(a,b)) | edge)
    return data


def main():
    manifests = list(rows(OUT/"tree_scenario_manifest.tsv"))
    tip_index = list(rows(OUT/"tree_input_reconciliation.tsv"))
    tips = {(r["family"],r["tip_id"]):r for r in tip_index}
    full = {f:{r["tip_id"] for r in tip_index if r["family"]==f and r["sequence_changed"]=="True"} for f in FAMILIES}
    trees, qc, cols, focus, distances = {}, [], [], [], []
    for r in manifests:
        family, scenario = r["family"],r["scenario"]
        directory = ROOT / r["path"]
        available = r["status"] in ("ARCHIVE","COMPLETE") or (directory/"completed.json").exists()
        if (directory/"alignment.fasta").exists():
            summary,columns = alignment_qc(r)
            qc.append(summary)
            cols.extend(columns)
        if available:
            tree = Phylo.read(directory/"ml.treefile","newick")
            names = [n.name for n in tree.get_terminals()]
            assert len(names) == int(r["tips"]) and set(names) == {t for f,t in tips if f==family}
            trees[family,scenario] = tree
            if family == "SDR117E":
                f,d = focal(family,scenario,tree,{t:tips[family,t] for t in names})
                focus.extend(f)
                distances.extend(d)
    table("alignment_qc",qc)
    table("alignment_column_qc",cols)
    table("focal_split_comparison",focus)
    table("focal_pairwise_distances",distances)
    table("orthology_edge_sensitivity",analyze_candidate_pairs(trees,tip_index))
    stats, details, mapping = [],[],[]
    runs = [(family,label,left,right,replacements)
            for family in FAMILIES if full[family] for label,left,right,replacements in (
                ("archive_to_control","archive","control",set()),
                ("matched_full_replacement","control","evidence",full[family]),
                ("archive_to_evidence","archive","evidence",full[family]))]
    runs.extend(("SDR117E",label,a,b,replaced) for label,a,b,replaced in (
        ("archive_msa_reproduction","archive","A1",set()),("realignment_control","A1","control",set()),
        ("single_replacement","control","A3",{FOCAL}),("masked_single_replacement","A4_control","A4_single",{FOCAL}),
        ("mask_effect_control","control","A4_control",set()),("mask_effect_single","A3","A4_single",set())))
    paths = {(r["family"],r["scenario"]):ROOT/r["path"] for r in manifests}
    for family,label,left,right,replacements in runs:
        head = dict(family=family,contrast=label,left=left,right=right)
        if (family,left) in trees and (family,right) in trees:
            summary,edges = compare(family,label,left,right,trees,replacements)
            stats.append(summary | dict(status="COMPLETE"))
            details.extend(edges)
        else:
            stats.append(head | dict(status="PENDING_OR_BLOCKED"))
        # 完整 MSA 间用实际未替换叶的残基坐标验证同源列。
        if not (left.startswith("A4") or right.startswith("A4")):
            a,b = (paths[family,s]/"alignment.fasta" for s in (left,right))
            if a.exists() and b.exists():
                lmsa,rmsa = fasta(a),fasta(b)
                shared = [tip for tip in lmsa if tip not in replacements]
                ra = {v:i for i,v in enumerate(column_signatures(rmsa,shared),1) if any(v)}
                for i,sig in enumerate(column_signatures(lmsa,shared),1):
                    match = ra.get(sig,NA)
                    mapping.append(head | dict(left_column=i,right_column=match,unchanged_tips=len(shared),
                                               exact_unchanged_residue_map=match!=NA))
    table("tree_comparison",stats)
    table("supported_split_comparison",details)
    table("alignment_homology_map",mapping)


if __name__ == "__main__":
    main()
