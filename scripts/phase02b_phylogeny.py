"""仅对有判定价值的争议蛋白构建小型局部树。"""

from collections import Counter, defaultdict

from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
import numpy as np

from common import write_tsv
from families.build_reference_catalog import write_fasta
from phase02b_benchmark import query_panel
from phase02b_models import align


def nj_tree(names, alignment):
    distances = [[0.0] * (index + 1) for index in range(len(names))]
    for i in range(1, len(names)):
        for j in range(i):
            compared = (alignment[i] != "-") & (alignment[j] != "-")
            n = int(compared.sum())
            distances[i][j] = float(((alignment[i] != alignment[j]) & compared).sum()) / n if n >= 30 else 1.0
    return DistanceTreeConstructor().nj(DistanceMatrix(names, distances))


def neighbor_family(tree, labels):
    nearby = sorted((tree.distance("query", rid), rid, label) for rid, label in labels.items())[:2]
    return nearby[0][2] if len(nearby) == 2 and nearby[0][2] == nearby[1][2] else "NA"


def tree_assessment(root, directory, sequence, refs, labels, replicates=40):
    directory.mkdir(parents=True, exist_ok=True)
    source, aligned = directory / "members.fa", directory / "aligned.afa"
    write_fasta(source, [("query", sequence), *refs.items()])
    align(root, directory, source, aligned)
    msa = AlignIO.read(aligned, "fasta")
    names = [r.id for r in msa]
    array = np.array([list(str(r.seq)) for r in msa])
    keep = ((array != "-").sum(axis=0) >= max(3, len(names) // 2)) & (array[names.index("query")] != "-")
    filtered = array[:, keep]
    if filtered.shape[1] < 60:
        return "NA", 0.0, filtered.shape[1]
    tree = nj_tree(names, filtered)
    Phylo.write(tree, directory / "local.nwk", "newick")
    category = neighbor_family(tree, labels)
    if category == "NA":
        return category, 0.0, filtered.shape[1]
    rng = np.random.default_rng(42)
    support = 0
    for _ in range(replicates):
        sampled = filtered[:, rng.integers(0, filtered.shape[1], filtered.shape[1])]
        support += neighbor_family(nj_tree(names, sampled), labels) == category
    return category, support / replicates, filtered.shape[1]


def apply_phylogeny(root, project, scope, members, sequences, blast, references, ref_sequences, rules):
    directory = project / "runs" / scope / "local_trees"
    panel = query_panel(references, ref_sequences, scope)
    meta = {row["reference_id"]: row for row in references}
    focal = {"AT1G47290.1", "AT3G44540.1", "AT5G22420.1", "Os10t0417600-01"}
    assessed = Counter()
    output = []
    prioritized = sorted(members, key=lambda pid: (pid not in focal, members[pid]["status"] != "ambiguous",
                                                   -float(0 if members[pid]["positive_bits"] == "NA" else
                                                          members[pid]["positive_bits"]), pid))
    for pid in prioritized:
        record = members[pid]
        if len(output) >= 12:
            break
        if record["status"] == "rejected" or (record["status"] != "ambiguous" and record["family"] != "NA" and pid not in focal):
            continue
        if not 120 <= len(sequences[pid]) <= 900:
            continue
        by_label = defaultdict(dict)
        observed_families = []
        for hit in sorted(blast.get(pid, []), key=lambda row: (row["bitscore"], row["query_id"]), reverse=True):
            qid = hit["query_id"]
            if qid not in panel or not hit["length"] >= 60:
                continue
            family = meta[qid]["family"]
            if family in {"NA", "Unclassified"}:
                continue
            if family not in observed_families:
                observed_families.append(family)
            if len(by_label[family]) < 4:
                by_label[family][qid] = panel[qid]
        groups = [family for family in observed_families if len(by_label[family]) >= 2][:3]
        if len(groups) < 2 or assessed[groups[0]] >= rules["phylogeny_max_targets_per_family"]:
            continue
        assessed[groups[0]] += 1
        refs = {qid: seq for family in groups for qid, seq in by_label[family].items()}
        labels = {qid: meta[qid]["family"] for qid in refs}
        category, support, n_sites = tree_assessment(root, directory / pid.replace(":", "_"), sequences[pid], refs, labels)
        agrees = category != "NA" and support >= rules["phylogeny_min_support"] \
            and record["family"] in ("NA", category) and record["competing_pfam"] == "NA"
        changed = agrees and not record["improved_combined"] and (record["broad_pfam"] != "NA" or record["core_pfam"] != "NA")
        record.update(phylogeny_family=category, phylogeny_support=support,
                      phylogeny_status="supported" if agrees else "unresolved_or_conflicting",
                      phylogeny_membership="probable" if changed else record["status"],
                      improved_phylogeny=record["improved_combined"] or changed)
        output.append(dict(scope=scope, protein_id=pid, anchors=len(refs), aligned_sites=n_sites, families=",".join(groups),
                           candidate_family=category, support=support, supported=agrees, membership_changed=changed))
    write_tsv(directory / "tree_assessments.tsv",
              "scope protein_id anchors aligned_sites families candidate_family support supported membership_changed".split(),
              output)
    return output
