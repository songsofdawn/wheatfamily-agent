"""汇总成员、方法成本、留出对照及结构候选。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from Bio.Align import PairwiseAligner, substitution_matrices
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from common import atomic_bytes, json_bytes, read_tsv, write_tsv
from families.benchmark_identification import UNIQUE, profile
from families.build_reference_catalog import write_fasta
from families.inputs import annotation, fasta, mapping_path
from families.classify_candidates import sequence_integrity
from phase02b_benchmark import COMPARE_FIELDS, MEMBER_FIELDS, METHODS
from phase02b_phylogeny import apply_phylogeny
from phase02b_reference import PREVIOUS


def choose_representatives(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["gene_id"]].append(row)
    for comparable in grouped.values():
        ranked = sorted(comparable, key=lambda r: r["protein_id"])
        best = max(ranked, key=lambda r: (r["improved_phylogeny"],
                   {"high_confidence": 3, "probable": 2, "ambiguous": 1, "rejected": 0}[r["status"]],
                   r["integrity"] == "no_detected_disruption", r["positive_scov"] if r["positive_scov"] != "NA" else 0,
                   r["accepted_family_hmms"] != "NA", r["protein_length"]))
        best["representative"] = True


def unique_family(rows, method):
    field = {"legacy_combined": "legacy_family", "expanded_legacy_rule": "expanded_legacy_family",
             "improved_combined": "family", "improved_phylogeny": "family"}.get(method)
    families = {row.get("phylogeny_family") if method == "improved_phylogeny" and row.get("phylogeny_status") ==
                "supported" else row.get(field) for row in rows} - {"NA", None, "Unclassified"}
    return next(iter(families)) if len(families) == 1 else "NA"


def compute_cost(method, timing):
    old = ("multi_pfam", "family_hmm")
    new = ("multi_pfam", "expanded_blast", "sensitive", "auxiliary", "new_family", "negative_blast", "decision")
    stages = dict(legacy_single_pfam=("PF00106",), legacy_multi_pfam=("multi_pfam",),
                  legacy_combined=(*old, "blastp", "combined"),
                  expanded_legacy_rule=(*old, "expanded_blast", "expanded_legacy"),
                  improved_combined=new, improved_phylogeny=(*new, "phylogeny"))[method]
    return (round(sum(timing[phase]["elapsed_seconds"] for phase in stages), 4),
            max(timing[phase]["peak_rss_mib"] for phase in stages), ",".join(stages))


def comparisons(scope, records, old_mapping, references, timings):
    independent = scope == "external_curated"
    mapped = [r for r in old_mapping if r["species"] == scope and r["mapping_status"] in UNIQUE]
    historic = [r for r in mapped if r["cohort"] == "historical"]
    if independent:
        gold = [r for r in references if r["requested_cohort"] == "independent"]
        gold = [dict(current_gene_ids=r["reference_id"], cohort=r["label"], family=r["family"]) for r in gold]
        test_label = "independent_external_cluster_holdout"
    else:
        gold = [r for r in mapped if r["cohort"] in {"positive", "negative"} and r["mapping_status"] == "sequence_exact"]
        test_label = "development_control_replay"
    totals = {label: {r["current_gene_ids"] for r in gold if r["cohort"] == label}
              for label in ("positive", "negative")}
    eligible = [r for r in (gold if independent else historic) if r["family"] not in {"NA", "Unclassified"}]
    for method in METHODS:
        selected = [r for r in records if r[method]]
        grouped = defaultdict(list)
        for row in selected:
            grouped[row["gene_id"]].append(row)
        labels = [(r["family"], unique_family(grouped.get(r["current_gene_ids"], []), method)) for r in eligible]
        called = sum(right != "NA" for _, right in labels)
        same = sum(left == right for left, right in labels)
        elapsed, rss, components = compute_cost(method, timings)
        yield dict(scope=scope, method=method, proteins=len({r["protein_id"] for r in selected}),
                   genes=len({r["gene_id"] for r in selected}),
                   historical_recovered=sum(r["current_gene_ids"] in grouped for r in historic) if not independent else "NA",
                   historical_total=len(historic) if not independent else "NA",
                   positive_recovered=len(totals["positive"] & grouped.keys()), positive_total=len(totals["positive"]),
                   negative_admitted=len(totals["negative"] & grouped.keys()), negative_total=len(totals["negative"]),
                   family_correct=same, family_assigned=called, family_total=len(eligible),
                   family_consistency=same / called if called else "NA",
                   family_coverage=called / len(eligible) if eligible else "NA", elapsed_seconds=elapsed,
                   peak_rss_mib=rss, cost_basis=test_label + ":" + components)


def draft_structure_shortlist(project, rows, sequences):
    candidates = []
    for scope in ("At", "Os"):
        ranked = [r for r in rows if r["scope"] == scope and r["status"] == "ambiguous"
                  and r["representative"] and r["integrity"] == "no_detected_disruption"
                  and r.get("phylogeny_status") != "supported" and r["competing_pfam"] != "NA"
                  and r["positive_bits"] != "NA" and r["negative_bits"] != "NA"
                  and 120 <= r["protein_length"] <= 700]
        candidates.extend(sorted(ranked, key=lambda r: abs(r["negative_bits"] - r["positive_bits"]))[:2])
    def query(row):
        sequence = sequences[row["scope"]][row["protein_id"]]
        taxon = 3702 if row["scope"] == "At" else 39947
        query = urlencode({"query": f"organism_id:{taxon} AND gene_exact:{row['gene_id']}", "format": "json", "size": 30})
        endpoint = "https://rest.uniprot.org/uniprotkb/search?" + query
        result = dict(sequence=sequence, existing_structure_lookup=endpoint)
        try:
            with urlopen(Request(endpoint, headers={"User-Agent": "Mozilla/5.0"}), timeout=12) as response:
                data = response.read()
            atomic_bytes(project / "runs/structure_lookup" / (row["protein_id"] + ".json"), data)
            exact = [item["primaryAccession"] for item in json.loads(data).get("results", [])
                     if item.get("sequence", {}).get("value") == sequence]
            known = []
            for accession in exact:
                url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
                try:
                    with urlopen(url, timeout=8) as response:
                        af = json.load(response)
                    if af:
                        known.append(accession)
                except OSError as error:
                    if getattr(error, "code", None) != 404:
                        raise
            return row | result | dict(existing_structure_ids=",".join(known) or "NA",
                       prediction_need="compare_existing_first" if known else "optional_if_structure_can_discriminate",
                       estimated_resources="NA" if known else "单序列；1 张约 16–24 GiB GPU（规划估算，随 MSA、模型和设置变化）",
                       decision_target="比较候选 SDR 域与竞争域的拓扑和重叠位置；成员裁定仍需序列证据")
        except (OSError, ValueError) as error:
            return row | result | dict(prediction_need="lookup_unresolved", decision_target=str(error))
    with ThreadPoolExecutor(max_workers=4) as pool:
        checked = list(pool.map(query, candidates))
    standalone = [r for r in checked if r["prediction_need"] == "optional_if_structure_can_discriminate"]
    write_fasta(project / "benchmark/structure_prediction_candidates.fasta",
                [(r["scope"] + "|" + r["protein_id"], r["sequence"]) for r in standalone])
    write_tsv(project / "benchmark/structure_prediction_candidates.tsv",
              """scope protein_id gene_id protein_length existing_structure_lookup existing_structure_ids
              prediction_need estimated_resources decision_target""".split(), checked)
    return checked


def publish(root, project, entries, references, ref_sequences, rules, reuse_phylogeny=True):
    snapshots = {}
    all_rows, compare, independent, site_rows = [], [], [], []
    known_control_clusters = {r["cluster"] for r in references if r["requested_cohort"] in
                              {"development", "development_case"} and "cluster" in r}
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    anchors = {"SDR31E": ("Q9FX01", (161, 165), "https://pmc.ncbi.nlm.nih.gov/articles/PMC2663740/"),
               "SDR93E": ("Q93VR3", (143, 145, 174, 178, 217), "https://pubmed.ncbi.nlm.nih.gov/16366586/")}
    all_sequences = {}
    old = root / PREVIOUS
    old_mapping = read_tsv(old / "reference/metadata/sdr_reference_gene_mapping.tsv")
    seq_evidence = defaultdict(set)
    for row in references:
        if row["label"] in {"positive", "negative"} and row["reference_id"] in ref_sequences:
            seq_evidence[ref_sequences[row["reference_id"]]].add(row["reference_id"] + "|" + row["label"])
    for scope in ("At", "Os", "external_curated"):
        directory = project / "runs" / scope
        snapshot = json.loads((directory / "evidence_snapshot.json").read_bytes())
        members, blast, timing = (snapshot[key] for key in ("members", "blast", "timings"))
        if scope == "external_curated":
            sequences = {rid: ref_sequences[rid] for rid in members}
            relations = {pid: [dict(gene_id=pid, transcript_id=pid, translation_status="NA")] for pid in sequences}
        else:
            sequences = dict(fasta(root / entries[scope]["files"]["protein"]))
            relations = annotation(mapping_path(root, scope))
        all_sequences[scope] = sequences
        phylogeny_file = directory / "phylogeny_snapshot.json"
        if reuse_phylogeny and phylogeny_file.is_file():
            cache = json.loads(phylogeny_file.read_bytes())
            members, timing["phylogeny"] = cache["members"], cache["timing"]
        else:
            with profile() as timing["phylogeny"]:
                apply_phylogeny(root, project, scope, members, sequences, blast, references, ref_sequences, rules)
            atomic_bytes(phylogeny_file, json_bytes(dict(members=members, timing=timing["phylogeny"])))
        records = []
        for pid, result in members.items():
            for transcript in relations[pid]:
                seq = sequences[pid]
                records.append(result | dict(protein_id=pid, gene_id=transcript["gene_id"], transcript_id=transcript["transcript_id"],
                                             translation_status=transcript["translation_status"],
                                             integrity=sequence_integrity(seq, transcript), representative=False,
                                             catalytic_evidence=";".join(sorted(seq_evidence.get(seq, []))) or "NA"))
        choose_representatives(records)
        for row in records:
            if row["family"] not in anchors:
                continue
            accession, positions, source = anchors[row["family"]]
            anchor = ref_sequences[accession]
            seq = sequences[row["protein_id"]]
            indices = aligner.align(anchor, seq)[0].indices
            mapped = {i + 1: j + 1 for i, j in zip(*indices, strict=True) if i >= 0 and j >= 0}
            for pos in positions:
                target_pos = mapped.get(pos)
                site_rows.append(dict(scope=scope, protein_id=row["protein_id"], family=row["family"],
                                      anchor=accession, anchor_position=pos, anchor_residue=anchor[pos-1],
                                      target_position=target_pos or "NA",
                                      target_residue=seq[target_pos - 1] if target_pos else "NA", source=source))
        all_rows.extend(records)
        compare.extend(comparisons(scope, records, old_mapping, references, timing))
        snapshots[scope] = timing
        if scope == "external_curated":
            labels = {r["reference_id"]: r for r in references if r["requested_cohort"] == "independent"}
            independent = [r | dict(expected_label=labels[r["protein_id"]]["label"],
                                     expected_family=labels[r["protein_id"]]["family"],
                                     cluster=labels[r["protein_id"]]["cluster"], publication=labels[r["protein_id"]]["publication"],
                                     near_prior_control=labels[r["protein_id"]]["cluster"] in known_control_clusters)
                           for r in records]
    b = project / "benchmark"
    write_tsv(b / "sdr_member_evidence.tsv", MEMBER_FIELDS, all_rows)
    write_tsv(b / "phase02b_method_comparison.tsv", COMPARE_FIELDS, compare)
    write_tsv(b / "ambiguous_members.tsv", MEMBER_FIELDS, [r for r in all_rows if r["status"] == "ambiguous"])
    write_tsv(b / "independent_validation.tsv", """protein_id cluster near_prior_control expected_label expected_family publication status
              family phylogeny_family phylogeny_support reasons""".split() + list(METHODS), independent)
    write_tsv(b / "family_site_observations.tsv",
              "scope protein_id family anchor anchor_position anchor_residue target_position target_residue source".split(),
              site_rows)
    shortlist = draft_structure_shortlist(project, all_rows, all_sequences)
    write_fasta(b / "representative_sdr.fasta", [(r["scope"] + "|" + r["gene_id"] + "|" + r["protein_id"],
                all_sequences[r["scope"]][r["protein_id"]]) for r in all_rows if r["representative"] and
                r["improved_phylogeny"] and r["scope"] != "external_curated"])
    atomic_bytes(b / "resource_usage.json", json_bytes(snapshots))
    return compare, shortlist
