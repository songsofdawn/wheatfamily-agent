"""用原模型重测 PIP 功能参考及非 PIP NmrA 对照，写入独立审计层。"""
from collections import defaultdict
from contextlib import nullcontext
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

from Bio.Align import PairwiseAligner
import pyhmmer

OUT = Path(__file__).resolve().parent.relative_to(Path.cwd())
SDR = OUT.parent
PHASE04D = SDR / "phase04d"
PREVIOUS = PHASE04D / "04_calibration"
sys.path.insert(0, str(PHASE04D.resolve()))
from base import C, emit, fasta, put_fasta, sha, tsv
from calibration import components, identity, search, seq_objects

REFERENCES = {
    "P52575": ("IFR_function_positive", "IFR", "晶体结构和酶活突变，Lys144 对催化重要", "https://pubmed.ncbi.nlm.nih.gov/16600295/"),
    "P52576": ("IFR_function_positive", "IFR", "豌豆重组 IFR 产物与立体选择性", "https://pubmed.ncbi.nlm.nih.gov/8037464/"),
    "Q4W2K4": ("PIP_family_function_positive", "LAR1", "葡萄 LAR1 重组酶及底物和辅因子晶体结构", "https://pubmed.ncbi.nlm.nih.gov/20138891/;https://www.rcsb.org/structure/3I52"),
    "Q84V83": ("PIP_family_function_positive", "LAR", "同物种纯化酶及克隆对应的底物产物实验", "https://pubmed.ncbi.nlm.nih.gov/12788945/"),
    "Q9LD14": ("PIP_family_function_positive", "PLR1", "重组蛋白的双功能还原与对映选择性，结构条目直接映射 accession", "https://www.jbc.org/article/S0021925819883199/fulltext;https://www.rcsb.org/structure/1QYD"),
    "Q9LL41": ("PIP_family_function_positive", "PCBER", "松树 PCBER 重组酶催化，旧 accession O81651", "https://pubmed.ncbi.nlm.nih.gov/10066819/"),
    "P52580": ("IFR_like_homology", "IFR-like", "家族同源对照，当前审计无对应底物产物证据", "https://www.uniprot.org/uniprotkb/P52580/entry"),
    "Q8VYH7": ("IFR_like_homology", "IFR-like", "家族同源和表达研究，当前审计无对应底物产物证据", "https://www.uniprot.org/uniprotkb/Q8VYH7/entry"),
    "Q5AU62": ("non_PIP_NmrA_negative", "NmrA", "基因删除改变氮源调控，已有 NmrA/NAD/AreA 晶体结构", "https://pmc.ncbi.nlm.nih.gov/articles/PMC107119/;https://www.rcsb.org/structure/2VUT"),
    "P23762": ("non_PIP_NmrA_negative", "NMR1", "双杂交和体外结合直接支持抑制 NIT2 对 DNA 的结合", "https://pubmed.ncbi.nlm.nih.gov/7612627/;https://www.ncbi.nlm.nih.gov/gene/3877421"),
    "Q9HBL8": ("non_PIP_NmrA_negative", "HSCARG/NMRAL1", "NADP(H) 感应的晶体结构，以及辅因子结合突变和细胞关联实验", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1885584/;https://www.sciencedirect.com/science/article/pii/S0022283609002174"),
}
PFAMS = ("PF05368", "PF01370", "PF00106", "PF13561", "PF07993", "PF03015")
CLASSIFIERS = {
    "B32_only": "B32_pass",
    "PF05368_GA_only": "PF05368_pass",
    "PF01370_GA_only": "PF01370_pass",
    "core_or_FAR": "architecture_pass",
    "B32_AND_core_or_FAR": "B32_and_architecture",
    "B32_AND_PF05368": "B32_and_PF05368",
    "exploratory_B32_AND_coextensive_NmrA": "exploratory_pass",
}


def digest(sequence):
    return hashlib.sha256(sequence).hexdigest()


def load_panel():
    archived = {r["panel_id"]: r for r in tsv(PREVIOUS / "reference_and_holdout_panel.tsv")}
    archived_fasta = dict(fasta(PREVIOUS / "reference_panel.fasta"))
    panel, sequences = {}, {}
    for accession, (role, function, evidence, publication) in REFERENCES.items():
        path = OUT / "references" / f"{accession}.json"
        entry = json.loads(path.read_text(encoding="utf-8"))
        version = entry["entryAudit"]
        sequence = entry["sequence"]["value"].encode("ascii")
        assert entry["primaryAccession"] == accession and len(sequence) == entry["sequence"]["length"]
        if accession in archived_fasta:
            assert sequence == archived_fasta[accession]
        panel[accession] = dict(
            panel_id=accession, accession=accession, role=role,
            functional_label=("PIP" if role.endswith("positive") else
                              "non_PIP" if role.endswith("negative") else "unlabelled"),
            activity=function, species=entry["organism"]["scientificName"],
            sequence_representation="UniProtKB_canonical", sequence_version=version["sequenceVersion"],
            entry_version=version["entryVersion"], sequence_last_updated=version["lastSequenceUpdateDate"],
            evidence=evidence, evidence_url=publication, database=entry["entryType"],
            sequence_url=f"https://rest.uniprot.org/uniprotkb/{accession}.json",
            source_file=path.as_posix(), source_sha256=sha(path),
            phase04d_independent=archived.get(accession, {}).get("independent_representative", "new"),
            database_PF05368=any(r["id"] == "PF05368" for r in entry["uniProtKBCrossReferences"]),
        )
        sequences[accession] = sequence
    for name, row in archived.items():
        role = row["panel_role"]
        if row["independent_representative"] != "True" or role not in {"competing_SDR_family", "hard_negative"}:
            continue
        sequence = archived_fasta[name]
        assert digest(sequence) == row["sequence_sha256"]
        sequences[name] = sequence
        panel[name] = dict(
            panel_id=name, accession=row["accession"], role=role, functional_label="non_PIP",
            activity=row["activity"], species=row["species"], sequence_representation=row["sequence_representation"],
            sequence_version="NA_PDB_construct", evidence=row["evidence"], evidence_url=row["publication"],
            database=row["source_database"], sequence_url=row["source_asset"],
            source_file=(PREVIOUS / "reference_panel.fasta").as_posix(), phase04d_independent="True",
        )
    for name, row in panel.items():
        row.update(amino_acids=len(sequences[name]), sequence_sha256=digest(sequences[name]))
    return panel, sequences


def mark_independence(panel, sequences, b32_path):
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1)
    training = dict(fasta(b32_path.with_suffix(".fa")))
    expanded = dict(fasta(SDR / "phase02b/reference/sdr_reference_expanded.fasta"))
    prior = {r["reference_id"]: expanded[r["reference_id"]]
             for r in tsv(SDR / "phase02b/reference/sdr_reference_metadata.tsv")
             if r["family"] == "SDR460A" and r["reference_id"] in expanded}
    clusters, _ = components(training | sequences, aligner)
    training_clusters = {clusters[name] for name in training}
    eligible = defaultdict(list)
    for name, row in panel.items():
        nearest, ident = max(((seed, identity(aligner, seq, sequences[name])[0])
                              for seed, seq in training.items()), key=lambda x: x[1])
        related = [ref for ref, seq in prior.items()
                   if (lambda xy: xy[0] >= .70 and xy[1] >= .75)(identity(aligner, seq, sequences[name]))]
        near_training = clusters[name] in training_clusters
        row.update(sequence_cluster=clusters[name], nearest_B32_seed=nearest,
                   nearest_B32_seed_global_identity=round(ident, 6), linked_B32_training_cluster=near_training,
                   related_phase02b_references=";".join(related) or "NA", independent_representative=False)
        if row["functional_label"] != "unlabelled" and not near_training and not related:
            eligible[clusters[name]].append(name)
    for names in eligible.values():
        if len({panel[name]["functional_label"] for name in names}) == 1:
            panel[min(names)]["independent_representative"] = True


def run_models(targets, b32):
    models, all_hits = [], []
    source = Path(b32["path"])
    assert sha(source) == b32["sha256"]
    with pyhmmer.plan7.HMMFile(source) as handle:
        model = next(handle)
    cutoffs = tuple(float(b32[key]) for key in ("sequence_cutoff", "domain_cutoff"))
    models.append(dict(model="B32", version=b32["origin"], length=model.M, path=source.as_posix(),
                       sha256=b32["sha256"], sequence_cutoff=cutoffs[0], domain_cutoff=cutoffs[1]))
    all_hits.extend(search(model, targets, "B32", cutoffs))
    for row in tsv(SDR / "phase03b1/config/pfam_versions.tsv"):
        accession = row["accession"].split(".")[0]
        if accession not in PFAMS:
            continue
        source = Path(row["path"])
        assert sha(source) == row["local_sha256"]
        with (gzip.open(source, "rb") if source.suffix == ".gz" else nullcontext(source)) as model_input:
            with pyhmmer.plan7.HMMFile(model_input) as handle:
                model = next(handle)
        cutoffs = (float(row["ga_sequence"]), float(row["ga_domain"]))
        assert tuple(model.cutoffs.gathering) == cutoffs
        models.append(dict(model=accession, version=row["model_version"], length=model.M, path=source.as_posix(),
                           sha256=row["local_sha256"], sequence_cutoff=cutoffs[0], domain_cutoff=cutoffs[1]))
        reported = search(model, targets, accession, cutoffs)
        gathered = {}
        native = next(iter(pyhmmer.hmmsearch([model], targets, cpus=1, bit_cutoffs="gathering")))
        for hit in native.reported:
            for dom in hit.domains.reported:
                a = dom.alignment
                name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
                key = (name, a.target_from, a.target_to, a.hmm_from, a.hmm_to)
                gathered[key] = dict(model=accession, sequence=name, seq_bits=hit.score, domain_bits=dom.score,
                                     i_evalue=dom.i_evalue, coverage=(a.hmm_to-a.hmm_from+1)/model.M,
                                     seq_from=a.target_from, seq_to=a.target_to, model_from=a.hmm_from,
                                     model_to=a.hmm_to, score_pass=True)
        for hit in reported:
            key = tuple(hit[k] for k in ("sequence", "seq_from", "seq_to", "model_from", "model_to"))
            hit["score_pass"] = key in gathered
            hit["coverage"] = (hit["model_to"]-hit["model_from"]+1)/model.M
            gathered.pop(key, None)
        all_hits.extend(reported + list(gathered.values()))
    assert {m["model"] for m in models} == {"B32", *PFAMS}
    emit(OUT / "model_sources.tsv", models)
    emit(OUT / "model_hits.tsv", all_hits)
    return all_hits


def overlap(a, b):
    count = max(0, min(a["seq_to"], b["seq_to"]) - max(a["seq_from"], b["seq_from"]) + 1)
    lengths = [h["seq_to"] - h["seq_from"] + 1 for h in (a, b)]
    return count, count / min(lengths), count / (sum(lengths) - count)


def score_sequence(hits):
    best = {}
    for model in ("B32", *PFAMS):
        hs = [h for h in hits if h["model"] == model]
        best[model] = max(hs, key=lambda h: (h["score_pass"], h["domain_bits"]), default={})
    passing = [hit for hit in hits if hit["score_pass"]]
    core = any(h["model"] in ("PF00106", "PF13561") and h["coverage"] >= .60 for h in passing)
    # 冻结分类用最后一个合格 FAR 域，并排除达到 compatible overlap 条件的双域。
    far = {h["model"]: h for h in passing if h["model"] in ("PF07993", "PF03015") and h["coverage"] >= .50}
    far_pair = False
    if len(far) == 2:
        n, smaller, _ = overlap(far["PF07993"], far["PF03015"])
        far_pair = not (n >= 35 and smaller >= .30)
    b32, nmra = best["B32"], best["PF05368"]
    count, smaller, jaccard = overlap(b32, nmra) if b32 and nmra else (None, None, None)
    b32_pass, nmra_pass = b32.get("score_pass", False), nmra.get("score_pass", False)
    row = dict(core_pass=core, FAR_pair=far_pair, architecture_pass=core or far_pair,
               B32_and_architecture=b32_pass and (core or far_pair), B32_and_PF05368=b32_pass and nmra_pass,
               B32_PF05368_shared_residues=count, B32_PF05368_fraction_of_shorter=smaller,
               B32_PF05368_Jaccard=jaccard, exploratory_pass=bool(
                   b32_pass and nmra_pass and b32["coverage"] >= .70 and nmra["coverage"] >= .70 and jaccard >= .70))
    for model, hit in best.items():
        row[f"{model}_pass"] = hit.get("score_pass", False)
        for field in ("seq_bits", "domain_bits", "coverage", "seq_from", "seq_to"):
            row[f"{model}_{field}"] = hit.get(field, "NA")
    return row


def wilson(events, n):
    if not n:
        return "NA", "NA", "NA"
    z = 1.959963984540054
    p = events/n
    scale = 1+z*z/n
    center = (p+z*z/(2*n))/scale
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/scale
    return tuple(round(x, 6) for x in (p, max(0, center-half), min(1, center+half)))


def confusion_matrix(panel, comparison):
    truth = {k: v for k, v in panel.items() if v["functional_label"] != "unlabelled"}
    independent = {k for k, v in truth.items() if v["independent_representative"]}
    challenges = {k for k, v in truth.items() if v["role"] == "non_PIP_NmrA_negative"}
    old_negatives = {k for k, v in truth.items() if v["functional_label"] == "non_PIP"} - challenges
    positives = {k for k, v in truth.items() if v["functional_label"] == "PIP"}
    cohorts = {
        "all_labelled_descriptive": set(truth),
        "cluster_independent_expanded": independent,
        "cluster_independent_legacy_without_NmrA": independent - challenges,
        "cluster_independent_NmrA_challenge": independent - old_negatives,
        "all_positives_NmrA_challenge_descriptive": positives | challenges,
    }
    rows = []
    for cohort, samples in cohorts.items():
        for classifier, flag in CLASSIFIERS.items():
            pos = samples & positives
            neg = samples - pos
            tp = sum(comparison[k][flag] for k in pos)
            fp = sum(comparison[k][flag] for k in neg)
            tn, fn = len(neg)-fp, len(pos)-tp
            row = dict(cohort=cohort, classifier=classifier, n=len(samples), n_positive=len(pos),
                       n_negative=len(neg), n_non_PIP_NmrA=len(samples & challenges), TP=tp, FN=fn, TN=tn, FP=fp)
            for metric, events, n in (("sensitivity", tp, len(pos)), ("specificity", tn, len(neg)),
                                      ("accuracy", tp+tn, len(samples)), ("precision", tp, tp+fp)):
                row.update(zip((metric, f"{metric}_CI95_low", f"{metric}_CI95_high"), wilson(events, n)))
            row["FP_ids"] = ";".join(sorted(k for k in neg if comparison[k][flag])) or "NA"
            row["FN_ids"] = ";".join(sorted(k for k in pos if not comparison[k][flag])) or "NA"
            rows.append(row)
    return rows


def main():
    panel, sequences = load_panel()
    b32 = next(r for r in tsv(SDR / "phase03b2/config/hmm_model_policy.tsv") if r["model"] == "B32")
    mark_independence(panel, sequences, Path(b32["path"]))
    emit(OUT / "reference_panel_v2.tsv", panel.values())
    put_fasta(OUT / "reference_panel_v2.fasta", sequences.items())
    focal = C / "SDR460A/provisional"
    fasta_by_tip = dict(fasta(focal / "input.fasta"))
    wheat = {r["tree_tip"]: r for r in tsv(PREVIOUS / "SDR460A_locus_evidence.tsv")}
    assert len(wheat) == 122 and sum(r["cohort"] == "evidence_rich" for r in wheat.values()) == 105
    queries = sequences | {tip: fasta_by_tip[tip] for tip in wheat}
    by_query = defaultdict(list)
    for hit in run_models(seq_objects(queries), b32):
        by_query[hit["sequence"]].append(hit)
    results = {name: score_sequence(by_query[name]) for name in queries}
    emit(OUT / "architecture_confusion_matrix.tsv", confusion_matrix(panel, results))
    emit(OUT / "calibration_comparison.tsv", [
        dict(sequence=name, reference_role=panel[name]["role"] if name in panel else "wheat_candidate_unlabelled",
             accession=panel[name]["accession"] if name in panel else "NA",
             protein_id=wheat.get(name, {}).get("protein_id", "NA"), locus=wheat.get(name, {}).get("gene_id", "NA"),
             species=wheat.get(name, {}).get("species", panel.get(name, {}).get("species", "NA")),
             cohort=wheat.get(name, {}).get("cohort", "reference"),
             frozen_strict=wheat.get(name, {}).get("frozen_strict", "NA"), **row)
        for name, row in results.items()
    ])
    print(f"PyHMMER {pyhmmer.__version__}：{len(panel)} 条参考、{len(wheat)} 条麦族候选、7 个原始 HMM。")


if __name__ == "__main__":
    main()
