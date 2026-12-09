"""在新序列上重演既有证据层；输出限制在 Phase 02C。"""
from collections import defaultdict
from pathlib import Path
import gzip
import io

import yaml
from pyhmmer.plan7 import HMMFile

from common_c import B, OUT, ROOT, SDR, load, read_tsv
from families.classify_candidates import group, sequence_integrity
from families.inputs import fasta
from families.run_blast_search import run_blast
from families.run_hmm_search import digital, load_models, run_hmm
from phase02b_benchmark import ADMITTED, classify_protein, equivalent_legacy, query_panel, sensitivity
from phase02b_phylogeny import apply_phylogeny


CFG = yaml.safe_load((OUT / "config/phase02c_rules.yaml").read_bytes())
RULES = yaml.safe_load((ROOT / CFG["base_rules"]).read_bytes())


def reference():
    meta = read_tsv(B / "reference/sdr_reference_metadata.tsv")
    seq = dict(fasta(B / "reference/sdr_reference_expanded.fasta"))
    for row in meta:
        if row["label"] != "negative":
            continue
        path = B / f"reference/raw/{row['reference_id']}.json"
        if path.exists():
            data = load(path)
            if "sequence" in data:
                seq[row["reference_id"]] = data["sequence"]["value"]
    # 搜索中用过的原始负对照，有时只保存在早期运行快照。
    for scope in ("At","Os","external_curated"):
        path = B / f"runs/{scope}/negative_blast/blast_queries.fasta"
        if path.exists():
            seq.update(fasta(path))
    return meta, seq


def old_model_records():
    for sid in ("At", "Os"):
        directory = ROOT / load(SDR / f"benchmark/{sid}/latest.json")["path"] / "rebuilt"
        yield directory, read_tsv(directory / "family_model_registry.tsv")


def pfam():
    return {r["accession"]: r for r in read_tsv(SDR / "reference/metadata/sdr_model_registry.tsv")
            if r["role"] in {"core","broad","confounder"}}


def auxiliary():
    for acc in ("PF07993","PF03015"):
        with HMMFile(io.BytesIO(gzip.decompress((B / f"reference/raw/{acc}.hmm.gz").read_bytes()))) as handle:
            yield from handle


def screen(scope, sequences, relation, tree=True):
    directory = OUT / "runs" / scope
    directory.mkdir(exist_ok=True)
    rows, refs = reference()
    # 新项目面板的序列不作为证据查询。对照阳性近邻由外部校验单列。
    metadata = {r["reference_id"]: r for r in rows if r["reference_id"] in refs}
    panel = query_panel(rows, refs, scope)
    good = {k:v for k,v in panel.items() if metadata[k]["label"] != "negative"}
    negative = {k:v for k,v in panel.items() if metadata[k]["label"] == "negative"}
    old_reference = {k:v for k,v in fasta(SDR / "reference/proteins/sdr_reference_proteins.fasta")
                     if k in metadata and metadata[k]["partition"] != "independent"}
    targets = digital(sequences)
    pf_meta = pfam()
    profiles = list(load_models(ROOT / r["path"] for r in pf_meta.values()))
    threads, evalue = RULES["threads"], RULES["hmm_reporting_evalue"]
    multi = run_hmm(profiles, targets, directory, "multi", threads, evalue, gathering=True)
    single = [r for r in multi if r["model"].startswith("PF00106.")]
    focus = [m for m in profiles if pf_meta[m.accession.split(".")[0]]["role"] != "confounder"]
    sensitive = sensitivity(focus, targets, directory)
    extra = run_hmm(auxiliary(), targets, directory, "far", threads, evalue, gathering=True)
    old_modes = [r for _, model_rows in old_model_records() for r in model_rows
                 if r["status"] == "experimental_calibrated"]
    old_names = {r["model"]:r["family"] for r in old_modes}
    old_cuts = {r["model"]:(float(r["sequence_min"]),float(r["domain_min"])) for r in old_modes}
    old_hmm = run_hmm(load_models(ROOT / r["path"] for r in old_modes), targets, directory, "old_hmm",
                      threads, evalue, thresholds=old_cuts)
    active = [r for r in read_tsv(B / "reference/hmm_family_coverage.tsv") if r["status"] == "calibrated"]
    new_names = {r["model"]:r["family"] for r in active}
    new_cuts = {r["model"]:(float(r["sequence_cutoff"]),float(r["domain_cutoff"])) for r in active}
    family = run_hmm(load_models(B / f"runs/models/{r['model']}.hmm" for r in active), targets, directory,
                     "family", threads, evalue, thresholds=new_cuts)
    hits = {}
    for name, queries in (("old_blast",old_reference),("expanded_blast",good),("negative_blast",negative)):
        sub = directory / name
        sub.mkdir(exist_ok=True)
        hits[name], _ = run_blast(ROOT, sequences, queries, sub, RULES) if queries else ([], [])
    old = group(equivalent_legacy(sequences,relation,single,multi,old_hmm,hits["old_blast"],pf_meta,old_names,metadata,ROOT))
    expanded = group(equivalent_legacy(sequences,relation,single,multi,old_hmm,hits["expanded_blast"],
                                      pf_meta,old_names,metadata,ROOT))
    ga_keys = {(r["protein_id"],r["model"],r["protein_from"],r["protein_to"]) for r in multi if r["passed"]}
    additional = [r for r in sensitive if (r["protein_id"],r["model"],r["protein_from"],r["protein_to"]) not in ga_keys]
    pfam_by, fam_by = group(multi+additional+extra),group(family)
    blast_by = group(hits["expanded_blast"]+hits["negative_blast"])
    output = {}
    for pid, seq in sequences.items():
        row = classify_protein(seq,pfam_by[pid],fam_by[pid],blast_by[pid],pf_meta,new_names,metadata,RULES)
        row.update(protein_id=pid,
                   integrity=sequence_integrity(seq, relation[pid][0]),
                   legacy_single_pfam=any(r["PF00106"] for r in old[pid]),
                   legacy_multi_pfam=any(r["multi_pfam"] for r in old[pid]),
                   legacy_combined=any(r["combined"] for r in old[pid]),
                   phase02_blastp=any(r["blastp"] for r in old[pid]),
                   phase02_family_hmm=any(r["family_hmm"] for r in old[pid]),
                   expanded_legacy_rule=any(r["combined"] for r in expanded[pid]),
                   legacy_family=next((r["family"] for r in old[pid] if r["combined"]), "NA"),
                   expanded_legacy_family=next((r["family"] for r in expanded[pid] if r["combined"]), "NA"),
                   phylogeny_status="NA", phylogeny_family="NA", phylogeny_support="NA",
                   improved_combined=row["status"] in ADMITTED)
        row["improved_phylogeny"] = row["improved_combined"]
        output[pid] = row
    if tree:
        apply_phylogeny(ROOT,OUT,scope,output,sequences,blast_by,rows,refs,RULES)
    return output
