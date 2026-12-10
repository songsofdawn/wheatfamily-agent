"""复用冻结序列和先导计算函数，按独立座对持续生成结果。"""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run
import json
import re
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/"pilot"
sys.path.insert(0,str(PILOT))
from pilot_common import *
from codon_alignment import CODONS, fasta, mafft, map_sequences, pair_result, scenario_inputs, positional
from estimate_rates import estimate_case, executable

RULES = HERE/"Phase05C_2_Analysis_Rules.md"
BASELINE = "130dde651412cef44bc11e0190878c003ba927b0"
PRIORITY = "homology_candidate_pair_QC_pending"
MANIFEST = PILOT/"sha256_manifest.tsv"


def tsv(name,data):
    write_table(HERE/(name+".tsv"),data)


def load(name):
    return list(rows(HERE/(name+".tsv")))


def protected():
    head = git("rev-parse","HEAD")
    remote = git("ls-remote","origin","refs/heads/main").split()[0]
    assert head==remote==BASELINE
    assert not git("diff","--name-only",BASELINE,"--")
    outside = [x for x in git("ls-files","--others","--exclude-standard").splitlines() if not x.startswith(rel(HERE)+"/")]
    signed = {r["path"]:r["sha256"] for r in rows(MANIFEST)}
    # 原始文件已逐件验收。只核验本轮读取的冻结主表和先导计量证据。
    inputs = ("normalized_pair_registry.tsv","pair_source_evidence.tsv","pair_eligibility.tsv","tree_sensitive_pair_audit.tsv",
              "group_membership_evidence.tsv","copy_slot_evidence.tsv","duplication_candidate_registry.tsv",
              "duplication_cluster_evidence.tsv","sequence_mapping_audit.tsv","codon_alignment_qc.tsv","pairwise_rates.tsv",
              "codeml_all_initializations.tsv","isoform_rate_sensitivity.tsv","focal_SDR117E_rates.tsv",
              "sequence_scenario_manifest.json","version_reconciliation.tsv","run_manifest.json","Validation_Report.md",
              "Phase05C_Pilot_Report.md","Phase05C_1A_Report.md","Phase05C_1B_Report.md","Phase05C_1C_Report.md",
              "Phase05C_Full_Analysis_Protocol.md","Phase05C_Handoff.md","codon_alignment.py","estimate_rates.py")
    for name in inputs:
        path = PILOT/name
        assert sha_file(path)==signed[rel(path)],name
    prior = load_json(PILOT/"run_manifest.json")
    for path,expected in [(MAFFT,prior["software"]["mafft"]["sha256"]),*
                          [(executable(m),prior["software"]["paml_executables"][m]["sha256"]) for m in ("codeml","yn00")]]:
        assert sha_file(path)==expected,rel(path)
    versions = prior["software"]
    git_state = dict(head=head,remote=remote,protected_tracked_changes=0,other_untracked=outside)
    dump(HERE/"startup.json",dict(git=git_state,source_inputs={rel(PILOT/n):signed[rel(PILOT/n)] for n in inputs},software=versions))
    return signed,versions


def batch(row):
    if row["pair_eligibility"]==PRIORITY:
        return "A_priority"
    if row["layer"]=="A":
        return "A_review"
    return row["layer"]


def set_plan():
    registry = list(rows(PILOT/"normalized_pair_registry.tsv"))
    evidence = list(rows(PILOT/"pair_source_evidence.tsv"))
    assert len(evidence)==9720 and len(registry)==2690
    assert len({r["pair_key"] for r in registry})==len(registry)
    by_layer = Counter(r["layer"] for r in registry if r["strict_04D"]=="True")
    assert by_layer=={"A":521,"B":125,"C":922}
    expected = Counter({"A_priority":394,"A_review":127,"B":125,"C":922,"P_sensitivity":485})
    compute = [r for r in registry if r["both_models_qc"]=="True"]
    assert Counter(map(batch,compute))==expected
    family = Counter(r["family"] for r in compute if batch(r)=="A_priority")
    assert family==dict(zip(FAMILIES,(107,171,89,27)))
    tsv("formal_pair_registry",[r|dict(analysis_batch=batch(r),compute_planned=r["both_models_qc"]=="True") for r in registry])
    review = [r for r in registry if batch(r)=="A_review"]
    tsv("A_review_decisions",[r|dict(review_decision="retain_review",diagnostic_only=True,
        explanation="E树较近同谱系竞争拷贝已有双指标支持" if r["E_tree_closer_supported_competitors"]!=NA
        else "缺少可对账的严格候选组或双侧支持；现有证据不足以升级") for r in review])
    print("已冻结计算范围",dict(expected),"；优先A家族分布",dict(family),flush=True)
    plan = dict(pair_counts=dict(expected),rules_sha256=sha_file(RULES),registry_sha256=sha_file(HERE/"formal_pair_registry.tsv"))
    dump(HERE/"formal_plan.json",plan)
    return compute


def sequence_cache(registry):
    loci = unique(rows(SENS/"locus_features.tsv"),lambda r:r[KEY])
    models = unique(rows(SENS/"isoform_features.tsv"),lambda r:(r[KEY],r["transcript_id"]))
    required = {(r[f"stable_locus_{side}"],r[f"evidence_transcript_id_{side}"]):"E" for r in registry for side in ("a","b")}
    paths = {models[k][f"source_{kind}"] for k in required for kind in ("cds","protein")}
    expected = {r["local_path"]:r["local_sha256"] for r in rows(GENOMES) if r["local_path"] in paths}
    meta = dict(official=expected,locus_table_sha=sha_file(SENS/"locus_features.tsv"),isoform_table_sha=sha_file(SENS/"isoform_features.tsv"),
                frozen_cds=sha_file(B2/"integration/sequences/Triticeae_SDR_evidence_CDS.fasta"),
                keys=[list(k) for k in sorted(required)])
    dest = HERE/"sequence_cache.json"
    if dest.exists():
        cached = load_json(dest)
        if cached["inputs"]==meta and cached["audit_sha"]==sha_file(HERE/"sequence_mapping_audit.tsv"):
            seqs = {tuple(k):tuple(v) for k,v in cached["data"]}
            signed = {(r[KEY],r["transcript_id"]):r for r in load("sequence_mapping_audit")}
            for k,(raw,processed,pep) in seqs.items():
                assert [sha_text(s.encode()) for s in (raw,processed,pep)]==[signed[k][n] for n in
                       ("CDS_SHA256","processed_CDS_SHA256","protein_SHA256")],k
            return seqs
    seqs,audit = map_sequences(required,models,loci)
    tsv("sequence_mapping_audit",audit)
    dump(dest,dict(inputs=meta,audit_sha=sha_file(HERE/"sequence_mapping_audit.tsv"),data=list(seqs.items())))
    print(f"官方序列一次提取并对账 {len(seqs)} 个E模型。",flush=True)
    return seqs


def reuse_pilot(r,seqs,ends,signed,old_rates,old_starts,old_qc):
    key = r["pair_id"]
    if key not in old_qc:
        return None
    prior = old_qc[key]
    path = ROOT/prior["run_dir"]
    for n in ("official_full_CDS.fasta","processed_CDS.fasta","protein_alignment.fasta",
              "codon_alignment_raw.fasta","codon_alignment_filtered.fasta","mafft_command.json"):
        p = path/n
        assert sha_file(p)==signed[rel(p)],rel(p)
    assert fasta(path/"official_full_CDS.fasta")=={k:seqs[m][0] for k,m in zip("AB",ends,strict=True)}
    assert fasta(path/"processed_CDS.fasta")=={k:seqs[m][1] for k,m in zip("AB",ends,strict=True)}
    command = load_json(path/"mafft_command.json")
    assert command["args"]==["--quiet","--globalpair","--maxiterate","1000","--thread","1","--out",
                              "protein_alignment.fasta","proteins.fasta"]
    assert prior["backtranslation_ok"]=="True"
    numeric = ("effective_codons","alignment_aa_columns","protein_A_aa","protein_B_aa","removed_columns")
    qc = prior | {k:int(prior[k]) for k in numeric} | {k:float(prior[k]) for k in ("coverage_A","coverage_B")}
    return qc,[x for x in old_rates if x["pair_id"]==key],[x for x in old_starts if x["pair_id"]==key]


def run_pair(r,seqs,signed,versions,old_rates,old_starts,old_qc):
    key = r["pair_id"]
    base = HERE/"runs"/key
    base.mkdir(parents=True,exist_ok=True)
    ends = [(r[f"stable_locus_{s}"],r[f"evidence_transcript_id_{s}"]) for s in ("a","b")]
    token = dict(ends=[list(m) for m in ends],CDS_SHA256=[sha_text(seqs[m][0].encode()) for m in ends],
                 protein_SHA256=[sha_text(seqs[m][2].encode()) for m in ends],
                 rules_sha256=sha_file(RULES),mafft_SHA256=versions["mafft"]["sha256"],
                 PAML_SHA256={k:v["sha256"] for k,v in versions["paml_executables"].items()},
                 code_sha256={n:sha_file(p) for n,p in (("runner",Path(__file__)),("alignment",PILOT/"codon_alignment.py"),
                                                       ("estimation",PILOT/"estimate_rates.py"))},
                 genetic_code=1)
    receipt = base/"receipt.json"
    if receipt.exists():
        saved = load_json(receipt)
        if saved["inputs"]==token and all(sha_file(ROOT/p)==h for p,h in saved["fingerprints"].items()):
            return saved["qc"],saved["rates"],saved["starts"]
    reuse = reuse_pilot(r,seqs,ends,signed,old_rates,old_starts,old_qc)
    if reuse is not None:
        qc,est,starts = reuse
        path = ROOT/qc["run_dir"]
        origin = "validated_pilot"
    else:
        path = base
        origin = "full"
        cdss,pep = scenario_inputs(path,seqs,ends)
        aligned = mafft(path,pep)
        qc = pair_result(path,aligned,cdss)
        qc |= dict(pair_id=key,pair_key=r["pair_key"],scenario="E",family=r["family"],layer=r["layer"],
                   focal_id=r["focal_id"],transcript_A=ends[0][1],transcript_B=ends[1][1],run_dir=rel(path))
        est,starts = (estimate_case(fasta(path/"codon_alignment_filtered.fasta"),qc|{k:str(v) for k,v in qc.items()
                                      if isinstance(v,bool)},path/"estimators") if qc["pair_codon_qc"]!="below_grid" else ([],[]))
    positions = [(i,a,b) for i,(a,b) in enumerate(positional(list(fasta(path/"protein_alignment.fasta").values())),1)
                 if a is None or b is None]
    qc |= dict(layer_batch=batch(r),analysis_origin=origin,
               removed_alignment_columns=";".join(str(i) for i,_,_ in positions) or NA,
               full_CDS_equal=seqs[ends[0]][0]==seqs[ends[1]][0],
               coding_differences_excluded=qc["identical_comparable_CDS"] in (True,"True") and
                                           seqs[ends[0]][1]!=seqs[ends[1]][1],phylogeny_review=r["pair_eligibility"])
    for x in est+starts:
        x.update(layer_batch=batch(r),analysis_origin=origin)
    files = set(path/n for n in ("official_full_CDS.fasta","processed_CDS.fasta","protein_alignment.fasta",
                                  "codon_alignment_raw.fasta","codon_alignment_filtered.fasta","mafft_command.json"))
    for x in est+starts:
        for n in ("control_file","output_file","log_file"):
            if x.get(n) not in (None,"",NA) and (ROOT/x[n]).is_file():
                files.add(ROOT/x[n])
    if origin=="validated_pilot":
        assert all(sha_file(p)==signed[rel(p)] for p in files),key
    dump(receipt,dict(inputs=token,qc=qc,rates=est,starts=starts,fingerprints={rel(p):sha_file(p) for p in sorted(files)}))
    return qc,est,starts


def main():
    start = perf_counter()
    signed,versions = protected()
    registry = set_plan()
    seqs = sequence_cache(registry)
    qc,rates,starts = [],[],[]
    exceptions = []
    source_qc = {r["pair_id"]:r for r in rows(PILOT/"codon_alignment_qc.tsv") if r["scenario"]=="E"}
    source_rates = [r for r in rows(PILOT/"pairwise_rates.tsv") if r["scenario"]=="E"]
    source_starts = [r for r in rows(PILOT/"codeml_all_initializations.tsv") if r["scenario"]=="E"]
    groups = ("A_priority","B","A_review","C","P_sensitivity")
    with ThreadPoolExecutor(max_workers=8) as pool:
        for group in groups:
            eligible = [r for r in registry if batch(r)==group]
            jobs = [(r,pool.submit(run_pair,r,seqs,signed,versions,source_rates,source_starts,source_qc)) for r in eligible]
            for i,(r,job) in enumerate(jobs,1):
                try:
                    a,b,c = job.result()
                    qc.append(a)
                    rates.extend(b)
                    starts.extend(c)
                except Exception as exc:
                    exceptions.append(dict(pair_id=r["pair_id"],layer_batch=group,error=f"{type(exc).__name__}: {exc}"))
                if i%100==0 or i==len(eligible):
                    print(f"{group} {i}/{len(eligible)}，累计 {round(perf_counter()-start,1)} 秒，工作异常 {len(exceptions)}",flush=True)
            tsv("codon_alignment_qc",qc)
            tsv("pairwise_rates_raw",rates)
            tsv("codeml_all_initializations",starts)
            tsv("batch_exceptions",exceptions)
    dump(HERE/"compute_receipt.json",dict(seconds=round(perf_counter()-start,1),workers=8,completed_QC=len(qc),
        estimate_method_rows=len(rates),initialization_rows=len(starts),exceptions=len(exceptions)))


if __name__=="__main__":
    main()
