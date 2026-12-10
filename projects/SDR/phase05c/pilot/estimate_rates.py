"""运行 CODEML、YN00 与 Biopython NG86，保存估算质量和不确定度。"""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import math
from random import Random
import re
from statistics import quantiles
from subprocess import TimeoutExpired, run
from time import perf_counter
import warnings

from Bio.Align import Alignment
from Bio.Align.analysis import calculate_dn_ds
from Bio.Phylo.PAML import yn00

from codon_alignment import compare_codons, fasta
from pilot_common import *

STARTS = (("default",2.,.4),("low_omega",1.2,.1),("high_omega",5.,1.5))
METHODS = ("CODEML_F3x4","PAML_YN00","Biopython_NG86")
NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
DIAG_SEED = 31523


def number(value):
    try:
        value = float(value)
    except (TypeError,ValueError):
        return None
    return value if math.isfinite(value) else None


def phylip(path,sequences):
    assert sequences.keys()=={"A","B"} and len(sequences["A"])==len(sequences["B"])
    n = len(sequences["A"])
    assert n and n%3==0
    path.write_text(f"2 {n}\n"+"".join(f"{k:<10}  {v}\n" for k,v in sequences.items()),encoding="ascii")


def control(mode,kappa=None,omega=None,get_se=1):
    if mode=="yn00":
        return dict(seqfile="pair.phy",outfile="yn00.out",verbose=0,icode=0,weighting=0,commonf3x4=0)
    return dict(seqfile="pair.phy",outfile="codeml.out",noisy=3,verbose=1,runmode=-2,seqtype=1,CodonFreq=2,
                clock=0,model=0,NSsites=0,icode=0,Mgene=0,fix_kappa=0,kappa=kappa,fix_omega=0,omega=omega,
                fix_alpha=1,alpha=0,getSE=get_se,cleandata=1,Small_Diff=1e-6)


def executable(mode):
    release = load_json(TOOLS/"paml_release.json")
    return TOOLS/f"paml-{release['tag'][1:]}-win-x86_64/bin/{mode}.exe"


def parse_codeml(path):
    raw = path.read_text(encoding="utf8",errors="replace")
    lines = [line.strip() for line in raw.splitlines() if "dN/dS=" in line and "dN =" in line and "dS =" in line]
    if not lines:
        raise ValueError("CODEML 未输出成对 dN/dS 行")
    fields = dict(re.findall(r"(dN/dS|dN|dS|t|S|N|kappa)\s*=\s*("+NUM+r")",lines[-1]))
    lnl = re.findall(r"lnL(?:\s*\([^\n]*?\))?\s*=\s*("+NUM+r")",raw)
    if not lnl:
        lnl = re.findall(r"lnL\s*\([^\n]*?\)\s*:\s*("+NUM+r")",raw)
    model_omega = number(fields.get("dN/dS"))
    fitted = re.search(r"lnL\s*=\s*"+NUM+r"\s*\n\s*("+NUM+r")\s+("+NUM+r")\s+("+NUM+r")",raw)
    rate_se = re.findall(r"dN\s*=\s*("+NUM+r")\s*\+\-\s*("+NUM+r")\s+dS\s*=\s*("+NUM+r")\s*\+\-\s*("+NUM+r")\s*\(by method 2\)",raw)
    precise = [number(x) for x in rate_se[-1]] if rate_se else [number(fields.get("dN")),None,number(fields.get("dS")),None]
    return dict(dN=precise[0],dS=precise[2],dN_SE=precise[1],dS_SE=precise[3],native_omega=model_omega,
                lnL=number(lnl[-1]) if lnl else None,kappa_estimate=number(fitted[2]) if fitted else None,
                synonymous_sites=number(fields.get("S")),nonsynonymous_sites=number(fields.get("N")),
                distance_t=number(fitted[1]) if fitted else number(fields.get("t")),native_numeric_line=lines[-1],
                numeric_source="CODEML method 2 output with SE" if rate_se else "CODEML summary line")


def parse_yn00(path):
    parsed = yn00.read(str(path))
    obj = parsed["A"]["B"]["YN00"]
    return dict(dN=number(obj.get("dN")),dS=number(obj.get("dS")),native_omega=number(obj.get("omega")),
                kappa_estimate=number(obj.get("kappa")),dN_SE=number(obj.get("dN SE")),dS_SE=number(obj.get("dS SE")),
                synonymous_sites=number(obj.get("S")),nonsynonymous_sites=number(obj.get("N")),distance_t=number(obj.get("t")))


def run_paml(mode,dirname,sequences,initial=None,get_se=1):
    dirname.mkdir(parents=True,exist_ok=True)
    phylip(dirname/"pair.phy",sequences)
    kappa,omega = initial or (None,None)
    command = [str(executable(mode)),f"{mode}.ctl"]
    controls = control(mode,kappa,omega,get_se)
    (dirname/f"{mode}.ctl").write_text("".join(f"{k} = {v}\n" for k,v in controls.items()),encoding="ascii")
    start = perf_counter()
    row = dict(method=METHODS[0] if mode=="codeml" else METHODS[1],command=rel(executable(mode))+" "+command[1],
               control_file=rel(dirname/command[1]),output_file=rel(dirname/f"{mode}.out"),log_file=rel(dirname/"program.log"),
               kappa_start=kappa,omega_start=omega,getSE=get_se if mode=="codeml" else None)
    try:
        with (dirname/"program.log").open("wb") as log:
            proc = run(command,cwd=dirname,stdin=-3,stdout=log,stderr=log,timeout=90)
        row["exit_code"] = proc.returncode
        out = dirname/f"{mode}.out"
        logs = (dirname/"program.log").read_text(encoding="utf8",errors="replace")
        raw = out.read_text(encoding="utf8",errors="replace") if out.exists() else ""
        warning = re.findall(r"^.*(?:check convergence|convergence problem|convergence not|NaN|\bnan\b|warning|boundary|close to zero).*$",
                             logs+"\n"+raw,re.I|re.M)
        row["program_warnings"] = pack(s.strip() for s in warning)
        if proc.returncode!=0:
            raise ValueError(f"进程退出码 {proc.returncode}")
        row.update((parse_codeml if mode=="codeml" else parse_yn00)(out))
        row["estimate_extracted"] = row["dN"] is not None and row["dS"] is not None
        if not row["estimate_extracted"]:
            row["error"] = "输出含非有限的 dN 或 dS"
    except (RuntimeError,OSError,ValueError,KeyError,IndexError,TimeoutExpired) as exc:
        row.update(estimate_extracted=False,error=str(exc))
    row["wall_seconds"] = round(perf_counter()-start,4)
    return row


def biopython(sequences):
    start = perf_counter()
    result = dict(method=METHODS[2],exit_code=0,command="Bio.Align.analysis.calculate_dn_ds(method=NG86,k=1)")
    try:
        with warnings.catch_warnings(record=True) as diagnostics:
            warnings.simplefilter("always")
            dn,ds = calculate_dn_ds(Alignment([sequences["A"],sequences["B"]]),method="NG86",k=1)
        result.update(dN=number(dn),dS=number(ds),estimate_extracted=number(dn) is not None and number(ds) is not None,
                      program_warnings=pack(str(w.message) for w in diagnostics))
    except (ArithmeticError,RuntimeError,ValueError) as exc:
        result.update(estimate_extracted=False,exit_code=1,error=str(exc))
    return result | dict(wall_seconds=round(perf_counter()-start,4))


def classify(row,q):
    dn,ds = row.get("dN"),row.get("dS")
    s = info_number(q.get("shortest_path_synonymous"))
    omega,kappa,t = (row.get(k) for k in ("native_omega","kappa_estimate","distance_t"))
    boundary = bool((omega is not None and (omega<=.001 or omega>=90)) or
                    (kappa is not None and (kappa<=.001 or kappa>=90)) or (t is not None and t<=1e-5))
    flags = []
    if q.get("identical_comparable_CDS")=="True":
        flags.append("identical_0_over_0")
    if not row["estimate_extracted"]:
        flags.append("estimation_or_parser_failure")
    elif dn<0 or ds<0:
        flags.append("negative_or_saturation_sentinel")
    elif ds==0:
        flags.append("zero_dS_with_changes" if dn>0 else "zero_dN_zero_dS")
    else:
        if ds<.01:
            flags.append("low_dS")
        if ds>=2:
            flags.append("high_dS")
    if not s:
        flags.append("no_observed_synonymous_information")
    if boundary:
        flags.append("boundary")
    if re.search("convergence",row.get("program_warnings",""),re.I):
        flags.append("convergence_warning")
    if row.get("starting_point_unstable"):
        flags.append("initialization_unstable")
    if row.get("getSE")==0:
        flags.append("SE_retry_at_boundary")
    # 保留低但非零 dS 的原始比值，解释资格留在状态字段。
    ratio = dn/ds if row["estimate_extracted"] and dn>=0 and ds>0 and s>0 and q.get("identical_comparable_CDS")!="True" else None
    return row | dict(Ka_Ks=ratio,boundary_flag=boundary,rate_flags=pack(flags),
                      scientific_rate_qc="usable_pilot_rate" if not flags else "diagnostic_or_unestimable")


def estimate_case(sequences,q,base):
    raw_starts = [run_paml("codeml",base/"codeml"/name,sequences,(k,w)) | dict(initialization=name) for name,k,w in STARTS]
    attempted = raw_starts.copy()
    for index,(name,k,w) in enumerate(STARTS):
        attempt = raw_starts[index]
        if not attempt["estimate_extracted"] and "close to zero" in attempt.get("program_warnings","").lower():
            retry_name = name+"_no_SE"
            retry = run_paml("codeml",base/"codeml"/retry_name,sequences,(k,w),get_se=0)
            retry.update(initialization=retry_name,original_failed_run=attempt["log_file"])
            attempted.append(retry)
    valid = [r for r in attempted if r["estimate_extracted"] and r["lnL"] is not None]
    best = (max(valid,key=lambda r:r["lnL"]) if valid else next((r for r in raw_starts if r["estimate_extracted"]),raw_starts[0])).copy()
    range_lnl = max((r["lnL"] for r in valid),default=0)-min((r["lnL"] for r in valid),default=0)
    equivalent = [r for r in valid if best["lnL"]-r["lnL"]<=.01]
    ranges = [max(r[k] for r in equivalent)-min(r[k] for r in equivalent) if equivalent else None for k in ("dN","dS")]
    unstable = len(valid)!=len(STARTS) or range_lnl>.01 or any(x is not None and x>.001 for x in ranges)
    best.update(start_count=len(STARTS),attempt_count=len(attempted),parsed_likelihood_starts=len(valid),starting_point_unstable=unstable,
                likelihood_span=range_lnl if len(valid)>=2 else None,dN_near_best_span=ranges[0],dS_near_best_span=ranges[1])
    alternatives = [run_paml("yn00",base/"yn00",sequences),biopython(sequences)]
    header = {x:q.get(x,NA) for x in ("pair_id","scenario","family","layer","focal_id","pair_codon_qc","effective_codons",
                                     "coverage_A","coverage_B","shortest_path_synonymous","shortest_path_nonsynonymous")}
    tagged = [(header|classify(r,q)) for r in (best,*alternatives)]
    starts = [header | classify(r,q) | dict(selected=r["initialization"]==best["initialization"]) for r in attempted]
    dump(base/"biopython_NG86.json",tagged[-1])
    return tagged,starts


def diagnostic_bootstrap(clean,q):
    a,b = clean["A"],clean["B"]
    pairs = list(zip([a[i:i+3] for i in range(0,len(a),3)],[b[i:i+3] for i in range(0,len(b),3)],strict=True))
    rng = Random(DIAG_SEED)
    records = []
    for i in range(100):
        draw = rng.choices(pairs,k=len(pairs))
        x,y = ("".join(c) for c in zip(*draw,strict=True))
        info = compare_codons(draw)
        r = classify(biopython({"A":x,"B":y}),info | dict(identical_comparable_CDS=str(x==y)))
        records.append(dict(pair_id=q["pair_id"],scenario=q["scenario"],bootstrap=i+1,seed=DIAG_SEED,
                            dN=r.get("dN"),dS=r.get("dS"),Ka_Ks=r.get("Ka_Ks"),flags=r["rate_flags"]))
    return records


def published_rates(rates,starts,qc):
    index = defaultdict(dict)
    for r in rates:
        index[r["pair_id"],r["scenario"]][r["method"]] = r
    comparison = []
    for (p,s),g in index.items():
        primary = g[METHODS[0]]
        for method in METHODS[1:]:
            alt = g[method]
            def comparable(k):
                return all(r.get(k) is not None and r[k]>=0 for r in (primary,alt))
            ratios = [r.get("Ka_Ks") for r in (primary,alt)]
            ratio_label = "unavailable"
            if all(v is not None for v in ratios):
                lo,hi = sorted(ratios)
                ratio_label = "more_than_twofold" if hi>2*lo else "within_twofold"
            comparison.append(dict(pair_id=p,scenario=s,family=primary["family"],layer=primary["layer"],method=method,
                                   CODEML_dN=primary.get("dN"),alternative_dN=alt.get("dN"),
                                   CODEML_dS=primary.get("dS"),alternative_dS=alt.get("dS"),CODEML_ratio=ratios[0],
                                   alternative_ratio=ratios[1],dN_delta_from_CODEML=alt["dN"]-primary["dN"] if comparable("dN") else None,
                                   dS_delta_from_CODEML=alt["dS"]-primary["dS"] if comparable("dS") else None,
                                   ratio_agreement=ratio_label,CODEML_flags=primary["rate_flags"],alternative_flags=alt["rate_flags"]))
    table("rate_method_comparison",comparison)
    table("rate_threshold_sensitivity",[dict(pair_id=r["pair_id"],scenario=r["scenario"],method=r["method"],
            lower_dS=lo,upper_dS=hi,observed_dS=r.get("dS"),rate_flags=r["rate_flags"],
            passes_numeric_dS_band=r.get("dS") is not None and lo<=r["dS"]<hi,
            passes_band_with_estimable_ratio=r.get("Ka_Ks") is not None and lo<=r["dS"]<hi)
         for r in rates for lo in GRID_LOW for hi in GRID_HIGH])
    table("estimation_failures",[r for r in rates if r["rate_flags"]!=NA]+[r for r in starts if r["rate_flags"]!=NA])
    table("focal_SDR117E_rates",[r for r in rates if r["focal_id"]!=NA])
    alternate = {r["pair_id"] for r in rates if r["scenario"] in ("T","R")}
    quality = {(r["pair_id"],r["scenario"]):r for r in qc}
    data = []
    for r in rates:
        if r["pair_id"] not in alternate:
            continue
        key = r["pair_id"],r["scenario"]
        which = "E_common" if r["scenario"].endswith("_common") else "E"
        main = index[r["pair_id"],which].get(r["method"],{})
        row = r | dict(reference_scenario=which,transcript_A=quality[key]["transcript_A"],transcript_B=quality[key]["transcript_B"],
                       reference_effective_codons=quality[r["pair_id"],which]["effective_codons"],
                       reference_status="estimated" if main else "below_preset_alignment_grid")
        for metric in ("dN","dS","Ka_Ks"):
            a,b = main.get(metric),r.get(metric)
            row[f"delta_{metric}"] = b-a if a is not None and b is not None and min(a,b)>=0 else None
        data.append(row)
    table("isoform_rate_sensitivity",data)


def main():
    freeze = load_json(OUT/"selection_freeze.json")
    assert sha_file(OUT/"pilot_pair_selection.tsv")==freeze["selected_sha256"]
    assert sha_file(OUT/"pilot_selection_rules.md")==freeze["rules_sha256"]
    source = get("codon_alignment_qc")
    approved = {r["pair_id"] for r in get("pilot_pair_selection")}
    qc = [r for r in source if r["pair_id"] in approved and r.get("backtranslation_ok")=="True"
          and r["pair_codon_qc"] in ("main_grid_pass","diagnostic_grid_only")]
    rates,starts = [],[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(estimate_case,fasta(ROOT/r["run_dir"]/"codon_alignment_filtered.fasta"),r,ROOT/r["run_dir"]/"estimators")
                for r in qc]
        for job in jobs:
            a,b = job.result()
            rates.extend(a)
            starts.extend(b)
    table("pairwise_rates",rates)
    table("codeml_all_initializations",starts)
    published_rates(rates,starts,source)
    exceptions = get("estimation_failures")
    exceptions.extend(dict(pair_id=r["pair_id"],scenario=r["scenario"],family=r["family"],layer=r["layer"],
                           effective_codons=r.get("effective_codons",NA),coverage_A=r.get("coverage_A",NA),
                           coverage_B=r.get("coverage_B",NA),method="not_run",rate_flags="below_preregistered_alignment_grid")
                      for r in source if r not in qc)
    table("estimation_failures",exceptions)
    bootstrap, uncertainty = [],[]
    for r in rates:
        if r["method"] in METHODS[:2]:
            uncertainty.append({k:r.get(k,NA) for k in ("pair_id","scenario","method","dN","dS","dN_SE","dS_SE",
                "starting_point_unstable","likelihood_span","parsed_likelihood_starts","dN_near_best_span","dS_near_best_span",
                "rate_flags")} | dict(type="YN00_approximate_SE" if r["method"]==METHODS[1] else "CODEML_multi_start_and_approximate_SE"))
    for r in qc:
        if r["scenario"]!="E" or r["focal_id"]==NA:
            continue
        samples = diagnostic_bootstrap(fasta(ROOT/r["run_dir"]/"codon_alignment_filtered.fasta"),r)
        bootstrap.extend(samples)
        accept = [x for x in samples if x["Ka_Ks"] is not None]
        row = dict(pair_id=r["pair_id"],scenario=r["scenario"],method=METHODS[2],type="codon_column_resample",
                   replications=len(samples),seed=DIAG_SEED,ratio_estimable=len(accept),ratio_failure_fraction=1-len(accept)/len(samples))
        for field in ("dN","dS","Ka_Ks"):
            values = [x[field] for x in samples if x[field] is not None and x[field]>=0]
            if len(values)>=2:
                percentiles = quantiles(values,n=40,method="inclusive")
                row.update({f"{field}_q025":percentiles[0],f"{field}_q975":percentiles[-1],f"{field}_n":len(values)})
        uncertainty.append(row)
    table("codon_bootstrap_diagnostics",bootstrap)
    table("rate_uncertainty",uncertainty)
    print(f"已运行 {len(qc)} 个实际比对场景、{len(rates)} 个方法级结果、{len(starts)} 次 CODEML 初值。",flush=True)


if __name__=="__main__":
    main()
