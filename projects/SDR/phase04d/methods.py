"""只补跑命中饱和的查询并重放局部共线性；隔离诊断 GA 测试。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import shutil
import subprocess
import sys
import time

import psutil
from base import DIAMOND, OUT, P, R, RUN, SPECIES, baseline, emit, fasta, put_fasta, receipt, sha, tsv
import collinearity

DEST=OUT/"01_methods"
CACHE=RUN/"diamond"


def ga():
    script = (
        "import faulthandler,sys,unittest; faulthandler.dump_traceback_later(20); "
        "sys.path.insert(0,'tests'); "
        "r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromName("
        "'test_phase02.Phase02Test.test_pyhmmer_real_search_ga_score_requirements')); raise SystemExit(not r.wasSuccessful())"
    )
    probe = (
        "import faulthandler,random,pyhmmer; faulthandler.dump_traceback_later(15); "
        "from pyhmmer.easel import Alphabet,TextSequence,DigitalSequenceBlock; "
        "from pyhmmer.plan7 import Builder,Background; "
        "s=''.join(random.Random(42).choices('ACDEFGHIKLMNPQRSTVWY',k=180)); "
        "a=Alphabet.amino(); q=TextSequence(name='p',sequence=s).digitize(a); "
        "print('build',flush=True); m,_,_=Builder(a).build(q,Background(a)); "
        "t=DigitalSequenceBlock(a,[q]); "
        "print('reported',flush=True); print([len(h) for h in pyhmmer.hmmsearch([m],t,cpus=1,E=10,domE=10)],flush=True); "
        "print('loose',flush=True); m.cutoffs.gathering=(1,1); "
        "print([len(h) for h in pyhmmer.hmmsearch([m],t,cpus=1,bit_cutoffs='gathering')],flush=True); "
        "print('strict',flush=True); m.cutoffs.gathering=(1,10000); "
        "print([len(h) for h in pyhmmer.hmmsearch([m],t,cpus=1,bit_cutoffs='gathering')],flush=True)"
    )
    base_suite = (
        "import faulthandler,unittest; faulthandler.dump_traceback_later(20); "
        "r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.discover('tests')); "
        "raise SystemExit(not r.wasSuccessful())"
    )
    def attempt(name, code, timeout):
        args=[sys.executable,"-B","-X","utf8","-u","-c",code]
        start=time.monotonic()
        cpu=rss=0
        status="exited"
        log_path=DEST/f"{name}.txt"
        with log_path.open("wb") as log:
            process=subprocess.Popen(args, stdout=log,stderr=subprocess.STDOUT)
            running=psutil.Process(process.pid)
            while process.poll() is None:
                elapsed=time.monotonic()-start
                try:
                    family=[running,*running.children(recursive=True)]
                    usage=[(p.cpu_times(),p.memory_info()) for p in family if p.is_running()]
                    cpu=max(cpu,sum(c.user+c.system for c,m in usage))
                    rss=max(rss,sum(m.rss for c,m in usage))
                except psutil.NoSuchProcess:
                    pass
                if elapsed>=timeout:
                    status="timeout"
                    process.kill()
                    break
                time.sleep(.02)
            code=process.wait()
        return dict(name=name,status=status,exit_code=code,wall_seconds=round(time.monotonic()-start,2),
                    sampled_cpu_seconds=round(cpu,3),sampled_peak_rss_bytes=rss,timeout_seconds=timeout,
                    stdout_sha256=sha(log_path),command=args[1:])
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs=(pool.submit(attempt,"GA_original_test",script,45),pool.submit(attempt,"GA_native_probe",probe,35),
              pool.submit(attempt,"GA_base_suite",base_suite,45))
        receipt("01_methods/ga_process_receipts.json",[j.result() for j in jobs])


def sweep():
    plans=json.loads((R/"diamond_commands.json").read_text())
    CACHE.mkdir(exist_ok=True)
    shutil.copyfile(R/"coordinates.tsv",CACHE/"coordinates.tsv")
    def one(name):
        old=R/f"{name}.hits.tsv"
        original=plans[name][1]
        cap=int(original[original.index("--max-target-seqs")+1])
        qp=R/original[original.index("--query")+1]
        queries=dict(fasta(qp))
        counts=Counter(line.split(b"\t",1)[0].decode() for line in old.open("rb"))
        saturated={q for q,n in counts.items() if n==cap}
        assert max(counts.values())<=cap and saturated<=queries.keys()
        put_fasta(CACHE/f"{name}.saturated.faa",((q,queries[q]) for q in sorted(saturated)))
        arguments=original.copy()
        for option,value in (("--max-target-seqs","0"),("--query",(CACHE/f"{name}.saturated.faa").resolve()),
                             ("--db",(R/name).resolve()),("--out",(CACHE/f"{name}.uncapped.tsv").resolve())):
            arguments[arguments.index(option)+1]=str(value)
        with (CACHE/f"{name}.log").open("wb") as log:
            subprocess.run([DIAMOND,*arguments],stdout=log,stderr=subprocess.STDOUT,check=True)
        before,after=defaultdict(dict),defaultdict(dict)
        def fold(line,bucket):
            fields=line.rstrip(b"\r\n").split(b"\t")
            q,s=map(bytes.decode,fields[:2])
            bucket[q][s]=fields[2:]
            return q
        with (CACHE/f"{name}.hits.tsv").open("wb") as f:
            with old.open("rb") as source:
                for line in source:
                    q=line.split(b"\t",1)[0].decode()
                    if q in saturated:
                        fold(line,before)
                    else:
                        f.write(line)
            with (CACHE/f"{name}.uncapped.tsv").open("rb") as source:
                for line in source:
                    if fold(line,after) not in saturated:
                        raise RuntimeError(name)
                    f.write(line)
        comparisons=[]
        for query in sorted(saturated):
            old_targets,new_targets=before[query],after[query]
            extra=set(new_targets)-set(old_targets)
            missing=set(old_targets)-set(new_targets)
            changed=sum(old_targets[s]!=new_targets[s] for s in old_targets.keys()&new_targets.keys())
            if not after[query]:
                raise RuntimeError((name, query, "补跑无命中"))
            locus=[] 
            # 统计满足 Phase 04 邻域锚点数值门槛的新增同源。顺序、互惠仍由重放裁定。
            for s in extra:
                ident,ql,sl,qs,qe,ss,se,_,bits=new_targets[s]
                cov=min((int(qe)-int(qs)+1)/int(ql),(int(se)-int(ss)+1)/int(sl))
                if float(ident)>=50 and cov>=.70:
                    locus.append(s)
            comparisons.append(dict(database=name,query=query,original_hits=len(old_targets),new_hits=len(new_targets),
                                    added=len(extra),not_recovered=len(missing),shared_HSP_changed=changed,
                                    added_at_anchor_scores=len(locus)))
        return dict(database=name,queries=len(queries),queries_with_hits=len(counts),cap=cap,
                    saturated=len(saturated),saturated_with_added=sum(r["added"]>0 for r in comparisons),
                    supplemental_hits=sum(r["added"] for r in comparisons),
                    absent_after=sum(r["not_recovered"] for r in comparisons),
                    changed_hsps=sum(r["shared_HSP_changed"] for r in comparisons),command=" ".join(arguments),
                    archived_sha256=sha(old),expanded_sha256=sha(CACHE/f"{name}.hits.tsv")),comparisons

    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(one,(*SPECIES,"focal")))
    emit(DEST/"diamond_cap_by_database.tsv",[s for s,_ in results])
    emit(DEST/"diamond_saturated_queries.tsv",[r for _,rr in results for r in rr])
    collinearity.RUN=CACHE
    collinearity.DEST=DEST/"replayed"
    collinearity.run()
    compare()


def compare():
    case_defs=[
        ("seven_species_collinearity",("family","gene_a","gene_b")),
        ("pairwise_evolutionary_evidence",("family","cohort","gene_a","gene_b")),
        ("orthology_groups",("family","cohort","genes")),
        ("ABD_homeolog_groups",("family","cohort","genes")),
        ("duplication_candidates",("family","cohort","gene_a","gene_b")),
    ]
    summaries,details=[],[]
    for label,fields in case_defs:
        base=P/"04A"/f"{label}.tsv"
        after=DEST/"replayed"/base.name
        def rows(path):
            return {tuple(r[k] for k in fields):r for r in tsv(path)}
        a,b=rows(base),rows(after)
        for group in sorted({k[0] for k in a.keys()|b.keys()}):
            old={k for k in a if k[0]==group}
            new={k for k in b if k[0]==group}
            shared=old&new
            alteration=0
            for k in sorted(old|new):
                left, right=a.get(k,{}),b.get(k,{})
                changes=[c for c in left.keys()&right.keys() if left[c]!=right[c] and c!="group_id"]
                if changes:
                    alteration+=1
                if k not in shared or changes:
                    details.append(dict(table=label,family=group,record=";".join(k),
                        outcome="removed" if k not in new else "added" if k not in old else "updated",
                        before_relationship=left.get("relationship",left.get("status","NA")),
                        after_relationship=right.get("relationship",right.get("status","NA")),
                        changed_fields=";".join(sorted(changes))))
            summaries.append(dict(table=label,family=group,before=len(old),after=len(new),added=len(new-old),
                                  removed=len(old-new),updated=alteration))
    rows=[]
    for origin,d in (("commit14",P/"04A"),("uncapped_audit",DEST/"replayed")):
        counts=Counter((r["family"],r["cohort"],r["relationship"]) for r in tsv(d/"pairwise_evolutionary_evidence.tsv"))
        rows.extend(dict(run=origin,family=f,cohort=c,relationship=relation,count=n) for (f,c,relation),n in sorted(counts.items()))
    emit(DEST/"relationships_before_after.tsv",rows)
    emit(DEST/"comparison_summary.tsv",summaries)
    emit(DEST/"changed_records.tsv",details)


if __name__=="__main__":
    DEST.mkdir(exist_ok=True)
    baseline()
    with ThreadPoolExecutor(max_workers=2) as pool:
        diagnostic=pool.submit(ga)
        sweep()
        diagnostic.result()
