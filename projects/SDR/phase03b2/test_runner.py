"""以独立解释器执行各阶段测试，记录每套实际结果。"""
from argparse import ArgumentParser
from pathlib import Path
import re
import subprocess
import sys
import time

from stage import OUT, ROOT, dump, read_json, relative


SUITES = {
    "base": ROOT/"tests",
    "phase02c": OUT.parent/"phase02c/tests",
    "phase03b1": OUT.parent/"phase03b1/tests",
    "phase03bt": OUT.parent/"phase03bt/tests",
    "phase03b2": OUT/"tests",
}


def suite(name):
    start=time.perf_counter()
    command=["-B","-X","utf8","-m","unittest","discover","-s",relative(SUITES[name]),"-v"]
    completed=subprocess.run([sys.executable,*command],cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                             encoding="utf-8",errors="replace")
    logfile=OUT/"runs/tests"/f"{name}.log"
    logfile.parent.mkdir(parents=True,exist_ok=True)
    logfile.write_text(completed.stdout,encoding="utf-8")
    checks=re.findall(r"^test_\w+ .*? \.\.\. (ok|FAIL|ERROR|skipped(?: .*)?|expected failure|unexpected success)\s*$",
                      completed.stdout,re.M)
    totals=re.findall(r"Ran (\d+) tests?",completed.stdout)
    run=int(totals[-1]) if totals else 0
    failures=completed.stdout.count("\nFAIL: ")
    errors=completed.stdout.count("\nERROR: ")
    passed=checks.count("ok")
    if run and completed.returncode==0:
        passed=run-sum(v.startswith("skipped") for v in checks)-checks.count("expected failure")
    return dict(suite=name,command=command,exit_code=completed.returncode,tests_run=run,passed=passed,
                failed=failures,errors=errors,elapsed_seconds=round(time.perf_counter()-start,3),
                log=relative(logfile))


def run(names):
    path=OUT/"test_results.json"
    previous={r["suite"]:r for r in read_json(path)["suites"]} if path.is_file() else {}
    for name in names:
        result=suite(name)
        previous[name]=result
        print(f"{name}：{result['tests_run']} 项，{result['passed']} 项通过，{result['failed']} 项失败，{result['errors']} 项错误",flush=True)
    complete=all(name in previous for name in SUITES)
    rows=[previous[name] for name in SUITES if name in previous]
    dump(path,dict(suites=rows,all_suites_run=complete,passed=sum(r["passed"] for r in rows),
                  failed=sum(r["failed"] for r in rows),errors=sum(r["errors"] for r in rows)))
    return int(any(previous[name]["exit_code"] for name in names))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("suites",nargs="*",choices=list(SUITES))
    args=p.parse_args()
    sys.exit(run(args.suites or list(SUITES)))
