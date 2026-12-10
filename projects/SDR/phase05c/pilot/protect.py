"""核验启动 Git 基准与上游签名。"""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from subprocess import check_output

from pilot_common import *


def protection():
    head = git("rev-parse","HEAD")
    upstream = git("ls-remote","origin","refs/heads/main").split()[0]
    historical_diff = git("diff","--name-only",BASE,"--")
    assert head==upstream==BASE and not historical_diff,(head,upstream,historical_diff)
    untracked = git("ls-files","--others","--exclude-standard").splitlines()
    outsiders = [p for p in untracked if not p.startswith(rel(OUT)+"/")]
    checks = {}
    sources = (SENS/"sha256_manifest.tsv",TREE/"sha256_manifest.tsv",
               PHASE_B/"expansion/sha256_manifest.tsv")
    for path in sources:
        for r in rows(path):
            checks[r["path"],r["sha256"],"workspace"] = rel(path)
    for r in rows(SENS/"historical_protection.tsv"):
        checks.setdefault((r["path"],r["expected_sha256"],r["scope"]),r["manifests"])
    b2 = load_json(B2/"run_manifest.json")
    for path,r in b2["artifacts"].items():
        path_obj = ROOT/path
        if path_obj.is_file() and ("integration/sequences/" in path or "/datasets/" in path):
            checks[path,r["sha256"],"workspace"] = rel(B2/"run_manifest.json")
    for r in load_json(B2/"datasets/dataset_manifest.json")["datasets"].values():
        checks[r["path"],r["sha256"],"workspace"] = rel(B2/"datasets/dataset_manifest.json")
    tasks = list(checks)
    def verify(item):
        path,expected,scope = item
        if scope=="workspace":
            actual = sha_file(ROOT/path) if (ROOT/path).is_file() else NA
        else:
            actual = sha256(check_output(["git","show",f"{scope}:{path}"],cwd=ROOT)).hexdigest()
        return dict(path=path,expected_sha256=expected,sha256=actual,scope=scope,
                    source=checks[item],match=expected==actual)
    with ThreadPoolExecutor(max_workers=4) as pool:
        receipts = list(pool.map(verify,tasks))
    table("historical_protection",receipts)
    bad = [r for r in receipts if not r["match"]]
    assert not bad,bad[:20]
    result = dict(head=head,remote_main=upstream,tracked_changes=0,other_untracked_files=outsiders,
                  protected_fingerprints=len(receipts),protected_paths=len({r["path"] for r in receipts}))
    dump(OUT/"git_baseline.json",result)
    print(f"历史数据与交付指纹通过 {len(receipts)} 项。",flush=True)


if __name__=="__main__":
    protection()
