"""固定第 14 次提交与本地证据输入路径。"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=Path.cwd()
OUT=HERE.relative_to(ROOT)
P=OUT.parent/"phase04"
R=P/"runs"
RUN=OUT/"runs"
RUN.mkdir(exist_ok=True)
BASE="3b0951265c616473ee60e53030d5c565a32cdf6d"
sys.path.insert(0,str(P.resolve()))
from common import C, CORE, DIAMOND, SPECIES, emit, fasta, joined, key, manifest, members, put_fasta, sha, tsv


def git(*args):
    return subprocess.check_output(["git","--no-optional-locks",*args])


def receipt(name,data):
    path=OUT/name
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def baseline():
    parent=git("rev-parse",BASE+"^").decode().strip()
    head=git("rev-parse","HEAD").decode().strip()
    if git("diff","--name-only",BASE,"--",P.as_posix()):
        raise RuntimeError("Phase 04 文件与第 14 次提交不一致")
    contents={r["path"]:r["sha256"] for r in tsv(P/"sha256_manifest.tsv")}
    rows=[]
    for path in [R/f"{n}.hits.tsv" for n in (*SPECIES,"focal")]+[R/"diamond_commands.json"]:
        expected=contents[path.as_posix()]
        actual=sha(path)
        if expected!=actual:
            raise RuntimeError(f"原始命中校验失败 {path}")
        rows.append(dict(path=path.as_posix(),expected=expected,sha256=actual,status="matched"))
    emit(OUT/"01_methods/original_search_input_sha256.tsv",rows)
    receipt("baseline.json",{"base_commit":BASE,"parent":parent,"head_at_audit":head})
