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


def check_history():
    ancestry=subprocess.run(["git","--no-optional-locks","merge-base","--is-ancestor",BASE,"HEAD"],check=False)
    if ancestry.returncode==1:
        raise RuntimeError("第 14 次提交不在当前 HEAD 的祖先链上")
    ancestry.check_returncode()
    protected=set(git("ls-tree","-rz","--name-only",BASE,"--",P.as_posix()).split(b"\0"))
    for rev in ((BASE,"HEAD"),("--cached","HEAD"),()):
        changed=set(git("diff","--no-renames","--name-only","-z",*rev,"--",P.as_posix()).split(b"\0"))
        changed=sorted(p.decode("utf-8") for p in changed & protected if p)
        if changed:
            raise RuntimeError("Phase 04 受保护文件发生修改 " + ", ".join(changed))


def manifest_scopes(rows):
    index={}
    for entry in git("ls-files","--eol","-z").split(b"\0"):
        if entry:
            info,path=entry.split(b"\t",1)
            index[path.decode("utf-8")]=info.split()[0]==b"i/lf"
    local={r["path"] for r in rows if r["path"] not in index}
    ignored=set()
    if local:
        result=subprocess.run(["git","--no-optional-locks","check-ignore","-z","--stdin"],
                              input=b"".join(p.encode()+b"\0" for p in sorted(local)),
                              capture_output=True,check=False)
        if result.returncode not in (0,1):
            result.check_returncode()
        ignored={p.decode("utf-8") for p in result.stdout.split(b"\0") if p}
    if local-ignored:
        raise RuntimeError("清单含未跟踪且未被忽略的路径 " + ", ".join(sorted(local-ignored)))
    scope={p:("ignored_local" if p in ignored else
              "tracked_delivery" if r["role"]=="phase04d_delivery" else "tracked_historical_input")
           for r in rows for p in (r["path"],)}
    return index,scope


def verify_entry(row, index, scope):
    p=Path(row["path"])
    if not p.is_file():
        raise RuntimeError(f"证据文件缺失 [{scope[row['path']]}] {p.as_posix()}")
    size=int(row["bytes"])
    if p.stat().st_size==size and sha(p)==row["sha256"]:
        return 0
    if index.get(row["path"]):
        # 清单保留记录时的字节指纹，允许 Git 对纯 LF 文本的 CRLF 展开。
        raw=p.read_bytes()
        lf=raw.replace(b"\r\n",b"\n")
        alternate=lf if lf!=raw else lf.replace(b"\n",b"\r\n")
        if len(alternate)==size and hashlib.sha256(alternate).hexdigest()==row["sha256"]:
            return 1
    raise RuntimeError(f"证据大小或 SHA-256 不匹配 [{scope[row['path']]}] {p.as_posix()}")


def receipt(name,data):
    path=OUT/name
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def baseline():
    check_history()
    parent=git("rev-parse",BASE+"^").decode().strip()
    head=git("rev-parse","HEAD").decode().strip()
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
