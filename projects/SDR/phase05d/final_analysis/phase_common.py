"""Phase 05D 的只读来源、公开下载及表格原语。"""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from subprocess import check_output, run
import sys
from urllib.parse import urlencode

OUT = Path(__file__).resolve().parent
SDR = OUT.parents[1]
ROOT = SDR.parents[1]
ENTRY = OUT.parent/"expression"
B = SDR/"phase05b"
SENS = B/"sensitivity"
C = SDR/"phase05c/full_analysis"
ARCH = SDR/"phase04d/01_methods/replayed"
PUBLIC = OUT/"public_inputs"
BASELINE = "0c86698f63412a46ae338e0eee87ad0b0f9cea94"
KEY = "stable_locus_key"
FOCAL = ("TraesCS4A03G0970700","TraesCS7A03G0214000","TRITD4Av1G234280","TRITD7Av1G026230")
FAR4 = "TraesCS5A03G1240000"
GENOMES = ROOT/"database/metadata/genome_manifest.tsv"
sys.path.insert(0,str(B/"expansion"))
from shared import (NA,FAMILIES,SPECIES,rel,rows,write_table,dump,sha_file,sha_text,unique,scan_genome,
                    fasta_records,without_namespace)
from pilot_inputs import COMPLEMENT, attributes, relation_values


def table(name,data,columns=()):
    write_table(OUT/(name+".tsv"),data,columns)


def load(name):
    return list(rows(OUT/(name+".tsv")))


def source_metadata():
    return {(r["species_id"],r["file_type"]):r for r in rows(GENOMES) if r["species_id"] in SPECIES}


def strict_loci():
    frozen = {r[KEY] for r in rows(SENS/"cohort_membership.tsv") if r["in_S"]=="True"}
    d = unique((r for r in rows(SENS/"locus_features.tsv") if r[KEY] in frozen),lambda r:r[KEY])
    assert len(d)==len(frozen)==316
    return d


def signed_inputs():
    return {r["path"]:r["sha256"] for m in (ENTRY/"sha256_manifest.tsv",C/"sha256_manifest.tsv",
            SENS/"sha256_manifest.tsv",B/"expansion/sha256_manifest.tsv") for r in rows(m)}


def git(*args):
    return check_output(["git",*args],cwd=ROOT,encoding="utf8").strip()


def startup():
    head = git("rev-parse","HEAD")
    remote = git("ls-remote","origin","refs/heads/main").split()[0]
    assert head==remote==BASELINE and not git("diff","--name-only",BASELINE,"--")
    signed = signed_inputs()
    important = [ENTRY/"sha256_manifest.tsv",C/"sha256_manifest.tsv",SENS/"sha256_manifest.tsv",
                 C/"duplication_cluster_summary.tsv",C/"duplication_pair_registry.tsv",C/"Phase05C_Final_Handoff.md",
                 C/"Phase05C_Final_Report.md",C/"Manuscript_Results_Phase05C.md",C/"Manuscript_Methods_Phase05C.md",
                 C/"Phase05D_Data_Feasibility.md",SENS/"locus_features.tsv",SENS/"cohort_membership.tsv",
                 SENS/"isoform_features.tsv",SENS/"motif_domain_evidence.tsv",SENS/"domain_hits.tsv",
                 *[ROOT/r["path"] for r in rows(ENTRY/"sha256_manifest.tsv")]]
    result = []
    for p in dict.fromkeys(important):
        h = sha_file(p)
        assert signed.get(rel(p),h)==h,p
        result.append(dict(path=rel(p),sha256=h,bytes=p.stat().st_size,registered=rel(p) in signed))
    # 逐阶段用 Git 本地树及差异核实，远端递归树不参与判定。
    hist = [x for x in git("diff","--name-status","130dde6",BASELINE,"--").splitlines() if x.startswith("D\t")]
    assert not hist,hist
    cluster = list(rows(C/"duplication_cluster_summary.tsv"))
    dup = list(rows(C/"duplication_pair_registry.tsv"))
    counts = dict(local_clusters=len(cluster),rate_qualified_clusters=sum(int(r["rate_pairs"])>0 for r in cluster),
                  qualified_local_edges=sum(r["formal_rate_qc"]=="True" and "segmental" not in r["relationship"] for r in dup),
                  qualified_segmental_edges=sum(r["formal_rate_qc"]=="True" and "segmental" in r["relationship"] for r in dup))
    assert counts==dict(local_clusters=44,rate_qualified_clusters=31,qualified_local_edges=54,qualified_segmental_edges=2)
    dump(OUT/"startup.json",dict(head=head,remote=remote,phase05c_reporting_correction=counts,checked=result,
                               ancillary_untracked=[x for x in git("ls-files","--others","--exclude-standard").splitlines()
                                                     if not x.startswith(rel(OUT)+"/")]))
    print(f"基准与启动回执核验完成。05C 正式合格局部簇 {counts['rate_qualified_clusters']}。",flush=True)


def fetch(url,destination,timeout=35):
    destination = PUBLIC/destination
    if destination.is_file():
        return destination
    destination.parent.mkdir(parents=True,exist_ok=True)
    tmp = destination.with_suffix(destination.suffix+".part")
    status = run(["curl.exe","-fLsS","--connect-timeout","8","--max-time",str(timeout),"--retry","1",
                  "--output",str(tmp),url],capture_output=True,text=True,encoding="utf8",errors="replace")
    if status.returncode:
        raise OSError(f"curl {status.returncode}: {status.stderr.strip()} {url}")
    if not tmp.stat().st_size:
        raise ValueError(f"公开来源空响应 {url}")
    tmp.replace(destination)
    return destination


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def pack(values):
    return ";".join(sorted(set(map(str,values)))) or NA


def split(value):
    return set(value.split(";"))-{"",NA}


if __name__=="__main__":
    startup()
