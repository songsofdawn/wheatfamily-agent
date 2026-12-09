"""核对上游正式输入及 Phase 04 输出的 SHA-256。"""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

from common import A, B, C, OUT, RUN, SDR, emit, manifest, sha, tsv


def verify_inputs():
    inputs = {Path(r["path"]):r["sha256"] for r in tsv(C/"input_manifest.tsv")}
    for r in manifest().values():
        if r["file_type"] in {"genome","protein","gff3"}:
            inputs[Path(r["local_path"])] = r["local_sha256"]
    for base, filenames in (
        (A, ("Ta_SDR_homeolog_pair_evidence.tsv","Ta_SDR_duplicate_candidates.tsv","Ta_SDR_homeolog_copy_review.tsv")),
        (B, ("integration/Triticeae_SDR_isoform_evidence.tsv","datasets/dataset_membership_audit.tsv",
             "inventory/gene_transcript_mapping.tsv","config/hmm_model_policy.tsv")),
        (SDR/"phase03bt",("inventory/gene_transcript_mapping.tsv",)),
        (SDR/"phase03b23",("splice/transcript_reconstruction.tsv","splice/junctions.tsv","splice/isoform_pair_structures.tsv",
         "isoform_adjudication_overlay.tsv")),
    ):
        for filename in filenames:
            inputs.setdefault(base/filename,"NA")
    for r in tsv(B/"input_manifest.tsv"):
        path = Path(r["path"])
        if path in inputs and inputs[path]=="NA":
            inputs[path]=r["sha256"]
    for r in tsv(B/"config/hmm_model_policy.tsv"):
        if r["model"]=="B32":
            model=Path(r["path"])
            inputs[model]=r["sha256"]
            inputs.setdefault(model.with_suffix(".fa"),"NA")
    archived={}
    for base in (A,B,SDR/"phase03bt",SDR/"phase03b23",C):
        archived.update(json.loads((base/"run_manifest.json").read_text(encoding="utf-8"))["artifacts"])
    for path in C.glob("*/*/*"):
        if path.name in {"members.tsv","alignment.fasta","input.fasta","ml.treefile","branch_support.tsv",
                         "sequence_QC.tsv","boundary_placement.tsv","motif_occurrences.tsv"}:
            inputs.setdefault(path,"NA")
    for path,expected in inputs.items():
        if expected=="NA":
            inputs[path]=archived.get(path.as_posix(),{}).get("sha256","NA")
    def checked(item):
        path, expected = item
        actual = sha(path)
        print(f"已核验 {path}",flush=True)
        return dict(path=path.as_posix(),bytes=path.stat().st_size,sha256=actual,expected_sha256=expected,
                    status="local_sha256_recorded" if expected=="NA" else "matched" if actual==expected else "mismatch")
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(checked,sorted(inputs.items())))
    emit(OUT/"input_sha256.tsv",rows)
    if any(r["status"]=="mismatch" for r in rows):
        raise RuntimeError("上游输入 SHA-256 不一致")


def verify_outputs():
    manifest_path = OUT/"sha256_manifest.tsv"
    paths = [p for p in OUT.rglob("*") if p.is_file() and p != manifest_path and "__pycache__" not in p.parts]
    paths = [p for p in paths if RUN not in p.parents or p.name.endswith((".hits.tsv",".version.txt",".command.json","commands.json"))]
    emit(manifest_path,[dict(path=p.as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(paths)])
    check_outputs()


def check_outputs():
    rows=list(tsv(OUT/"sha256_manifest.tsv"))
    for r in rows:
        path=Path(r["path"])
        if path.stat().st_size != int(r["bytes"]) or sha(path)!=r["sha256"]:
            raise RuntimeError(r["path"])
    print(f"Phase 04：{len(rows)} 个文件的大小和 SHA-256 核验通过",flush=True)


if __name__=="__main__":
    {"inputs":verify_inputs,"outputs":verify_outputs,"check":check_outputs}[sys.argv[1]]()
