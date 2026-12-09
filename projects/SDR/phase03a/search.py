"""核对冻结输入，重用 v0.3 搜索参数，记录全部命中。"""
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
sys.path.insert(0, str(OUT.parent / "phase02c/scripts"))

from common_c import B, OUT as C, SDR, sha256, write_tsv
from common import compression_open
from families.inputs import fasta, mapping_path
from families.run_blast_search import run_blast
from families.run_hmm_search import digital, load_models, run_hmm
from phase02b_benchmark import query_panel, sensitivity
from screen import RULES, auxiliary, old_model_records, pfam, reference
from validate_genomes import fasta_records


RUN = OUT / "runs"
META = ROOT / "database/metadata"
MAP = mapping_path(ROOT, "Ta")


def verify(path, expected):
    actual = sha256(path)
    if not expected or actual != expected:
        raise ValueError(f"输入 SHA-256 不符：{path.relative_to(ROOT)}")
    return actual


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def tracked(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def setup():
    RUN.mkdir(exist_ok=True)
    catalog = json.loads((META / "genome_catalog.json").read_bytes())
    ta = catalog["species"]["Ta"]
    if (catalog["status"], ta["status"], ta["qc"]["status"], ta["cultivar"],
        ta["assembly_name"], ta["assembly_accession"], ta["database_release"]) != (
            "COMPLETE", "READY", "passed", "Chinese Spring", "IWGSC_RefSeq_v2.1", "GCA_018294505.1", "63"):
        raise ValueError("Phase 01 验收、品种、组装或版本不符")
    inputs = {k: ROOT / ta["files"][k] for k in ("protein", "cds", "genome", "gff3")}
    old = {r["path"]: r["sha256"] for r in table(C / "input_manifest.tsv")}
    phase_c = json.loads((C / "run_manifest.json").read_bytes())
    verify(C / "input_manifest.tsv", phase_c["input_manifest_sha256"])
    manifest = {r["file_type"]: r for r in table(META / "genome_manifest.tsv") if r["species_id"] == "Ta"}
    audit = []
    for key, path in inputs.items():
        r = manifest[key]
        if r["local_path"] != path.relative_to(ROOT).as_posix() or not r["validation_status"].startswith("file_verified_") or path.stat().st_size != int(r["observed_size_bytes"]):
            raise ValueError(f"Phase 01 输入记录不符：{key}")
        audit.append(dict(role=key, path=r["local_path"], bytes=path.stat().st_size,
                          sha256=verify(path, r["local_sha256"]), basis=r["validation_status"],
                          source=r["download_url"]))
    models = list(table(B / "reference/hmm_family_coverage.tsv"))
    model_audit = list(table(C / "benchmark/hmm_family_calibration.tsv"))
    model_records = list(old_model_records())
    old_models = [r for _, rows in model_records for r in rows if r["status"] == "experimental_calibrated"]
    source_paths = [MAP, B / "reference/sdr_reference_expanded.fasta", B / "reference/sdr_reference_metadata.tsv",
                    B / "reference/hmm_family_coverage.tsv", B / "config/rules.yaml",
                    SDR / "reference/metadata/sdr_model_registry.tsv",
                    B / "reference/raw/PF07993.hmm.gz", B / "reference/raw/PF03015.hmm.gz"]
    source_paths += [ROOT / r["path"] for r in pfam().values()]
    source_paths += [B / f"runs/models/{r['model']}.hmm" for r in models if r["model"] != "NA"]
    source_paths += [ROOT / r["path"] for r in old_models]
    source_paths += [directory / "family_model_registry.tsv" for directory, _ in model_records]
    source_paths += [SDR / f"benchmark/{sid}/latest.json" for sid in ("At", "Os")]
    negative_ids = {r["reference_id"] for r in table(B / "reference/sdr_reference_metadata.tsv") if r["label"] == "negative"}
    source_paths += [p for p in (B / f"reference/raw/{rid}.json" for rid in negative_ids) if p.exists()]
    source_paths += [p for p in B.glob("runs/*/negative_blast/blast_queries.fasta")
                     if p.parents[1].name in {"At", "Os", "external_curated"}]
    for path in sorted(set(source_paths)):
        rel = path.relative_to(ROOT).as_posix()
        actual = sha256(path)
        if actual == old.get(rel):
            basis = "phase02c_input_sha256_matched"
        elif path.suffix in {".yaml", ".tsv"} and tracked(path) == old.get(rel):
            basis = "phase02c_input_sha256_matched_lf"
        else:
            raise ValueError(f"Phase 02C 输入校验不符：{rel}")
        audit.append(dict(role="reference_or_mapping", path=rel, bytes=path.stat().st_size, sha256=actual, basis=basis))
    frozen = ["scripts/review.py", "scripts/screen.py", "config/phase02c_rules.yaml",
              "reports/SDR_Identification_Protocol_v0.3.md", "benchmark/hmm_family_calibration.tsv",
              "benchmark/hard_negative_panel.tsv", "runs/panel_sequences.fasta"]
    for relative in frozen:
        path = C / relative
        key = path.relative_to(ROOT).as_posix()
        audit.append(dict(role="frozen_phase02c", path=key, bytes=path.stat().st_size,
                          sha256=verify(path, phase_c["outputs"][key]["sha256"]), basis="phase02c_output_sha256_matched"))
    for path in [C / "input_manifest.tsv", C / "run_manifest.json", META / "genome_catalog.json",
                 META / "genome_manifest.tsv", META / "cross_file_consistency.tsv"]:
        audit.append(dict(role="protocol_or_manifest", path=path.relative_to(ROOT).as_posix(),
                          bytes=path.stat().st_size, sha256=sha256(path), basis="local_sha256"))
    with compression_open(inputs["gff3"]) as handle:
        headers = []
        for line in handle:
            if not line.startswith(b"#"):
                break
            headers.append(line)
    if not any(b"GCA_018294505.1" in line for line in headers) or not any(b"IWGSC_RefSeq_v2.1" in line for line in headers):
        raise ValueError("GFF3 头部版本不符")
    write_tsv(OUT / "Ta_SDR_input_audit.tsv", "role path bytes sha256 basis source".split(), audit)
    return inputs, models, model_audit, old_models


def proteome(inputs):
    seqs = {}
    for header, raw in fasta_records(inputs["protein"]):
        pid = header[0]
        if pid in seqs or not raw:
            raise ValueError(f"重复或空蛋白记录：{pid}")
        seqs[pid] = raw.decode("ascii")
    rel = {}
    cds_ids = set()
    for r in table(MAP):
        pid, cid = r["protein_fasta_id"], r["cds_fasta_id"]
        if pid in {"NA", ""}:
            continue
        if pid in rel or cid in cds_ids or cid in {"NA", ""}:
            raise ValueError(f"重复蛋白映射或 CDS：{pid}/{cid}")
        rel[pid] = r
        cds_ids.add(cid)
    observed_cds = set()
    for header, seq in fasta_records(inputs["cds"]):
        if header[0] in observed_cds or not seq:
            raise ValueError(f"重复或空 CDS 记录：{header[0]}")
        observed_cds.add(header[0])
    if rel.keys() != seqs.keys() or cds_ids != observed_cds:
        raise ValueError("蛋白或 CDS ID 与 Phase 01 映射不一致")
    return seqs, rel


def search_hmm(seqs, models, model_audit, old_models):
    # 内部终止位置用于 QC。若存在，以 X 搜索并保留官方原序列。
    targets = digital({pid: seq.rstrip("*").replace("*", "X") for pid, seq in seqs.items()})
    threads, evalue = RULES["threads"], RULES["hmm_reporting_evalue"]
    pf = pfam()
    profiles = list(load_models(ROOT / r["path"] for r in pf.values()))
    run_hmm(profiles, targets, RUN, "multi", threads, evalue, gathering=True)
    sensitivity([m for m in profiles if pf[m.accession.split(".")[0]]["role"] != "confounder"], targets, RUN)
    run_hmm(auxiliary(), targets, RUN, "far", threads, evalue, gathering=True)
    existing = [r for r in models if r["model"] != "NA"]
    cuts = {r["model"]: (float(r["sequence_cutoff"]), float(r["domain_cutoff"]))
            for r in existing if r["status"] == "calibrated"}
    run_hmm(load_models(B / f"runs/models/{r['model']}.hmm" for r in existing),
            targets, RUN, "family", threads, evalue, thresholds=cuts)
    old_cuts = {r["model"]: (float(r["sequence_min"]), float(r["domain_min"])) for r in old_models}
    run_hmm(load_models(ROOT / r["path"] for r in old_models), targets, RUN, "old_hmm", threads, evalue, thresholds=old_cuts)
    audit_status = {r["model"]: r["phase02c_status"] for r in model_audit if r["origin"] == "Phase02B"}
    write_tsv(OUT / "Ta_SDR_model_policy.tsv",
              "model family status phase02c_status sequence_cutoff domain_cutoff model_sha256".split(),
              (r | {"phase02c_status": audit_status.get(r["model"], "NA")} for r in existing))


def search_blast(seqs):
    refs, sequences = reference()
    panel = query_panel(refs, sequences, "Ta")
    # 同物种别名也排除。分区与同簇抽样由 v0.3 原函数处理。
    metadata = {r["reference_id"]: r for r in refs}
    wheat_aliases = {"ta", "triticum aestivum", "triticum aestivum subsp. aestivum"}
    panel = {k: seq for k, seq in panel.items() if metadata[k]["species"].lower() not in wheat_aliases}
    good = {k: seq for k, seq in panel.items() if metadata[k]["label"] != "negative"}
    negatives = {k: seq for k, seq in panel.items() if metadata[k]["label"] == "negative"}
    targets = {pid: seq.rstrip("*") for pid, seq in seqs.items()}
    commands = {}
    for name, queries in (("expanded_blast", good), ("negative_blast", negatives)):
        path = RUN / name
        path.mkdir(exist_ok=True)
        _, commands[name] = run_blast(ROOT, targets, queries, path, RULES)
    (RUN / "blast_commands.json").write_text(json.dumps(commands, indent=2), encoding="utf-8")


if __name__ == "__main__":
    inputs, models, model_audit, old_models = setup()
    print("输入 SHA-256 核对通过", flush=True)
    seqs, rel = proteome(inputs)
    print(f"蛋白、CDS 与映射对应通过，共 {len(seqs)} 个蛋白 ID", flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(search_hmm, seqs, models, model_audit, old_models),
                pool.submit(search_blast, seqs)]
        for job in jobs:
            job.result()
    print("全异构体搜索完成", flush=True)
