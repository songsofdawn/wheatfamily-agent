"""核验配对、结果、只读基准和交付清单。"""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
from time import perf_counter
from argparse import ArgumentParser
import platform

from PIL import Image
from formal_compute import *

REPRO = ("formal_compute.py","copy_evidence.py","summarize_rates.py","plot_formal.py","phase05d_inputs.py",
         "write_formal_reports.py","validate_formal.py")
PY = ".venv/phase02/Scripts/python.exe"
TRANSIENTS = {"4fold.nuc"}


def tests():
    registry = load("formal_pair_registry")
    assert len(registry)==len({r["pair_key"] for r in registry})==2690
    planned = {r["pair_id"] for r in registry if r["compute_planned"]=="True"}
    assert len(planned)==2053
    qc = unique(load("codon_alignment_qc"),lambda r:r["pair_id"])
    exc = {r["pair_id"] for r in load("batch_exceptions")}
    assert set(qc)|exc==planned and not (set(qc)&exc)
    assert all(r["backtranslation_ok"]=="True" and all(r[k]=="0" for k in ("frameshift","internal_stops","ambiguous_codons"))
               and int(r["alignment_aa_columns"])-int(r["effective_codons"])==int(r["removed_columns"]) for r in qc.values())
    rates = load("pairwise_rates")
    joint = Counter(r["pair_id"] for r in rates)
    assert set(joint)=={k for k,r in qc.items() if r["pair_codon_qc"]!="below_grid"}
    assert all(n==3 for n in joint.values())
    for r in rates:
        q = qc[r["pair_id"]]
        if q["identical_comparable_CDS"]=="True":
            assert r["Ka_Ks"]==NA
        if r["formal_rate_qc"]=="True":
            assert r["method"]=="CODEML_F3x4" and r["Ka_Ks"]!=NA and r["dN"]!=NA
            assert .01<=float(r["dS"])<2 and float(q["shortest_path_synonymous"])>=5
        if r["estimate_extracted"]!="True" and r["method"]!="Biopython_NG86":
            assert r["log_file"]!=NA and (ROOT/r["log_file"]).exists()
    slots = load("copy_slot_reconciliation")
    assert len(slots)==3939 and len({(r["source_path"],r["source_line"]) for r in slots})==3939
    audit = load("copy_slot_detection_audit")
    assert {r["slot_id"] for r in slots}=={r["slot_id"] for r in audit}
    assert sum(int(r["source_n"]) for r in audit)==3939
    focal = load("focal_Td7A_common_codon_audit")
    assert len(focal)==478 and all(r["E_T_amino_acid_equal"]=="True" for r in focal)
    assert sum(r["E_T_synonymous_change"]=="True" for r in focal)==1
    assert len(load("duplication_pair_registry"))==125 and len(load("duplication_cluster_summary"))==44
    figs = load("figure_index")
    for r in figs:
        with Image.open(HERE/r["png"]) as im:
            assert im.info["dpi"][0]>=300
            im.verify()
        assert (HERE/r["svg"]).exists() and list(rows(HERE/r["data"]))
    return dict(pair_registry=2690,eligible_pairs=len(planned),QC_complete=len(qc),scenario_methods=len(rates),
                copy_source_records=3939,figures=len(figs),execution_exceptions=len(exc))


def input_manifest():
    baseline = load_json(HERE/"startup.json")
    pmap = baseline["source_inputs"]
    files = [ROOT/p for p in pmap]
    files.extend((
        PILOT/"sha256_manifest.tsv",PILOT/"input_manifest.tsv",SENS/"cohort_membership.tsv",
        SENS/"locus_features.tsv",SENS/"isoform_features.tsv",SENS/"analysis_eligibility.tsv",
        SENS/"orthogroup_structure_comparison.tsv",POST/GROUPS,POST/"seven_species_collinearity.tsv",
        PRE/"copy_slot_genomic_HSPs.tsv",EVIDENCE_04E/"SDR117E_Local_Synteny.tsv",
        TREE/"focal_split_comparison.tsv",B2/"integration/sequences/Triticeae_SDR_evidence_CDS.fasta",
        B2/"integration/sequences/Triticeae_SDR_evidence_proteins.fasta",
        B2/"integration/sequences/sequence_id_mapping.tsv",GENOMES,
        B2/"config/v03_execution_snapshot.yaml",ROOT/"PROJECT_CONTEXT.md",
        SDR/"phase05a/Phase05_Roadmap.md",SDR/"phase05a/Claim_Evidence_Matrix.tsv",PHASE_B/"Phase05B_Final_Handoff.md",
        MAFFT,executable("codeml"),executable("yn00"),RULES))
    for r in load("sequence_mapping_audit"):
        files.extend(ROOT/r[k] for k in ("official_source_CDS","official_source_protein"))
    digest_by_source = {r["local_path"]:r for r in rows(GENOMES)}
    def pack_file(p):
        relpath = rel(p)
        metadata = digest_by_source.get(relpath,{})
        checksum = sha_file(p)
        expected = pmap.get(relpath,metadata.get("local_sha256",NA))
        assert expected in (NA,checksum),relpath
        return dict(path=relpath,bytes=p.stat().st_size,sha256=checksum,expected_sha256=expected,official_source=metadata.get("download_url",NA))
    with ThreadPoolExecutor(max_workers=4) as pool:
        out = list(pool.map(pack_file,dict.fromkeys(files)))
    tsv("input_manifest",out)
    return out


def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and p.name!="sha256_manifest.tsv" and p.name not in TRANSIENTS
                  and not p.name.startswith(("2ML.","2NG.","2YN.")) and p.suffix not in {".tmp",".pyc"}
                  and "__pycache__" not in p.parts)


def verify():
    current = {rel(p):p for p in deliverables()}
    seals = unique(rows(HERE/"sha256_manifest.tsv"),lambda r:r["path"])
    assert current.keys()==seals.keys()
    def check(k):
        p = current[k]
        return sha_file(p)==seals[k]["sha256"] and p.stat().st_size==int(seals[k]["bytes"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        bad = [x for x,ok in zip(current,pool.map(check,current),strict=True) if not ok]
    assert not bad,bad[:10]
    print(f"交付 SHA-256 复核通过 {len(current)} 件。",flush=True)


def seal():
    start = perf_counter()
    results = tests()
    inputs = input_manifest()
    info = load_json(HERE/"startup.json")
    head = git("rev-parse","HEAD")
    remote = git("ls-remote","origin","refs/heads/main").split()[0]
    assert head==remote==BASELINE and not git("diff","--name-only",BASELINE,"--")
    assert all(sha_file(ROOT/p)==h for p,h in info["source_inputs"].items())
    focus_d = SDR/"phase05d/expression/sha256_manifest.tsv"
    expression = list(rows(focus_d))
    assert all(sha_file(ROOT/r["path"])==r["sha256"] for r in expression)
    run_receipt = load_json(HERE/"compute_receipt.json")
    assert run_receipt["completed_QC"]==results["QC_complete"]
    commands = [f"& .venv/phase02/Scripts/python.exe -B -X utf8 {rel(HERE/name)}"
                + (" seal" if name=="validate_formal.py" else "") for name in REPRO]
    state = "COMPLETE" if results["execution_exceptions"]==0 else "PARTIAL"
    dump(HERE/"run_manifest.json",dict(baseline=head,remote_main=remote,genomic_inputs_preserved=True,
        state={"05C-2A":state,"05C-2B":"COMPLETE","05C-2C":"COMPLETE","05C-2D":"COMPLETE","05D":"STARTED"},
        software=info["software"],rules_sha=sha_file(RULES),input_manifest_sha256=sha_file(HERE/"input_manifest.tsv"),
        code_SHA256={n:sha_file(HERE/n) for n in REPRO},commands=commands,worker_receipt=run_receipt,validation=results,
        phase05D_manifest=rel(focus_d),phase05D_manifest_sha256=sha_file(focus_d),
        verification_seconds=round(perf_counter()-start,3)))
    quoted = "\n".join(commands)
    (HERE/"Validation_Report.md").write_text(f"""# Phase 05C-2 验收与复现

本地 HEAD 与远端 main 均为 {head}，历史跟踪文件差异为零。核对已验收的直接上游指纹和 05C-1 复用场景。301 个实际 E 模型按官方文件哈希及先导流程一次提取。{len(inputs)} 项实际输入、参数、结果文件、原始日志及工具签名均已登记。保留唯一原始结果和失败证据，PAML 工作目录中可从正式输出重建的辅助矩阵作为本地中间文件管理。

验收覆盖 {results['eligible_pairs']} 个模型合格候选、{results['QC_complete']} 个配对 QC 回执、{results['scenario_methods']} 个方法级结果、{results['copy_source_records']} 条来源记录及 478 个焦点匹配密码子。{results['figures']} 组图均有 320 dpi PNG、矢量 SVG 和源数据。正式率与候选关系资格分别核验，程序异常及不合格记录保留。

复现命令（仓库根目录）。按正式配对章使用 8 个并行任务；每个 MAFFT 比对单线程。重复执行正式计算会按内容指纹续用独立场景。PAML 来自先导已验证的官方安装。原始运行命令和控制文件随场景保存，先导复用路径保留来源。

```powershell
{quoted}
```

[输入](input_manifest.tsv) · [运行](run_manifest.json) · [SHA-256](sha256_manifest.tsv) · [总报告](Phase05C_Final_Report.md)
""",encoding="utf8")
    paths = deliverables()
    with ThreadPoolExecutor(max_workers=4) as pool:
        digests = list(pool.map(sha_file,paths))
    tsv("sha256_manifest",[dict(path=rel(p),bytes=p.stat().st_size,sha256=h) for p,h in zip(paths,digests,strict=True)])
    for p in HERE.glob("*.md"):
        for target in re.findall(r"\]\(([^ )]+)\)",p.read_text(encoding="utf8")):
            assert "://" in target or (p.parent/target).exists(),(p.name,target)
    verify()


if __name__=="__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("mode",choices=("seal","verify","test"))
    mode = args.parse_args().mode
    if mode=="seal":
        seal()
    elif mode=="verify":
        verify()
    else:
        print(tests())
