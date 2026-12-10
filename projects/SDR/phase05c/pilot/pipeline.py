"""记录命令、工具和输入，核验并封存 05C-1 交付。"""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import platform
import re
from subprocess import PIPE, STDOUT, Popen, run
from time import perf_counter

import Bio
import matplotlib
from PIL import Image

from estimate_rates import executable
from pilot_common import *

PY = ".venv/phase02/Scripts/python.exe"
STEPS = ("protect.py","integrate_pairs.py","codon_alignment.py","estimate_rates.py","prepare_handoff.py",
         "plot_pilot.py","write_reports.py","test_pilot.py")
KEY_PATHS = ("normalized_pair_registry.tsv","pair_source_evidence.tsv","version_reconciliation.tsv",
             "pair_relationship_summary.tsv","pair_eligibility.tsv","tree_sensitive_pair_audit.tsv","pilot_pair_selection.tsv",
             "pilot_selection_rules.md","sequence_mapping_audit.tsv","codon_alignment_qc.tsv","codon_filter_sensitivity.tsv",
             "pairwise_rates.tsv","rate_method_comparison.tsv","rate_threshold_sensitivity.tsv","rate_uncertainty.tsv",
             "isoform_rate_sensitivity.tsv","focal_SDR117E_rates.tsv","estimation_failures.tsv","duplication_candidate_registry.tsv",
             "duplication_cluster_evidence.tsv","copy_slot_evidence.tsv","Phase05C_Full_Analysis_Protocol.md","Phase05C_Handoff.md",
             "Phase05C_1A_Report.md","Phase05C_1B_Report.md","Phase05C_1C_Report.md","Phase05C_Pilot_Report.md",
             "Validation_Report.md","input_manifest.tsv","run_manifest.json","Figure_Legends.md","figure_index.tsv")


def run_steps():
    executions = []
    with (OUT/"run.log").open("w",encoding="utf8",newline="\n") as log:
        for script in STEPS:
            logical = [PY,"-B","-X","utf8",rel(OUT/script)]
            log.write("执行 "+" ".join(logical)+"\n")
            start = perf_counter()
            with Popen([sys.executable,*logical[1:]],cwd=ROOT,stdout=PIPE,stderr=STDOUT,encoding="utf8") as proc:
                for line in proc.stdout:
                    log.write(line)
                    print(line,end="",flush=True)
                code = proc.wait()
            elapsed = round(perf_counter()-start,3)
            log.write(f"退出码 {code}，耗时 {elapsed} 秒。\n")
            executions.append(dict(command=logical,exit_code=code,elapsed_seconds=elapsed))
            if code:
                raise RuntimeError(f"阶段执行失败 {script}")
    return executions


def tool_info():
    receipt = load_json(TOOLS/"paml_release.json")
    expected = receipt["sha256"]
    assert expected==sha_file(TOOLS/receipt["asset"]) and f"sha256:{expected}"==receipt["published_digest"]
    result = run([str(MAFFT),"--version"],cwd=ROOT,capture_output=True,check=True)
    version = re.search(r"v7\.\d+[^\r\n]*",(result.stdout+result.stderr).decode(errors="replace"))[0]
    bins = {}
    for mode in ("codeml","yn00"):
        binary = executable(mode)
        glob = "*/E/estimators/codeml/default/program.log" if mode=="codeml" else "*/E/estimators/yn00/program.log"
        sample = next((OUT/"runs").glob(glob))
        banner = next(line for line in sample.read_text(encoding="utf8",errors="replace").splitlines() if "paml version" in line)
        bins[mode] = dict(path=rel(binary),sha256=sha_file(binary),banner=banner,release=receipt["tag"])
    return dict(python=platform.python_version(),biopython=Bio.__version__,matplotlib=matplotlib.__version__,
                paml=receipt,paml_executables=bins,mafft=dict(version=version,path=rel(MAFFT),sha256=sha_file(MAFFT)))


def input_list():
    files = [ROOT/"PROJECT_CONTEXT.md",ROOT/"AGENTS.md",SDR/"phase05a/Phase05_Roadmap.md",SDR/"phase05a/Claim_Evidence_Matrix.tsv",
             PHASE_B/"Phase05B_Final_Handoff.md",PHASE_B/"expansion/Phase05B_Expansion_Report.md",
             SENS/"Phase05B_3_Report.md",SENS/"claim_robustness.tsv",TREE/"Phase05B_4_Report.md",TREE/"phylogenetic_claim_sensitivity.tsv",
             SENS/"run_manifest.json",TREE/"run_manifest.json",SENS/"sha256_manifest.tsv",TREE/"sha256_manifest.tsv",
             SENS/"historical_protection.tsv",MAFFT,TOOLS/"paml_release.json",TOOLS/load_json(TOOLS/"paml_release.json")["asset"],
             executable("codeml"),executable("yn00"),GENOMES,SDR/"phase04/collinearity.py",
             B2/"config/v03_execution_snapshot.yaml",B2/"run_manifest.json",B2/"datasets/dataset_manifest.json",
             B2/"datasets/strict_comparison_set.tsv",B2/"datasets/provisional_accepted_set.tsv",
             *[B2/"integration/sequences"/name for name in ("Triticeae_SDR_evidence_CDS.fasta",
                     "Triticeae_SDR_evidence_proteins.fasta","sequence_id_mapping.tsv")],
             *[SENS/name for name in ("phase05c_candidate_pair_evidence.tsv","analysis_eligibility.tsv","isoform_features.tsv",
                     "locus_features.tsv","cohort_membership.tsv","orthology_group_reconciliation.tsv",
                     "orthogroup_relationship_evidence.tsv","orthogroup_lineage_slots.tsv")],
             *[TREE/name for name in ("candidate_pair_tree_changes.tsv","tree_input_reconciliation.tsv","orthology_edge_sensitivity.tsv")],
             *[TREE/"runs"/family/"evidence/ml.treefile" for family in FAMILIES if family!="SDR368C"],
             SDR/"phase03c/SDR368C/strict/ml.treefile",
             *[directory/name for directory in (PRE,POST) for name in (PAIRS,"duplication_candidates.tsv","ABD_homeolog_pairs.tsv",GROUPS,ABD)],
             PRE/"copy_slot_audit.tsv",ANN/"region_decisions.tsv",ANN/"original_projections.tsv",ANN/"other_projections_into_same_windows.tsv",
             *[EVIDENCE_04E/name for name in ("candidate_transcript_evidence.tsv","SDR117E_Independent_Locus_Models.tsv",
                     "SDR117E_Local_Synteny.tsv","SDR117E_Evolutionary_Report.md")]]
    metadata = {r["local_path"]:r for r in rows(GENOMES)}
    for r in get("sequence_mapping_audit"):
        files.extend(ROOT/r[k] for k in ("official_source_CDS","official_source_protein"))
    signed = {r["path"]:r["sha256"] for r in get("historical_protection") if r["scope"]=="workspace"}
    release = load_json(TOOLS/"paml_release.json")
    def record(path):
        p = rel(path)
        raw = metadata.get(p,{})
        digest = sha_file(path)
        lock = raw.get("local_sha256",signed.get(p,NA))
        if path.name==release["asset"]:
            lock = release["sha256"]
        assert lock in (NA,digest),p
        return dict(path=p,bytes=path.stat().st_size,sha256=digest,expected_sha256=lock,status="verified" if lock!=NA else "local_fingerprint",
                    species_id=raw.get("species_id",NA),assembly=raw.get("assembly_accession",NA),
                    annotation=raw.get("annotation_version",NA),source=raw.get("download_url",release["url"] if path.name==release["asset"] else NA))
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(record,dict.fromkeys(files)))
    table("input_manifest",result)
    return len(result)


def figure_qc():
    figures = get("figure_index")
    for r in figures:
        with Image.open(OUT/r["png"]) as canvas:
            assert canvas.info["dpi"][0]>=300
            canvas.verify()
        assert "<svg" in (OUT/r["svg"]).read_text(encoding="utf8")
        assert list(rows(OUT/r["data"]))
    return len(figures)


def deliverables():
    return sorted(p for p in OUT.rglob("*") if p.is_file() and p.name!="sha256_manifest.tsv" and p.suffix not in {".tmp",".pyc"}
                  and "__pycache__" not in p.parts and (TOOLS not in p.parents or p==TOOLS/"paml_release.json"))


def verify():
    current = {rel(p):p for p in deliverables()}
    recorded = unique(rows(OUT/"sha256_manifest.tsv"),lambda r:r["path"])
    assert current.keys()==recorded.keys()
    for path,p in current.items():
        assert sha_file(p)==recorded[path]["sha256"] and p.stat().st_size==int(recorded[path]["bytes"]),path
    print(f"已复核 {len(current)} 件先导交付的 SHA-256。",flush=True)


def publish(executions):
    tools = tool_info()
    input_count = input_list()
    guard = load_json(OUT/"git_baseline.json")
    assert git("rev-parse","HEAD")==BASE and not git("diff","--name-only",BASE,"--")
    fig_count = figure_qc()
    log = (OUT/"run.log").read_text(encoding="utf8")
    n_tests = int(re.findall(r"Ran (\d+) tests?",log)[-1])
    results = get("pairwise_rates")
    m = dict(baseline=BASE,stage="05C-1",status=dict.fromkeys(("05C-1A","05C-1B","05C-1C"),"COMPLETE"),
             overall_scientific_status="PARTIAL",git=guard,software=tools,commands=executions,
             input_files=input_count,input_manifest_sha256=sha_file(OUT/"input_manifest.tsv"),figures=fig_count,tests_passed=n_tests,
             rules_sha256=sha_file(OUT/"pilot_selection_rules.md"),selection_sha256=sha_file(OUT/"pilot_pair_selection.tsv"),
             number_of_rate_results=len(results),scenario_count=len({(r["pair_id"],r["scenario"]) for r in results}),
             code_sha256={p.name:sha_file(p) for p in sorted(OUT.glob("*.py"))})
    dump(OUT/"run_manifest.json",m)
    commands = "\n".join(" ".join(r["command"]) for r in executions)
    (OUT/"Validation_Report.md").write_text(f"""# Phase 05C-1 验收与复现

05C-1A、05C-1B 和 05C-1C 均通过验收。实际运行 {n_tests} 项测试，覆盖冻结队列、版本差异、27 对专项、名单冻结、核对回译、过滤门槛、同义与非同义测试、完全相同 CDS、移码/内部终止、低 dS 和饱和。合成运行保存于 synthetic 目录，仅用于测试。

本地及远端核验为 {BASE}，受保护跟踪文件差异为零。复核 {guard['protected_paths']} 个历史路径的 {guard['protected_fingerprints']} 项指纹，包含 Phase 01 原始输入和阶段归档。登记 {input_count} 项实际输入并按字节封存输出。{fig_count} 组图保存 SVG、320 dpi PNG 和逐图数据。实际估算与参数写入场景目录，程序输出、日志、初值和运行状态保留。

PAML 4.10.10 部署在本目录 tools 下。安装和重建可在仓库根目录执行，使用官方归档和发布方指纹。MAFFT 使用项目已有版本。部署收据、二进制指纹和软件版本见运行清单。

```powershell
& ./projects/SDR/phase05c/pilot/install_tools.ps1
& ./.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/pipeline.py compute
& ./.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase05c/pilot/pipeline.py verify
```

本轮逐步复现命令如下。完整执行回执见运行日志。

```text
{commands}
```

[输入清单](input_manifest.tsv) · [运行清单](run_manifest.json) · [历史指纹](historical_protection.tsv) · [交付 SHA-256](sha256_manifest.tsv) · [执行日志](run.log)
""",encoding="utf8")
    table("sha256_manifest",[dict(path=rel(p),bytes=p.stat().st_size,sha256=sha_file(p)) for p in deliverables()])
    assert all((OUT/name).exists() for name in KEY_PATHS)
    for p in OUT.glob("*.md"):
        for link in re.findall(r"\]\(([^ )]+)\)",p.read_text(encoding="utf8")):
            assert "://" in link or (p.parent/link).exists(),(p.name,link)
    verify()


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("compute","verify"))
    if parser.parse_args().mode=="compute":
        publish(run_steps())
    else:
        verify()
