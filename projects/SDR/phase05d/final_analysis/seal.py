"""记录可复现输入、软件和已验收交付件的 SHA-256。"""
from importlib.metadata import version
from pathlib import Path
import platform
from subprocess import check_output
import sys

from phase_common import (ARCH, B, BASELINE, C, GENOMES, OUT, PUBLIC, ROOT, SDR, dump, git, json_read,
                          load, rel, sha_file, source_metadata, table, NA)

STEPS = (
    ("phase_common.py","启动指纹、历史归档、05C 局部合格簇计数","startup.json"),
    ("expression.py","WheatOmics 与 GrainGenes 往返对账、表达矩阵及三元组","expression.log"),
    ("public_expression.py","公共转录组资源审计与 Kronos 样本矩阵","public_expression.log"),
    ("promoters.py","官方 GFF3 和基因组的双窗口提取","promoters.log"),
    ("scan_motifs.py","JASPAR 植物 PSSM 双链扫描和位点 BH","scan_motifs.log"),
    ("download_annotations.py","官方 BioMart 与 KEGG 来源创建本地快照","download_annotations.log"),
    ("annotate.py","官方注释对账、背景和超几何 BH","annotate.log"),
    ("far_references.py","三个前人构建体对官方全蛋白组 BLASTP","far_references.log"),
    ("figures.py","正文及补充图 SVG、360 dpi PNG 与逐图数据","figure_index.tsv"),
    ("validate.py","实测科学与技术验收","validate.log"),
    ("seal.py","生成输入、运行和交付清单，回读 SHA-256","sha256_manifest.tsv"),
)
JASPAR_FILES = {
    "JASPAR2024_CORE_plants_non-redundant_pfms_jaspar.txt":
        "https://jaspar2024.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_plants_non-redundant_pfms_jaspar.txt",
    "JASPAR2024.sql.gz":"https://jaspar2024.elixir.no/download/database/JASPAR2024.sql.gz",
}


def main():
    inventory = {}

    def add(p,role,url=NA,sha=None):
        assert p.is_file(),p
        key = rel(p)
        old = inventory.get(key,{})
        digest = sha or old.get("sha256") or sha_file(p)
        if old:
            assert digest==old["sha256"],key
        inventory[key] = dict(path=key,role=role,url=url if url!=NA else old.get("url",NA),
                              bytes=p.stat().st_size,sha256=digest)

    start = json_read(OUT/"startup.json")
    for r in start["checked"]:
        add(ROOT/r["path"],"启动验收的历史输入",sha=r["sha256"])
    for p in (GENOMES,ROOT/"PROJECT_CONTEXT.md",ROOT/"AGENTS.md",SDR/"phase05a/Phase05_Roadmap.md",
              SDR/"phase05a/Claim_Evidence_Matrix.tsv",B/"Phase05B_Final_Handoff.md",
              B/"expansion/shared.py",B/"pilot_inputs.py",ARCH/"ABD_homeolog_groups.tsv"):
        add(p,"历史规范、清单或只读代码")
    for (s,kind),r in source_metadata().items():
        if kind in ("gff3","genome") or (s,kind)==("Ta","protein"):
            add(ROOT/r["local_path"],f"{s} 官方 {kind}，计算已核对本地 SHA-256",r["download_url"],r["local_sha256"])
    for r in load("public_input_audit"):
        if r["path"]!=NA:
            add(ROOT/r["path"],"表达资料或公开回执",r["url"] if not r["status"].startswith("BLOCKED") else NA,r["sha256"])
    for r in load("annotation_resource_receipts"):
        if r["state"]=="retrieved":
            add(ROOT/r["path"],"官方 BioMart 或 KEGG 回执，较大 TSV 为固定 gzip 快照",r["url"],r["sha256"])
    for name,url in JASPAR_FILES.items():
        add(PUBLIC/name,"JASPAR 2024 CORE 版本化输入",url)
    mart = "https://jun2026-plants.ensembl.org/biomart/martservice"
    add(PUBLIC/"ensembl_datasets.tsv","BioMart 参考组装清单",mart+"?type=datasets&mart=plants_mart")
    add(PUBLIC/"tarefseqv2_attributes.tsv","BioMart 属性清单",mart+"?type=attributes&dataset=tarefseqv2_eg_gene")
    table("input_manifest",list(inventory.values()))
    python = rel(Path(sys.executable))
    blast = next((ROOT/".venv/phase02/blast").glob("*/bin/blastp.exe"))
    runtime = {"Python":platform.python_version(),"Biopython":version("biopython"),"NumPy":version("numpy"),
               "Matplotlib":version("matplotlib"),"openpyxl":version("openpyxl"),"Pillow":version("pillow"),
               "BLASTP":check_output([str(blast),"-version"],encoding="utf8").splitlines()[0],
               "curl":check_output(["curl.exe","--version"],encoding="utf8").splitlines()[0],"Git":git("--version")}
    dump(OUT/"run_manifest.json",dict(phase="05D",git_baseline=BASELINE,analytical_end_date="2026-12-10",
        timezone="Asia/Shanghai",software=runtime,
        commands=[dict(command=f"& {python} -B -X utf8 {rel(OUT/script)}",purpose=purpose,receipt=rel(OUT/log))
                  for script,purpose,log in STEPS],
        source_manifests=[rel(OUT/"input_manifest.tsv"),rel(OUT/"public_input_audit.tsv"),rel(OUT/"annotation_resource_receipts.tsv")],
        figure_index=rel(OUT/"figure_index.tsv"),claim_index=rel(OUT/"Manuscript_Claim_Evidence_Phase05D.tsv"),
        scope_and_thresholds=rel(OUT/"Phase05D_Analysis_Rules.md"),
        local_only_inputs=[r["path"] for r in inventory.values() if r["path"].endswith((".xlsx","allIWGSC_correspondances.csv",
                           "/Triticum_aestivum.IWGSC.pep.all.fa.gz")) or "/annotations/KEGG_" in r["path"]]))
    delivers = []
    for p in sorted(OUT.rglob("*")):
        if not p.is_file() or p.name=="sha256_manifest.tsv" or p.suffix in (".part",".tmp"):
            continue
        if set(p.relative_to(OUT).parts).intersection({"cache","__pycache__"}):
            continue
        key = rel(p)
        digest = sha_file(p)
        if key in inventory:
            assert digest==inventory[key]["sha256"],key
        delivers.append(dict(path=key,bytes=p.stat().st_size,sha256=digest,
            category="phase_source_receipt" if p.is_relative_to(PUBLIC) else "phase_deliverable"))
    table("sha256_manifest",delivers)
    for r in load("sha256_manifest"):
        p = ROOT/r["path"]
        assert p.stat().st_size==int(r["bytes"]) and sha_file(p)==r["sha256"],r["path"]
    print(f"登记 {len(inventory)} 项输入和 {len(delivers)} 项阶段文件。输出清单 SHA-256 已逐项回读。",flush=True)


if __name__=="__main__":
    main()
