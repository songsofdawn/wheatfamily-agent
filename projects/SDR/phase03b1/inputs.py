"""审计 Phase 01 数据并冻结本轮统一筛查输入。"""
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import Bio
import numpy
import pyhmmer
import yaml


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
SDR = OUT.parent
A = SDR / "phase03a"
A1 = SDR / "phase03a1"
B = SDR / "phase02b"
C = SDR / "phase02c"
RUN = OUT / "runs"
META = ROOT / "database/metadata"
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(C / "scripts"))
sys.path.insert(0, str(A))

from common import compression_open, write_tsv
from families.build_reference_catalog import write_fasta
from families.inputs import fasta, mapping_path, sha256
from families.run_blast_search import executable
from phase02b_benchmark import query_panel
from screen import RULES, old_model_records, pfam, reference
from search import table
from validate_genomes import attributes, compare_translation, fasta_records, relation_values


TRIBE = "Triticeae"
TAXONOMY = {"Arabidopsis": "Camelineae", "Oryza": "Oryzeae",
            "Triticum": TRIBE, "Aegilops": TRIBE, "Hordeum": TRIBE, "Secale": TRIBE}
ROLES = {
    "Ta": ("baseline", "普通小麦六倍体审计基线，复用 Phase 03A.1"),
    "Tdic": ("AB_allotetraploid", "野生二粒小麦的 AABB 四倍体代表，保留与普通小麦祖先近缘的两个亚基因组"),
    "Td": ("AB_allotetraploid", "同为 AABB，栽培材料作为第二轮对照。本轮优先野生祖先背景"),
    "Aet": ("D_diploid", "选作 DD 二倍体，代表普通小麦 D 亚基因组近缘来源"),
    "Tu": ("A_diploid", "AA 二倍体有代表性，本轮用四倍体覆盖 A/B 背景，优先补齐独立的 D 背景"),
    "Hv": ("distant_diploid", "HH 二倍体远缘麦族代表，主染色体验收通过，基因组 N 比例在远缘候选中较低"),
    "Sc": ("distant_diploid", "RR 二倍体可用于扩展迁移检验，本轮远缘席位优先主染色体质量及既有大麦病例可追溯性"),
    "At": ("outgroup", "十字花科，保留为潜在外群"),
    "Os": ("outgroup", "禾本科稻族，保留为潜在外群"),
}
ROLE_PRIORITIES = ("D_diploid", "AB_allotetraploid", "distant_diploid")
TAX_SOURCE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12983667/"
WHEAT_SOURCE = "https://jun2026-plants.ensembl.org/Triticum_aestivum/Info/Index"


def need(ok, message):
    if not ok:
        raise ValueError(message)


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def rel(path):
    return path.relative_to(ROOT).as_posix()


def catalog():
    data = json.loads((META / "genome_catalog.json").read_bytes())
    need(data["status"] == "COMPLETE" and len(data["species"]) == 9, "Phase 01 未记录九个 READY 物种")
    return data["species"]


def select(inventory):
    chosen = []
    for role in ROLE_PRIORITIES:
        candidates = [r for r in inventory if r["representative_role"] == role and
                      r["taxonomic_group"] == TRIBE and r["data_status"] == "READY"]
        if candidates:
            # 同为 AABB 时优先直接祖先的野生背景；远缘双候选以同版组装缺口比例定序。
            score = lambda r: (r["selection_priority"], -float(r["genome_n_fraction"]))
            chosen.append(max(candidates, key=score)["species"])
    return chosen


def file_entry(path, digest=None, comparison="exact", **extra):
    actual = sha256(path)
    normalized = None
    if digest and actual != digest and comparison == "lf_allowed":
        normalized = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    need(not digest or digest in (actual, normalized), f"SHA-256 不符：{rel(path)}")
    return dict(path=rel(path), bytes=path.stat().st_size, sha256=actual,
                expected_sha256=digest or "NA",
                verification="matched_lf" if normalized else "matched" if digest else "local_sha256",
                **extra)


def audit_species():
    old_inputs = {r["path"]: r["sha256"] for r in table(C / "input_manifest.tsv")}
    conf = yaml.safe_load((ROOT / "config/species.yaml").read_bytes())
    cross = {r["species_id"]:r for r in table(META / "cross_file_consistency.tsv")}
    official = {(r["species_id"],r["file_type"]):r for r in table(META / "genome_manifest.tsv")}
    stats = {(r["species_id"],r["file_type"]):r for r in table(META / "annotation_statistics.tsv")}
    assembly_stats = {r["species_id"]:r for r in table(META / "genome_statistics.tsv")}
    inventory, receipts = [], []
    for sid, entry in catalog().items():
        config, qc = conf[sid], cross[sid]
        need(entry["scientific_name"] == config["scientific_name"] and
             entry["assembly_accession"] == config["assembly_accession"] == qc["genome_gff_accession"],
             f"物种清单、组装号或 GFF3 不一致：{sid}")
        need(entry["status"] == "READY" and qc["status"] == "passed" and
             qc["genome_gff_status"] == "matched" and str(entry["database_release"]) == "63",
             f"Phase 01 验收不符：{sid}")
        q = assembly_stats[sid]
        need(q["ena_lengths_matched"] == q["main_chromosomes"] and q["missing_main_chromosomes"] == "NA",
             f"主染色体记录不齐：{sid}")
        by_type = {}
        for kind in ("protein", "cds", "genome", "gff3", "cdna"):
            name = entry["files"][kind]
            record = official[sid,kind]
            path = ROOT / name
            need(record["local_path"] == name and record["validation_status"].startswith("file_verified_") and
                 path.stat().st_size == int(record["observed_size_bytes"]) and
                 record["assembly_accession"] == entry["assembly_accession"] and record["database_release"] == "63",
                 f"Phase 01 文件清单不符：{sid}/{kind}")
            receipt = file_entry(path, record["local_sha256"], species=sid, role=kind,
                                 source=record["download_url"], official_checksum=record["official_checksum"])
            by_type[kind] = receipt["sha256"]
            receipts.append(receipt)
        mapping = mapping_path(ROOT, sid)
        receipts.append(file_entry(mapping, old_inputs.get(rel(mapping)), species=sid, role="id_mapping"))
        by_type["mapping"] = receipts[-1]["sha256"]
        role, rationale = ROLES[sid]
        genus = entry["scientific_name"].split()[0]
        inventory.append(dict(species=sid, scientific_name=entry["scientific_name"],
            taxonomic_group=TAXONOMY[genus], ploidy=config["ploidy"], genome_composition=config["genome_composition"],
            assembly_name=entry["assembly_name"], assembly_version=entry["assembly_accession"],
            cultivar=entry["cultivar"], annotation_version=entry["annotation_version"], database=entry["database"],
            database_release=entry["database_release"], protein_fasta=entry["files"]["protein"],
            cds_fasta=entry["files"]["cds"], genome_fasta=entry["files"]["genome"], gff3=entry["files"]["gff3"],
            id_mapping=rel(mapping), data_status=entry["status"], sha256=json.dumps(by_type, sort_keys=True),
            official_isoforms=stats[sid,"protein"]["sequence_count"], gff_gene_features=stats[sid,"gff3"]["gene_features"],
            genome_n_fraction=q["n_fraction"], representative_role=role, selection_priority=int(sid == "Tdic"),
            rationale=rationale, taxonomy_source=TAX_SOURCE if genus in {"Triticum","Aegilops","Hordeum","Secale"} else
                    f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={entry['taxon_id']}"))
    directory = OUT / "species_selection"
    chosen = select(inventory)
    write_tsv(directory / "phase01_species_inventory.tsv", list(inventory[0]), inventory)
    write_tsv(directory / "selected_species_rationale.tsv",
              "species scientific_name taxonomic_group ploidy genome_composition assembly_version genome_n_fraction representative_role decision rationale".split(),
              [r | {"decision":"selected" if r["species"] in chosen else r["representative_role"] if r["representative_role"] in {"baseline","outgroup"} else "deferred"}
               for r in inventory])
    details = "\n".join(f"| {r['species']} | {r['scientific_name']} | {r['ploidy']} | {r['genome_composition']} | {r['assembly_version']} | {r['rationale']} |"
                        for r in inventory)
    report = f"""# Phase 03B-1 代表物种选择

逐物种核对 Phase 01 目录、配置、官方下载清单及跨文件验收状态，并对九个物种的五类核心压缩文件和 ID 映射生成 SHA-256 条目。Phase 01 目录给出学名和组装，麦族范围依据分类资料核对。普通小麦为历史内参考，拟南芥和水稻为潜在外群。[麦族物种资源](https://pmc.ncbi.nlm.nih.gov/articles/PMC4301745/) · [麦族七个物种的参考资源]({TAX_SOURCE}) · [普通小麦基因组背景]({WHEAT_SOURCE})

本轮入选 **{'、'.join(chosen)}**。先按已验收的 D 近缘二倍体、AABB 四倍体和远缘二倍体填补三类代表。AABB 的两个候选优先选野生祖先背景，远缘候选以同版组装 N 比例比较数据完整性。Aet 的 AL8/78 是 D 系近缘代表。Tdic 与其提供近缘但不同的组成，Hv 用于测试较远的麦族背景。物种学名、参考材料、数据选择状态见下表和[选择记录](selected_species_rationale.tsv)。[D 基因组祖先研究](https://www.nature.com/articles/nature24486) · [Zavitan 参考组装](https://jun2026-plants.ensembl.org/Triticum_dicoccoides/Info/Annotation/)

| 代码 | 学名 | 倍性 | 基因组组成 | 组装号 | 本轮理由 |
|---|---|---|---|---|---|
{details}

保留 Phase 01 锁定版本及所有官方蛋白异构体。该组材料覆盖不同背景，倍性和谱系在本设计中仍互相关联。
"""
    (directory / "Species_Selection_Report.md").write_text(report, encoding="utf-8")
    (OUT / "reports").mkdir(exist_ok=True)
    (OUT / "reports/Species_Selection_Report.md").write_text(report, encoding="utf-8")
    return receipts, chosen


def version(name, option, pattern):
    output = subprocess.run([str(executable(ROOT,name)), option], capture_output=True, text=True,
                            encoding="utf-8", errors="replace", check=True)
    return next(line.strip() for line in (output.stdout + "\n" + output.stderr).splitlines() if line.strip().startswith(pattern))


def write_pfam_inventory():
    rows = list(pfam().values())
    for record in table(B / "reference/auxiliary_pfam.tsv"):
        accession, revision = record["accession"].split(".")
        # 辅助模型的归档提供 accession 修订号和压缩摘要，未提供 Pfam 总库发布号。
        rows.append(record | dict(role="FAR_pair", model_version=revision, database_release="NA",
                                 path=rel(B / f"reference/raw/{accession}.hmm.gz"),
                                 local_sha256=record["raw_sha256"]))
    write_tsv(OUT/"config/pfam_versions.tsv",
              "accession model_name name model_version database_release role ga_sequence ga_domain path local_sha256 raw_sha256".split(),
              rows)


def snapshot():
    RUN.mkdir(parents=True, exist_ok=True)
    rows, selected = audit_species()
    need(2 <= len(selected) <= 3, "没有至少两个满足条件的代表")
    stage_c = json.loads((C / "run_manifest.json").read_bytes())
    c_inputs = {r["path"]:r["sha256"] for r in table(C / "input_manifest.tsv")}
    needed = [B / "config/rules.yaml", B / "reference/sdr_reference_expanded.fasta",
              B / "reference/sdr_reference_metadata.tsv", B / "reference/hmm_family_coverage.tsv",
              B / "reference/auxiliary_pfam.tsv", B / "reference/raw/PF07993.hmm.gz", B / "reference/raw/PF03015.hmm.gz",
              SDR / "reference/metadata/sdr_model_registry.tsv",
              ROOT / "scripts/phase02b_benchmark.py", ROOT / "scripts/phase02b_phylogeny.py",
              ROOT / "scripts/phase02b_models.py", ROOT / "scripts/families/run_hmm_search.py",
              ROOT / "scripts/families/run_blast_search.py", ROOT / "scripts/validate_genomes.py"]
    needed += [ROOT / r["path"] for r in pfam().values()]
    b_models = list(table(B / "reference/hmm_family_coverage.tsv"))
    calib = {r["model"]:r for r in table(C / "benchmark/hmm_family_calibration.tsv") if r["origin"] == "Phase02B"}
    hmm_policy = []
    for r in b_models:
        model = r["model"]
        path = B / f"runs/models/{model}.hmm"
        if model != "NA":
            needed.append(path)
        hmm_policy.append(dict(model=model, family=r["family"], origin="phase02b_rebuilt", phase02b_status=r["status"],
            phase02c_status=calib.get(model, {}).get("phase02c_status", "insufficient_seeds" if model=="NA" else "NA"),
            path=rel(path) if model!="NA" else "NA", sha256=r["model_sha256"],
            sequence_cutoff=r["sequence_cutoff"], domain_cutoff=r["domain_cutoff"],
            identity_use="v03_combined" if r["status"] == "calibrated" else "discovery_or_auxiliary"))
    for directory, old_rows in old_model_records():
        needed.append(directory / "family_model_registry.tsv")
        for r in old_rows:
            if r["status"] == "experimental_calibrated":
                path = ROOT / r["path"]
                needed.append(path)
                hmm_policy.append(dict(model=r["model"], family=r["family"], origin="phase02_rebuilt",
                   phase02b_status="NA", phase02c_status="legacy_benchmark", path=r["path"],
                   sha256=c_inputs[r["path"]], sequence_cutoff=r["sequence_min"], domain_cutoff=r["domain_min"],
                   identity_use="discovery_or_auxiliary"))
    needed += [SDR / f"benchmark/{sid}/latest.json" for sid in ("At","Os")]
    needed += [p for p in B.glob("runs/*/negative_blast/blast_queries.fasta") if p.parents[1].name in {"At","Os","external_curated"}]
    refs, seqs = reference()
    for r in refs:
        if r["label"] == "negative":
            candidate = B / f"reference/raw/{r['reference_id']}.json"
            if candidate.exists():
                needed.append(candidate)
    for path in sorted(set(needed)):
        rows.append(file_entry(path, c_inputs[rel(path)], "lf_allowed", species="all",role="frozen_preceding_input"))
    core = ["reports/SDR_Identification_Protocol_v0.3.md","config/phase02c_rules.yaml", "scripts/review.py",
            "scripts/screen.py","scripts/methods.py","benchmark/hmm_family_calibration.tsv",
            "benchmark/hard_negative_panel.tsv","runs/panel_sequences.fasta"]
    for item in core:
        path = C / item
        rows.append(file_entry(path, stage_c["outputs"][rel(path)]["sha256"], species="all",role="frozen_phase02c"))
    rows.append(file_entry(C / "input_manifest.tsv", stage_c["input_manifest_sha256"], species="all", role="historical_manifest"))
    a1 = json.loads((A1 / "run_manifest.json").read_bytes())
    for p in (A / "run_manifest.json", A1 / "run_manifest.json", A1 / "Ta_SDR_audited_classification.tsv",
              A1 / "family_bounded_comparison_members.tsv", A1 / "family_review_summary.tsv", A1 / "model_anomaly_audit.tsv",
              A1 / "runs/input_sha256.json", C / "run_manifest.json", ROOT / "AGENTS.md", ROOT / "README.md",
              ROOT / "config/species.yaml", META / "genome_catalog.json", META / "genome_manifest.tsv",
              META / "annotation_statistics.tsv", META / "cross_file_consistency.tsv"):
        expected = a1["artifacts"].get(rel(p),{}).get("sha256")
        rows.append(file_entry(p, expected, species="all", role="provenance"))
    # 在抽样去冗余之前排除所有受试分类单元，使各目标使用完全相同的跨物种参考。
    withheld = set(selected) | {"Ta"}
    genera = {"Aet": {"aegilops tauschii"}, "Tdic":{"triticum dicoccoides","triticum turgidum subsp. dicoccoides"},
              "Hv":{"hordeum vulgare"}, "Ta":{"triticum aestivum"}}
    aliases = {sid.lower() for sid in withheld} | set().union(*(genera.get(sid, set()) for sid in withheld))
    permitted = [r for r in refs if not any(r["species"].lower() == label or r["species"].lower().startswith(label + " ")
                                          for label in aliases)]
    selected_refs = query_panel(permitted, seqs, "Phase03B1")
    metadata = {r["reference_id"]:r for r in permitted if r["reference_id"] in selected_refs}
    negative_panel = list(table(C / "benchmark/hard_negative_panel.tsv"))
    supplemental_sequences = dict(fasta(C / "runs/panel_sequences.fasta"))
    panel = {}
    for row in negative_panel:
        if row["representative"] != "True":
            continue
        pid = row["panel_id"]
        seq = supplemental_sequences[pid]
        need(hashlib.sha256(seq.encode()).hexdigest() == row["sequence_hash"], f"困难阴性序列不符：{pid}")
        if any(row["species"].lower() == label or row["species"].lower().startswith(label + " ") for label in aliases):
            continue
        panel[pid] = seq
        metadata[pid] = dict(reference_id=pid,species=row["species"],family="NA",label="hard_negative",
                             partition=row["partition"],source=row["source_asset"])
    config = OUT / "config"
    config.mkdir(exist_ok=True)
    ref_counts = {}
    for cohort, queries in (("expanded_positive", {pid:seq for pid,seq in selected_refs.items() if metadata[pid]["label"]!="negative"}),
                            ("v03_negative", {pid:seq for pid,seq in selected_refs.items() if metadata[pid]["label"]=="negative"}),
                            ("supplemental_negative", panel)):
        need(bool(queries), f"参考组为空：{cohort}")
        ref_counts[cohort] = len(queries)
        path = config / f"{cohort}.fasta"
        write_fasta(path, queries.items())
        rows.append(file_entry(path, species="all",role="identical_query_cohort"))
    table_out = config / "query_reference_metadata.tsv"
    write_tsv(table_out, "reference_id species family label partition cluster source original_protein sequence_sha256".split(), metadata.values())
    rows.append(file_entry(table_out, species="all",role="identical_query_metadata"))
    write_tsv(config / "hmm_model_policy.tsv", list(hmm_policy[0]), hmm_policy)
    write_pfam_inventory()
    versions = dict(python=platform.python_version(), biopython=Bio.__version__, numpy=numpy.__version__,
                    pyhmmer=pyhmmer.__version__, hmmer_backend=getattr(pyhmmer,"__hmmer_version__","bundled_by_pyhmmer"),
                    pyyaml=yaml.__version__, blastp=version("blastp","-version","blastp:"),
                    mafft=version("mafft","--version","v"), iqtree="not_used")
    snap = dict(protocol="v0.3_provisional", selected_species=selected, excluded_reference_taxon_aliases=sorted(aliases),
                reference_query_counts=ref_counts, versions=versions, rule_values=RULES,
                phase02c_rules=yaml.safe_load((C / "config/phase02c_rules.yaml").read_bytes()),
                local_trees=dict(method="MAFFT_neighbor_joining", bootstrap_replicates=40, max_cases_per_species=12,
                     target_min_aa=120,target_max_aa=900, seed=42),
                pfam_sensitivity=dict(F1=0.1,F2=0.02,F3=0.001,bit_cutoffs="gathering"),
                far_pair=dict(models=["PF07993","PF03015"], min_model_coverage=0.5),
                supplementary_negative_policy="separate_review_nonclassifying",
                source_commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                source_sha256={r["path"]:r["sha256"] for r in rows if r["species"]=="all"},
                script_versions={rel(p):sha256(p) for p in OUT.glob("*.py")})
    (config / "v03_execution_snapshot.yaml").write_text(yaml.safe_dump(snap,allow_unicode=True,sort_keys=False),encoding="utf-8")
    write_tsv(OUT / "input_manifest.tsv",
              "species role path bytes sha256 expected_sha256 verification source official_checksum".split(), rows)
    (OUT / "reports/Protocol_Snapshot_Report.md").write_text(f"""# v0.3 运行快照

本轮复用 Phase 02C 暂定规程、Phase 02B 已有阈值及 Phase 03A 候选并集策略。按 SHA-256 核对规程、参数、已保存 Pfam 与 FAR 模型、家族 HMM、参考序列、证据判定代码和历史基线。三套 BLAST 查询分别为跨物种 SDR 参考 {ref_counts['expanded_positive']} 条、原 v0.3 阴性 {ref_counts['v03_negative']} 条、困难阴性复核 {ref_counts['supplemental_negative']} 条。全部新筛查物种使用各自相同的三个 FASTA，并统一排除任何受试物种和普通小麦的直接同物种参考。补充阴性命中保留复核标记，身份判定沿用原 v0.3。

家族模型表区分 v0.3 联合判定继续使用的 Phase 02B 校准模型、Phase 02C 留出复核的状态、报告级辅助模型和无可用模型的家族。家族证据需要同源、相容结构域或局部树交叉支持。候选层保留低分报告，蛋白长度用于质量观测和原局部树排队。Pfam 逐模型版本和 GA、FAR 及 HMM 阈值见快照所附表格。

运行采用 {versions['blastp']}、PyHMMER {versions['pyhmmer']} 和 MAFFT {versions['mafft']}。局部树沿用邻接树与列重采样。实际查询、命令、运行时间和输出摘要见各物种运行记录及总清单。

本轮实施的变化限于多物种输入、通用 CDS/GFF3 对账、冻结统一查询集与证据导出。历史规程和参数文件保留原 SHA-256。

[执行快照](../config/v03_execution_snapshot.yaml) · [HMM 模型表](../config/hmm_model_policy.tsv) · [Pfam 版本表](../config/pfam_versions.tsv) · [输入清单](../input_manifest.tsv)
""",encoding="utf-8")
    print(f"九个物种的输入审计完成。入选 {'、'.join(selected)}，冻结 BLAST 查询 {ref_counts}",flush=True)


def read_snapshot():
    return yaml.safe_load((OUT / "config/v03_execution_snapshot.yaml").read_bytes())


def read_species(sid):
    entry = catalog()[sid]
    paths = {k: ROOT / v for k,v in entry["files"].items()}
    proteins = {}
    for header, seq in fasta_records(paths["protein"]):
        pid = header[0]
        need(pid not in proteins and bool(seq), f"{sid} 重复或空蛋白：{pid}")
        proteins[pid] = seq.decode("ascii")
    relations, by_cds, all_genes = {}, {}, set()
    for r in table(mapping_path(ROOT,sid)):
        pid, cid, gid = r["protein_fasta_id"], r["cds_fasta_id"], r["gene_id"]
        if gid != "NA":
            all_genes.add(gid)
        if pid == "NA":
            continue
        need(pid not in relations and cid not in by_cds and cid != "NA" and gid != "NA",
             f"{sid} 蛋白/CDS 映射不唯一：{pid}/{cid}")
        relations[pid] = r
        by_cds[cid] = pid
    need(set(proteins) == set(relations), f"{sid} 蛋白 FASTA 和映射表不一致")
    observed, translation = set(), Counter()
    for header, cds in fasta_records(paths["cds"]):
        key = header[0]
        need(key in by_cds and key not in observed, f"{sid} CDS ID 重复或不在映射：{key}")
        observed.add(key)
        pid = by_cds[key]
        r = relations[pid]
        state = compare_translation(cds, proteins[pid].encode("ascii"), partial=r["translation_status"]=="partial", seqid=r["seqid"])
        need(state == r["translation_status"], f"{sid} CDS 翻译与 Phase 01 不同：{pid}/{state}")
        translation[state] += 1
    need(observed == by_cds.keys(), f"{sid} CDS FASTA 与映射全集不同")
    stats = {(r["species_id"],r["file_type"]):r for r in table(META / "annotation_statistics.tsv")}
    need(len(proteins) == int(stats[sid,"protein"]["sequence_count"]) and len(observed) == int(stats[sid,"cds"]["sequence_count"]),
         f"{sid} 蛋白或 CDS 计数不符")
    return proteins, relations, dict(species=sid, official_isoforms=len(proteins),
        protein_coding_loci=len({r["gene_id"] for r in relations.values()}), mapped_loci=len(all_genes),
        gff_gene_features=int(stats[sid,"gff3"]["gene_features"]), translation_counts=dict(translation),
        internal_stop_isoforms=sum("*" in s.removesuffix("*") for s in proteins.values()),
        protein_ids_unique=True, cds_ids_unique=True, ids_matched=True)


if __name__ == "__main__":
    snapshot()
