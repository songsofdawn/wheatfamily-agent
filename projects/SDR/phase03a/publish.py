"""检查交付文件之间的一致性，生成中文报告及运行清单。"""
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
import json
import platform
import re
import subprocess

import Bio
import pyhmmer
import yaml

from classify import ADMITTED, emit, load_blast
from families.run_blast_search import executable
from review import STATUS_RANK, summarize
from search import B, C, OUT, ROOT, RULES, RUN, fasta_records, sha256, table
from synteny_search import SYN, subgenome


STATUSES = ("high_confidence", "probable", "ambiguous", "rejected")
FAMILY = re.compile(r"SDR[0-9]+[ACEDU]\Z")
ANOMALIES = {"reference_truncation", "possible_fusion", "extra_region", "partial_domain",
             "partial", "terminal_incomplete_codon", "alternative_start_and_terminal_incomplete_codon",
             "mismatch", "internal_stop", "genomic_cds_discordance", "nonzero_initial_phase",
             "inconsistent_internal_phase"}


def rows(stem):
    return list(table(OUT / f"Ta_SDR_{stem}.tsv"))


def check(loci, evidence, qc, homeology, copies):
    candidate = {r["protein_id"] for r in evidence if r["direct_candidate"] == "True"}
    ambiguous = {r["protein_id"] for r in evidence if r["identity_status"] == "ambiguous"}
    for key, expected in (("candidate", candidate), ("ambiguous", ambiguous)):
        records = list(fasta_records(OUT / f"Ta_SDR_{key}_proteins.fasta"))
        if len(records) != len(expected) or {h[0] for h, _ in records} != expected:
            raise ValueError(f"FASTA 与证据表不符：{key}")
    replay = {r["gene_id"]: r for r in summarize(r for r in evidence if r["direct_candidate"] == "True")}
    names = {r["gene_id"] for r in loci}
    if len(names) != len(loci) or names != {r["gene_id"] for r in rows("candidate_union")} or names != replay.keys():
        raise ValueError("候选基因座集合不符")
    if {r["protein_id"] for r in qc} != {r["protein_id"] for r in evidence} or len(qc) != len(evidence):
        raise ValueError("QC 与蛋白证据集合不符")
    for r in loci:
        q = replay[r["gene_id"]]
        if any(q[k] != r[k] for k in ("identity_status", "family_call", "representative_protein")):
            raise ValueError(f"v0.3 判定重演不符：{r['gene_id']}")
        if not r["identity_status"] in STATUS_RANK:
            raise ValueError(f"发现未知判定：{r['gene_id']}")
    grouped = [g for r in homeology for k in ("A", "B", "D", "unplaced") for g in r[k].split(";") if g != "NA"]
    if len(grouped) != len(set(grouped)) or set(grouped) != {r["gene_id"] for r in loci if r["identity_status"] in ADMITTED}:
        raise ValueError("亚基因组组表的成员与接纳位点不符")
    grp_by_id = {r["group_id"]: r for r in homeology}
    for r in copies:
        if r["copy_status"] == "pending_genomic_check" or grp_by_id[r["group_id"]][r["missing_subgenome"]] != "NA":
            raise ValueError(f"拷贝复核未完成或分组不符：{r['window_id']}")


def reference_lookup(evidence):
    used = {r[key] for r in evidence for key in ("positive_query", "negative_query", "best_positive_query_id",
              "best_negative_query_id", "best_hard_negative_query_id")} - {"NA"}
    originals = []
    for r in table(B / "reference/sdr_reference_metadata.tsv"):
        if r["reference_id"] in used:
            originals.append(r | dict(evidence_panel="expanded_v0_3"))
    for r in table(C / "benchmark/hard_negative_panel.tsv"):
        if r["panel_id"] in used:
            originals.append(dict(reference_id=r["panel_id"], evidence_panel="phase02c_hard_negative_review",
                 family=r["SDR_family"], label=r["label"], original_protein=r["accession"],
                 species=r["species"], class_evidence=r["experimental_evidence"], partition=r["partition"],
                 source=r["source_asset"], sequence_sha256=r["sequence_hash"], publication=r["publication"],
                 pdb=r["panel_id"].split("_")[0] if r["source_database"].startswith("wwPDB") else "NA"))
    emit("Ta_SDR_reference_comparisons.tsv", sorted(originals, key=lambda r: (r["evidence_panel"], r["reference_id"])),
         """reference_id evidence_panel species original_gene original_protein family label class_evidence
         partition source source_version sequence_sha256 publication pdb""".split())


def negative_comparison(evidence):
    by_protein = {r["protein_id"]: r for r in evidence}
    by_query = {r["panel_id"]: r for r in table(C / "benchmark/hard_negative_panel.tsv")}
    result = []
    for h in load_blast(RUN / "hard_negative/blast.tsv"):
        if h["pident"] < RULES["homology_identity"] or min(h["query_coverage"], h["target_coverage"]) < RULES["homology_reciprocal_coverage"]:
            continue
        member = by_protein[h["protein_id"]]
        reference = by_query[h["query_id"]]
        positive = float(member["positive_bits"]) if member["positive_bits"] != "NA" else 0
        margin = h["bitscore"] - positive
        result.append(h | dict(gene_id=member["gene_id"], identity_status=member["identity_status"],
                    negative_accession=reference["accession"], negative_name=reference["protein_name"],
                    negative_partition=reference["partition"], positive_query=member["positive_query"],
                    positive_bits=member["positive_bits"], negative_margin_bits=round(margin, 2),
                    dominant_for_review=margin >= RULES["homology_score_margin"]))
    emit("Ta_SDR_hard_negative_comparison.tsv", result, """protein_id gene_id identity_status query_id negative_accession
         negative_name negative_partition bitscore pident query_coverage target_coverage evalue positive_query
         positive_bits negative_margin_bits dominant_for_review""".split())
    return {r["gene_id"] for r in result if r["dominant_for_review"]}


def write_report():
    loci, evidence, qc, homeology, copies = (rows(key) for key in (
        "final_classification", "member_evidence", "quality_control", "homeolog_groups", "homeolog_copy_review"))
    check(loci, evidence, qc, homeology, copies)
    reference_lookup(evidence)
    hard_negative_review = negative_comparison(evidence)
    statuses = Counter(r["identity_status"] for r in loci)
    accepted = [r for r in loci if r["identity_status"] in ADMITTED]
    family_rows = []
    by_family = defaultdict(list)
    for r in accepted:
        by_family[r["family_call"]].append(r)
    for label, members in by_family.items():
        abundance = Counter(r["identity_status"] for r in members)
        strength = Counter(r["family_confidence"] for r in members)
        profile = Counter(subgenome(r["seqid"]) for r in members)
        family_rows.append(dict(family=label, label_kind="SDR_family" if FAMILY.fullmatch(label) else
                "unassigned" if label == "NA" else "historical_reference_group", accepted=len(members),
                high_confidence=abundance["high_confidence"], probable=abundance["probable"],
                convergent=strength["convergent"], provisional=strength["provisional"],
                unassigned=strength["unassigned"], A=profile["A"], B=profile["B"], D=profile["D"],
                unplaced=profile["unplaced"], loci_marked_for_review=sum(r["review_required"] == "True" for r in members)))
    family_rows.sort(key=lambda r: (-r["accepted"], r["family"]))
    emit("Ta_SDR_family_summary.tsv", family_rows)
    distribution = []
    for sg in ("A", "B", "D", "unplaced"):
        for section in ("subgenome", "chromosome"):
            seqs = [sg] if section == "subgenome" else sorted({r["seqid"] for r in loci if subgenome(r["seqid"]) == sg})
            for seq in seqs:
                matches = [r for r in loci if (subgenome(r["seqid"]) if section == "subgenome" else r["seqid"]) == seq]
                status = Counter(r["identity_status"] for r in matches)
                distribution.append(dict(level=section, seqid=seq, subgenome=sg, candidate_loci=len(matches),
                    admitted_loci=sum(status[s] for s in ADMITTED), **{s: status[s] for s in STATUSES}))
    emit("Ta_SDR_subgenome_distribution.tsv", distribution)
    methods = {
        "Pfam_GA": {"pfam_ga"}, "Pfam_reported": {"pfam_ga", "pfam_reported"},
        "expanded_BLASTP_homology": {"expanded_blast_homology"},
        "expanded_BLASTP_reported": {"expanded_blast_reported"},
        "family_HMM_cutoff": {"family_hmm_cutoff"}, "family_HMM_reported": {"family_hmm_cutoff", "family_hmm_reported"},
        "Phase02_HMM_cutoff": {"legacy_hmm_cutoff"}, "Phase02_HMM_reported": {"legacy_hmm_cutoff", "legacy_hmm_reported"},
        "FAR_pair": {"far_pair"}, "FAR_reported": {"far_component_ga", "far_component_reported", "far_pair"},
    }
    method_rows = []
    for label, routes in methods.items():
        members = [r for r in loci if routes.intersection(r["discovery_routes"].split(";"))]
        statuses_for_method = Counter(r["identity_status"] for r in members)
        method_rows.append(dict(route=label, candidate_loci=len(members), **{s: statuses_for_method[s] for s in STATUSES}))
    report_methods = {r["route"]: r for r in method_rows}
    emit("Ta_SDR_search_method_summary.tsv", method_rows)
    flagged = {r["gene_id"] for r in qc if ANOMALIES.intersection(r["flags"].split(";"))}
    flag_counts = Counter(f for r in qc for f in r["flags"].split(";") if f != "none")
    priority = []
    cand_by_gid = defaultdict(list)
    for r in evidence:
        cand_by_gid[r["gene_id"]].append(r)
    for r in loci:
        gid = r["gene_id"]
        members = cand_by_gid[gid]
        reasons = []
        if r["identity_status"] == "ambiguous":
            reasons.append("weak_reported_only" if all(m["reasons"] == "weak_reported_evidence" for m in members)
                           else "identity_review")
        if r["identity_status"] in ADMITTED and r["family_confidence"] != "convergent":
            reasons.append("family_review")
        if any(m["reasons"] == "competitive_domain_or_homology" for m in members):
            reasons.append("competitor_review")
        if gid in hard_negative_review:
            reasons.append("supplemental_hard_negative_review")
        if gid in flagged:
            reasons.append("gene_model_review")
        if reasons:
            priority.append(dict(gene_id=gid, seqid=r["seqid"], start=r["start"], end=r["end"], family=r["family_call"],
                 identity=r["identity_status"], protein=r["representative_protein"], reasons=";".join(reasons)))
    emit("Ta_SDR_review_queue.tsv", priority)
    patterns = Counter(r["pattern"] for r in homeology)
    copy_counts = Counter(r["copy_status"] for r in copies)
    searchable = sum(r["hsps"] != "NA" for r in copies)
    translated = Counter(r["translation_recomputed"] for r in qc)
    genome_cds = Counter(r["genomic_cds_match"] for r in qc)
    full_labels = [r for r in family_rows if r["label_kind"] == "SDR_family"]
    historical = [r for r in family_rows if r["label_kind"] == "historical_reference_group"]
    duplicates = Counter(r["pattern"] for r in rows("duplicate_candidates"))
    pairs = rows("homeolog_pair_evidence")
    possible_missed = sorted({g for r in pairs if r["reason"] == "outside_sdr_union"
                              for g in (r["gene_a"], r["gene_b"]) if g not in cand_by_gid})
    trees = list(table(RUN / "Ta/local_trees/tree_assessments.tsv"))
    close = sum(r["membership_changed"] == "True" for r in trees)
    searched = len({r["protein_fasta_id"] for r in table(
        ROOT / "database/genomes/Ta/processed/gene_transcript_protein.tsv")} - {"NA", ""})
    direct_count = sum(r["direct_candidate"] == "True" for r in evidence)
    ambiguous_count = sum(r["identity_status"] == "ambiguous" for r in evidence)
    family_top = "、".join(f"{r['family']} {r['accepted']}" for r in full_labels[:8])
    family_strong = "、".join(f"{r['family']} {r['convergent']}" for r in family_rows if r["convergent"])
    dist_table = "\n".join(f"| {r['seqid']} | {r['candidate_loci']} | {r['high_confidence']} | {r['probable']} | {r['ambiguous']} | {r['rejected']} |"
                           for r in distribution if r["level"] == "subgenome")
    status_table = "\n".join(f"| {key} | {statuses[key]} |" for key in STATUSES)
    group_table = "\n".join(f"| {key} | {count} |" for key, count in sorted(patterns.items()))
    copy_table = "\n".join(f"| {key} | {count} |" for key, count in sorted(copy_counts.items()))
    qc_table = "\n".join(f"| {key} | {count} |" for key, count in sorted(flag_counts.items()))
    text = f"""# Phase 03A 普通小麦 SDR 全蛋白组试运行

**PARTIAL · 试运行交付完成，分类和同源关系均为暂定。**

对象为普通小麦 Chinese Spring，IWGSC RefSeq v2.1（GCA_018294505.1），Ensembl Plants 63。同一批 Phase 01 验收数据用于 FASTA、GFF3 和 ID 映射。按 Phase 01 和 Phase 02C 清单重新核对 SHA-256，输入和参考的核对依据在 [输入审计](Ta_SDR_input_audit.tsv)。复用本地原始压缩文件。组装及发布记录见 [Ensembl Plants](https://jun2026-plants.ensembl.org/Triticum_aestivum_refseqv2/Info/Annotation)。

## 全蛋白组搜索与分类

搜索了 {searched:,} 条官方蛋白异构体，四类检出路线共得到 {direct_count:,} 条直接命中蛋白、{len(loci):,} 个候选基因座。候选座上的全部 {len(evidence):,} 条蛋白异构体均保留在证据表。{ambiguous_count:,} 条异构体列入争议 FASTA，含已接纳基因座内仍有争议的异构体。

| 暂定身份 | 基因座 |
|---|---:|
{status_table}

候选并集含 Pfam GA 及非竞争域的低分报告、扩库 BLASTP 报告、已有家族 HMM 报告以及 FAR 配对或单域线索。原 HMM 报告上界和 v0.3 阈值均保留。弱报告包括背景命中，用于保留远缘或不完整蛋白的复核机会。校准失败的模型只提供初筛线索。C/D 使用 Phase 02C 当期沿用的 Phase 02B 启用模型、正负同源、域相容和 FAR 配对判定。Phase 02 旧重建 HMM 搜索另作证据，Phase 02C 尚在比较的重建模型未启用于身份或家族判定。家族模型状态见 [模型规则](Ta_SDR_model_policy.tsv)。

Pfam GA 检出 {report_methods['Pfam_GA']['candidate_loci']} 座。按 v0.3 的双向覆盖和身份条件，扩库 BLASTP 检出 {report_methods['expanded_BLASTP_homology']['candidate_loci']} 座。FAR 成对架构检出 {report_methods['FAR_pair']['candidate_loci']} 座。可分别查看各方法的弱报告和严格命中数。[方法统计](Ta_SDR_search_method_summary.tsv)

复用 Phase 02B/02C 的树评估器，对 {len(trees)} 条具备比较锚点的蛋白构建局部树，{close} 条异构体获准由争议晋为 probable。树按已存规则限额运行，其他病例仍有待复核。争议表列出域坐标、BLASTP 最佳匹配、原流程负参考和另外的 19 条困难阴性结构或序列对照。补充阴性按同一身份、覆盖和分数差条件提示 {len(hard_negative_review)} 个需复核基因座，其中 {sum(r['gene_id'] in hard_negative_review for r in accepted)} 个位于暂定接纳名单。补充比较单列，v0.3 判定使用原开发对照。[异构体证据](Ta_SDR_member_evidence.tsv) · [争议蛋白](Ta_SDR_ambiguous_members.tsv) · [困难阴性比较](Ta_SDR_hard_negative_comparison.tsv) · [参考出处和已有结构](Ta_SDR_reference_comparisons.tsv) · [局部树](runs/Ta/local_trees/tree_assessments.tsv)

## 家族与催化证据

{len(accepted)} 个暂定接纳基因座中有 {len(full_labels)} 个正式 SDR 编号家族和 {len(historical)} 个沿用参考基因标签的历史分组，{len(by_family.get('NA', []))} 座家族未定。家族最多的是 {family_top}。表中的身份分级、家族证据和基序观察分别记录，催化证据尚未达到本批小麦基因座的实验核验。

交叉证据最充分的家族及保守归类基因座数为 {family_strong}。SDR117E 依据 FAR 配对架构，其余四个依据 Phase 02C 开发组可分离的 HMM 与相合的正同源家族。应优先复核 SDR108E、SDR110C、SDR12C、SDR65C、SDR7C、SDR1E、SDR50E、SDR93E、未命名历史分组及归属不一致的已接纳异构体。完整范围见各家族的 provisional、unassigned 和复核队列。[家族表](Ta_SDR_family_summary.tsv) · [人工复核队列](Ta_SDR_review_queue.tsv)

## A/B/D 分布和共线性

| 亚基因组 | 候选 | high_confidence | probable | ambiguous | rejected |
|---|---:|---:|---:|---:|---:|
{dist_table}

| 暂定关系 | 组数 |
|---|---:|
{group_table}

从 GFF3 坐标生成蛋白编码基因顺序。DIAMOND 对每座最长官方异构体进行全基因座蛋白比较，候选蛋白对要求 ≥50% 身份和 ≥60% 双向覆盖。跨亚基因组锚点要求 ≥65% 身份、≥70% 双向覆盖和唯一双向最佳匹配。候选对两侧各需至少两个顺序一致的互为最佳邻基因，在候选基因座 ±12 个编码基因范围内比较。保留正向和倒位链，允许不同染色体编号的候选。候选对用 v0.3 代表转录本做 CDS 全局对齐，要求 CDS 长度比 ≥0.60、全局身份 ≥0.65，并核对已接纳家族是否相容。三联体需三个基因座间的三条边全部通过。组内多拷贝和边不完整的关系保留。上述参数仅用于本轮共线性筛查。基因顺序锚点方法参照 [MCScanX 原始论文](https://doi.org/10.1093/nar/gkr1293)。

当前有 {patterns['syntenic_triad']} 个共线三联体、{patterns['syntenic_dyad']} 个二联体和 {patterns['unlinked_singleton']} 个定位到染色体的未连单座。共检测到 {duplicates['tandem_candidate']} 对相邻复制候选和 {duplicates['proximal_duplicate_candidate']} 对近邻复制候选。{len(possible_missed)} 个并集外已注释基因座与 SDR 候选有双侧共线性和蛋白相似线索，其中部分仍需核对 CDS 与身份。这些结果可用于排查遗漏和模型问题。重排、很短的 CDS、多拷贝家族、未定位支架和相似命中数量限制可能使关联漏报。[亚基因组分布](Ta_SDR_subgenome_distribution.tsv) · [同源组](Ta_SDR_homeolog_groups.tsv) · [候选配对与邻基因](Ta_SDR_homeolog_pair_evidence.tsv) · [复制线索](Ta_SDR_duplicate_candidates.tsv)

## 拷贝缺失线索和模型 QC

二联体和已定位单座共生成 {len(copies)} 个待查亚基因组槽位。对全部 {searchable} 个有明确双侧区间的槽位，以其已接纳同源的蛋白进行 TBLASTN。按同查询、同链、方向一致的近邻 HSP 去重覆盖记录线索。弱命中、区间歧义及组装缺口保留复核。宽窗口可包含其他同源座，相互重叠的窗口也可能指向同一物理位点，因此槽位数不能作为独立缺失基因数。

| 拷贝复核状态 | 槽位 |
|---|---:|
{copy_table}

基因丢失仍待独立证据。无合格命中可作为删除或高发散线索。有明显基因组命中且与现有基因注释重叠的窗口需要检查基因模型、旁系拷贝和 SDR 证据。无重叠的强命中列为疑似注释缺失。[槽位复核](Ta_SDR_homeolog_copy_review.tsv) · [基因组 HSP](Ta_SDR_homeolog_genomic_hsps.tsv)

{len(flagged)} 个候选基因座的至少一条异构体被标记为疑似模型异常或局部域不完整。下表按异构体计数，指标可重叠。蛋白和 CDS ID 检查均无重复，候选 CDS 均重复验证翻译，并从 GFF3 区间和基因组重建 CDS。原始阶段容许的非 AUG 起始和末尾不完整密码子按原术语单列。CDS 翻译一致只说明当前注释内部相容。蛋白与同一参考的多座命中在 QC 和证据表中计数。当前域集只覆盖已有规则和指定竞争酶家族，异常融合观察限于相关域和同源覆盖。

| QC 信号 | 异构体 |
|---|---:|
{qc_table}

CDS 翻译重算共 {sum(translated.values())} 条，内部终止出现在 {sum(int(r['internal_stop_count']) > 0 for r in qc)} 条。基因组重建与 CDS 完全一致 {genome_cds['exact']} 条，仅缺终止密码子 {genome_cds['equal_without_terminal_stop']} 条，其他差异 {genome_cds['discordant_or_incomplete']} 条。候选座中 {sum(int(r['protein_isoforms']) > 1 for r in loci)} 座有多个官方蛋白异构体。[质量控制](Ta_SDR_quality_control.tsv) · [异构体归并](Ta_SDR_isoform_summary.tsv)

## 规程适用性

v0.3 可作为后续麦族多物种分析的统一初筛与证据组织流程。宽域报告量、主要家族的标签冲突、有限的近邻阴性和物种独立对照仍限制正式定案。缺失与复制需要同组装的独立共线或转录支持。建议后续阶段优先人工复核现有队列，保留阈值和校准状态并增加独立验证。
"""
    (OUT / "Phase03A_Report.md").write_text(text, encoding="utf-8")
    return dict(official_proteins=searched, candidates=len(loci), candidate_proteins=direct_count,
                candidate_locus_isoforms=len(evidence), status_counts={s: statuses[s] for s in STATUSES}, families=len(full_labels),
                historical_family_labels=len(historical), subgenome=[r for r in distribution if r["level"] == "subgenome"],
                family_top=full_labels[:8], convergent=[r for r in family_rows if r["convergent"]],
                homeology_counts=dict(patterns), copy_review_counts=dict(copy_counts), reviewed_copy_slots=searchable,
                putative_model_anomaly_loci=len(flagged), qc_flags=dict(flag_counts), outside_union_review_loci=possible_missed,
                genomic_cds_counts=dict(genome_cds), translation_counts=dict(translated), local_trees=len(trees),
                isoform_membership_upgrades=close, supplemental_hard_negative_review_loci=len(hard_negative_review),
                supplemental_hard_negative_review_admitted=sum(r["gene_id"] in hard_negative_review for r in accepted))


def write_manifest(summary):
    stage_path = OUT.relative_to(ROOT).as_posix()
    cmds = [[".venv/phase02/Scripts/python.exe", "-X", "utf8", f"{stage_path}/{script}"]
            for script in ("search.py", "synteny_search.py", "classify.py", "homeology.py", "genome_qc.py", "publish.py")]
    for folder in (RUN, RUN / "hard_negative", SYN, RUN / "genome_qc"):
        for filename in ("blast_commands.json", "commands.json", "settings.json"):
            if (folder / filename).is_file():
                path = folder / filename
                commands = json.loads(path.read_bytes())
                summary.setdefault("component_commands", {})[path.relative_to(OUT).as_posix()] = commands
    bow = subprocess.check_output([str(executable(ROOT, "blastp")), "-version"], text=True).splitlines()[0]
    tblastn = subprocess.check_output([str(executable(ROOT, "tblastn")), "-version"], text=True).splitlines()[0]
    prior = json.loads((C / "run_manifest.json").read_bytes())
    provenance = {}
    for name, path in {"phase02c_negative_panel": C / "benchmark/hard_negative_panel.tsv",
                       "phase02c_panel_sequences": C / "runs/panel_sequences.fasta",
                       "phase02b_classifier": ROOT / "scripts/phase02b_benchmark.py",
                       "phase02b_phylogeny": ROOT / "scripts/phase02b_phylogeny.py",
                       "phase02_hmm_runner": ROOT / "scripts/families/run_hmm_search.py",
                       "phase02_blast_runner": ROOT / "scripts/families/run_blast_search.py",
                       "phase01_translation": ROOT / "scripts/validate_genomes.py"}.items():
        provenance[name] = dict(path=path.relative_to(ROOT).as_posix(), sha256=sha256(path))
    files = [p for p in OUT.iterdir() if p.is_file() and p.name != "run_manifest.json"]
    for p in RUN.rglob("*"):
        if p.is_file() and (p.suffix in {".tsv", ".nwk", ".afa", ".json", ".log"} or
                            p.name in {"version.txt", "binary_sha256.txt", "blast_queries.fasta"}):
            files.append(p)
    tests = {}
    for name in ("regression_tests", "phase02c_tests"):
        path = RUN / f"{name}.log"
        if path.is_file():
            raw = path.read_text(encoding="utf-8-sig")
            count = re.search(r"Ran (\d+) tests?", raw)
            if count and re.search(r"^OK\s*$", raw, flags=re.MULTILINE):
                tests[name] = {"passed": int(count[1]), "path": path.relative_to(ROOT).as_posix()}
    output = dict(status="PARTIAL", execution_status="completed", rule="provisional_v0.3",
                  generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
                  input_assembly="IWGSC_RefSeq_v2.1", input_accession="GCA_018294505.1", ensembl_plants_release=63,
                  input_audit=f"{stage_path}/Ta_SDR_input_audit.tsv", input_provenance=provenance,
                  git_head=subprocess.check_output(["git","rev-parse","HEAD"], cwd=ROOT, text=True).strip(),
                  versions=dict(python=platform.python_version(), platform=platform.platform(),
                                pyhmmer=pyhmmer.__version__, biopython=Bio.__version__, pyyaml=yaml.__version__,
                                blastp=bow, tblastn=tblastn, mafft=prior["versions"]["mafft"],
                                diamond=(SYN / "version.txt").read_text().strip()),
                  diamond_release=json.loads((RUN / "diamond_source.json").read_text(encoding="utf-8-sig")),
                  v0_3_search_parameters=RULES, commands=cmds, summary=summary,
                  tests=tests,
                  checks=dict(replayed_review_py=True, candidate_fasta_ids=True, candidate_loci_verified=True,
                              homeolog_group_partition=True, genomic_copy_search_finished=True),
                  artifacts={p.relative_to(ROOT).as_posix(): dict(bytes=p.stat().st_size, sha256=sha256(p))
                             for p in sorted(files)})
    (OUT / "run_manifest.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    summary = write_report()
    write_manifest(summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
