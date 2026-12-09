"""出具迁移报告与交接，复核闭环产物和历史文件完整性。"""
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
import io
import json
import os
import re
import subprocess

from pyhmmer.plan7 import HMMFile

from compare_species import COMPARISON, FOCUS, STATUSES
from inputs import A, A1, OUT, ROOT, RUN, dump, need, read_snapshot, rel, sha256, table, write_pfam_inventory


PILOT_REPORTS = OUT/"reports"


def markdown_table(rows):
    return "\n".join("| " + " | ".join(str(k) for k in r) + " |" for r in rows)


def fingerprints(snap):
    write_pfam_inventory()
    with HMMFile(ROOT/"projects/SDR/reference/hmm/PF00106.hmm") as handle:
        buffer = io.BytesIO()
        handle.read().write(buffer)
        header = buffer.getvalue().splitlines()[0].decode()
    # 序列化由当前已加载的 HMMER 库执行，头部版本来自实际运行库。
    match = re.search(r"\[([0-9.]+) \|",header)
    need(match is not None,"无法读取已安装 PyHMMER 后端版本")
    versions = snap["versions"] | dict(hmmer=match[1], hmmer_runtime_serialization_header=header, cpu_logical=os.cpu_count())
    dump(OUT/"config/engine_fingerprints.json",versions)
    p = PILOT_REPORTS/"Protocol_Snapshot_Report.md"
    text = p.read_text(encoding="utf-8").split("\n\n### 已装载的 HMMER 后端")[0]
    p.write_text(text.rstrip()+f"\n\n### 已装载的 HMMER 后端\n\n"
                 f"用当前 PyHMMER 库在内存中序列化模型，运行库实际写出的头为 {header}。"
                 "执行时的 YAML 快照保留原摘要，精确后端版本及核验方法见 [引擎指纹](../config/engine_fingerprints.json)。\n",
                 encoding="utf-8")
    return versions


def reports(snap, values):
    species = snap["selected_species"]
    summary = {r["species"]:r for r in values["summary"]}
    family = list(table(COMPARISON/"cross_species_family_counts.tsv"))
    by = {(r["species"],r["family"]):r for r in family}
    trans = {r["species"]:r for r in values["transfer_metrics"]}
    supported = defaultdict(set)
    present = defaultdict(set)
    conflict = Counter()
    for r in family:
        sid,f = r["species"],r["family"]
        if sid not in species:
            continue
        if int(r["supported_family"]):
            supported[f].add(sid)
        if int(r["total_assigned"]):
            present[f].add(sid)
        conflict[f] += int(r["admitted_competing_signal"])
    common = sorted(f for f,s in supported.items() if s==set(species))
    all_detected = sorted(f for f,s in present.items() if s==set(species))
    single = sorted((f,next(iter(s))) for f,s in present.items() if len(s)==1)
    gap = values["gap_panel"]
    source_bias = Counter()
    for r in table(COMPARISON/"reference_species_hit_distribution.tsv"):
        source_bias[r["reference_species"]] += int(r["admitted_representative_loci"])
    library = Counter(r["species"] for r in table(OUT/"config/query_reference_metadata.tsv")
                      if r["label"] in {"positive","historical_prediction"})
    focus = [(s,f,by[s,f]["high_confidence"],by[s,f]["probable"],by[s,f]["ambiguous_hypothesis"],
              by[s,f]["admitted_competing_signal"],by[s,f]["supported_family"])
             for f in FOCUS for s in species]
    bdata = [(s,trans[s]["both_boundary_profiles_reported"],
              f"{100*trans[s]['both_boundary_profiles_reported']/summary[s]['candidate_loci']:.1f}%",
              trans[s]["qualified_SDR108E_and_SDR115E_loci"],
              trans[s]["close_SDR108E_and_SDR115E_loci"]) for s in ("Ta",*species)]
    analysis_108 = "、".join(f"{s} {by[s,'SDR108E']['high_confidence']} / {by[s,'SDR108E']['probable']}" for s in species)
    analysis_115 = "、".join(f"{s} {by[s,'SDR115E']['total_assigned']}" for s in species)
    confidence_examples = "、".join(f"{f}（" + "/".join(by[s,f]["supported_family"] for s in species)+ "）" for f in common)
    ttable = markdown_table((s, f"{trans[s]['ambiguity_fraction']*100:.1f}%",
              trans[s]["admitted_competing_family"],trans[s]["multiple_HMM_families_passed_loci"],
              trans[s]["multiple_HMM_families_reported_isoforms"],trans[s]["no_qualified_ref_core_domain_loci"],
              trans[s]["supplemental_negative_dominant_loci"],trans[s]["supplemental_negative_concordant_loci"]) for s in species)
    stage_ref = [r for r in values["baseline_queries"] if r["cohort"]=="expanded_positive"][0]
    transfer = f"""# v0.3 跨物种迁移复核

比较对象为 { '、'.join(species) } 三个新试运行物种，普通小麦作为归档基线。身份以基因座计，家族归属和模型结构独立记录。正式家族编号计数包含暂定标签，交叉支持更强的子集单列。争议近邻可能对多个参考家族有信号，因此各行的争议数可以重叠。

## 可重复识别的家族

三种材料均检出暂定成员的正式编号家族共有 {len(all_detected)} 个。{ '、'.join(common) } 在三个物种中均有相容的交叉证据。按 {' / '.join(species)} 的顺序，证据更强的成员为 {confidence_examples}。五个家族的证据来自原规程沿用的校准模型与同源证据，或 SDR117E 的 FAR 成对架构。仅一个物种有暂定编号的家族为 { '、'.join(f'{f}（{s}）' for f,s in single) or '无' }。这类差异还需检查参考覆盖、组装和注释。

| 物种 | 争议比例 | 接纳座有家族竞争 | 多家族 HMM 通过的座 | 多家族 HMM 报告的异构体 | 核心域且无合格正同源 | 困难阴性优势 | 同区段阴性域复核线索 |
|---|---:|---:|---:|---:|---:|---:|---:|
{ttable}

有明确竞争性家族线索的标签及涉及座数为 { '、'.join(f'{f} {n}' for f,n in conflict.most_common() if n) or '无' }。多模型报告大多发生在报告阈值层，判定以可比较校准和联合支持为准。补充困难阴性保留在人工复核层。新物种的 rejected 统计采用 v0.3，普通小麦的 25 座 rejected 属于单独的 Phase 03A.1 审计层。

## 重点家族及 SDR108E 与 SDR115E 边界

| 物种 | 家族 | 高置信身份 | 较可能身份 | 争议关联 | 接纳座竞争信号 | 强家族证据 |
|---|---|---:|---:|---:|---:|---:|
{markdown_table(focus)}

SDR108E 高置信身份与较可能身份计数依次为 {analysis_108}，家族内部归属多为暂定。SDR115E 暂定接纳数为 {analysis_115}。表中的家族冲突指标以通过原 v0.3 双向覆盖和身份界限的 BLASTP 为基础，12 bits 范围内才记接近。HMM 的双报告代表搜索背景中的可能邻近。

| 物种 | 两个家族 HMM 均报告 | 占候选座 | 两个家族 BLASTP 均过阈值 | 同一异构体两家族相差不超过 12 bits |
|---|---:|---:|---:|---:|
{markdown_table(bdata)}

本轮没有观察到边界冲突较普通小麦加重的信号。所有材料均没有两族合格同源分差落入 12 bits 的座，且三种新试验材料中的双 HMM 报告比例均低于普通小麦。SDR108E 仍有大量依赖宽域与同源的较可能级成员，亚家族边界仍待验证。SDR50E 在大麦有暂定归属，粗山羊草和野生二粒小麦尚无通过的归属。现有小规模校准和争议局部树不足以验证家族缺失。

## 参考覆盖和背景效应

正参考来源为 { '、'.join(f'{s} {n}' for s,n in library.most_common()) }。暂定接纳代表蛋白最佳合格正命中来源为 { '、'.join(f'{s} {n}' for s,n in source_bias.most_common()) }。参考取样与亲缘距离均影响命中，本轮没有独立真值集可估计跨物种灵敏度或特异性。{gap['panel_loci']} 个带 SDR 核心域且缺少合格正同源的座进入局部参考缺口比较。共形成 {gap['cross_species_pairs']} 对满足同源界限的跨物种局部相似配对和 {gap['local_components']} 个相似性连通组。它们是补充禾本科参考、核查短模型和进一步取树的候选材料，正式分支和家族编号仍待验证。

原始候选数较多的是 {max(species,key=lambda s:summary[s]['candidate_loci'])}。按同一蛋白编码基因座分母，{ '、'.join(f"{s} 每千座 {summary[s]['candidates_per_1000_coding']:.2f}" for s in species) }。粗山羊草与野生二粒小麦的官方异构体数相对基因座数较多，两个近缘组的争议比例也较高。倍性、谱系、注释负担与参考覆盖共同影响这些指标。三个物种每类背景只有单个样本，无法单独估计倍性效应。

普通小麦沿用历史审计基线。归档查询集对照显示，同一编号的共有正参考序列一致。为统一隔离受试物种，大麦 SDR73C 参考 {stage_ref['historical_only']} 在新面板剔除，同簇保留 {stage_ref['new_only']}。两条参考差异应纳入解释 SDR73C 的历史比较。普通小麦的 SDR108E 与 SDR115E 指标从归档 HSP 重算。

可复制的部分包括同一参考面板、阈值、异构体全搜和基因座归并。全族推广所需的额外验证包括重点家族的近缘独立对照、分类冲突复核和模型结构核验。

[家族分布](../comparison/cross_species_family_counts.tsv) · [家族置信度](../comparison/cross_species_family_confidence.tsv) · [迁移检查](../comparison/transfer_conflict_metrics.tsv) · [参考缺口候选](../comparison/reference_gap_candidates.tsv) · [归档查询集比较](../comparison/historical_baseline_query_comparison.tsv)
"""
    (PILOT_REPORTS/"Cross_Species_Transfer_Report.md").write_text(transfer,encoding="utf-8")
    table_rows = [(s,summary[s]["official_isoforms"],summary[s]["protein_coding_loci"],summary[s]["total_mapped_loci"],
                  summary[s]["candidate_loci"],*(summary[s][k] for k in STATUSES),summary[s]["formal_SDR_labels"],
                  summary[s]["family_unassigned_loci"],summary[s]["model_warning_loci"]) for s in (*species,"Ta")]
    metrics = []
    for sid in species:
        q=json.loads((OUT/"results"/sid/"quality_control.json").read_bytes())
        search=json.loads((RUN/sid/"search_status.json").read_bytes())
        metrics.append((sid,q["candidate_proteins"],q["candidate_locus_isoforms"],q["tree_assessments"],q["tree_membership_upgrades"],
                        search["elapsed_seconds"],q["checked_protein_gff_mappings"]))
    main = f"""# Phase 03B-1 麦族代表物种 SDR 全蛋白组试运行

**PARTIAL。** 三个代表物种的全蛋白组筛查和归档核验已完成。三者共搜索 {sum(summary[x]['official_isoforms'] for x in species):,} 条官方蛋白异构体，发现 {sum(summary[x]['candidate_loci'] for x in species):,} 个候选基因座。v0.3 保持暂定。

## 物种选择和输入质量

九个 Phase 01 材料重新核对为 READY。麦族为 Ta、Td、Tdic、Tu、Aet、Hv、Sc，拟南芥和水稻作为潜在外群。Aet 对应 DD 近缘二倍体，Tdic 对应 AABB 野生四倍体，Hv 对应 HH 较远缘大麦代表。选择理由、各自组装与原始数据摘要见 [物种选择](Species_Selection_Report.md) 和 [输入清单](../input_manifest.tsv)。[更多大麦组装信息](https://jun2026-plants.ensembl.org/Hordeum_vulgare/Info/Annotation/)

| 物种 | 官方蛋白异构体 | 有蛋白映射的独立编码座 | 全部映射独立座 | 候选座 | high_confidence | probable | ambiguous | rejected | SDR 编号家族 | 家族未定接纳座 | 模型预警座 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{markdown_table(table_rows)}

Ta 使用审计后基线，原 v0.3 的 ambiguous 和 rejected 分别为 {summary['Ta']['v03_ambiguous']} 与 {summary['Ta']['v03_rejected']}。模型预警按候选座中任一异构体的长度相对证据、域覆盖、翻译或组合域信号登记。Ta 此列复用 Phase 03A.1 的异常清单，比较模型数时保留统计定义差异。各家族的置信度、状态和序列长度见[比较表](../comparison/cross_species_family_counts.tsv)。

## 执行与质控

| 物种 | 直接命中蛋白 | 候选座全部异构体 | 局部树 | 异构体升为 probable | 搜索耗时秒 | GFF3 映射复核数 |
|---|---:|---:|---:|---:|---:|---:|
{markdown_table(metrics)}

新物种逐条核对蛋白和 CDS FASTA 的唯一 ID、CDS 翻译、基因—转录本—CDS 关系、父子坐标及基因组序列区间。候选集合、去重分类、家族统计和 FASTA 索引均可回放。局部树用既有锚点规则和相同上限，只有通过 v0.3 的适格争议成员升级为 probable。应把原始 HMM 和 BLASTP 报告视为检索记录，域结构、同源和竞争信息共同决定身份。

首次运行分类时，GFF3 组装声明的前缀检查只覆盖双井号形式。已纳入本批 Ensembl 文件的井号加感叹号声明，实际比较的组装号和坐标要求沿用原验收。回归用例可重放该输入。搜索结果和生物学阈值沿用已冻结版本。

## 结论与交接

三个物种共同显示较强家族证据的是 { '、'.join(common) }。数量、参考偏倚、模型状态和 SDR108E 与 SDR115E 的比较详见 [迁移报告](Cross_Species_Transfer_Report.md)。本轮结果支持启动 **Phase 03B-2 暂定统一筛查**，可按同一规则扩大覆盖。正式成员清单冻结仍需解决重点家族边界并补齐独立近缘对照。本轮跨物种差异用于描述和组织后续复核。

[交接说明](Phase03B1_Handoff.md) · [规程快照](Protocol_Snapshot_Report.md) · [运行清单](../run_manifest.json)
"""
    (PILOT_REPORTS/"Phase03B1_Report.md").write_text(main,encoding="utf-8")
    handoff = """# Phase 03B-1 交接

**PARTIAL，统一试运行交付完成。** 用 reports/Phase03B1_Report.md 查看分母、分类和阶段判断，用 comparison/ 的 TSV 查看逐家族证据。results 下每个子目录为单物种结果，基因座分类使用 gene_id，异构体证据使用 protein_id 和 transcript_id。可疑家族和模型问题分别跟踪。

## 重放

使用项目根目录下现有 Phase 02 Windows 环境。若同一运行的快照和 runs 已保留，可从 classify_species.py 或 compare_species.py 开始重放证据整合。重新冻结快照和重新搜索用于另一次完整重演。普通小麦从 Phase 03A 和 Phase 03A.1 读取。

```powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/inputs.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/screen_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/classify_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/compare_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/publish.py
```

原始搜索命中、软件命令、局部树和搜索计时归档在 runs。蛋白组临时索引和可重建的目标 FASTA 留在本地工作目录，版本控制规则排除该运行目录。快照内的 HMM 阈值和查询队列用于下一轮一致性复核。若扩展一批新物种，应预先记录整个受试组如何排除本物种参考，以及参考集合变化对阶段间比较的影响。

后续审查优先追踪 SDR108E、SDR115E、SDR50E、多家族竞争位点、局部树限额外的争议座和 [参考缺口候选](../comparison/reference_gap_candidates.tsv)。升级、拒绝和独立功能证据分别归档。
"""
    (PILOT_REPORTS/"Phase03B1_Handoff.md").write_text(handoff,encoding="utf-8")
    return dict(common_numbered_families=all_detected, convergent_families_all_species=common,
                single_species_family_labels={f:s for f,s in single},family_competing_signal_counts=dict(conflict))


def historical_integrity():
    expected = {}
    for r in table(OUT/"input_manifest.tsv"):
        expected[r["path"]]=r["sha256"]
    for directory in (A,A1):
        prior = json.loads((directory/"run_manifest.json").read_bytes())
        for key,item in prior["artifacts"].items():
            if key in expected:
                need(expected[key]==item["sha256"],f"前后清单有不同校验值：{key}")
            expected[key]=item["sha256"]
    for key,value in json.loads((A1/"runs/input_sha256.json").read_bytes()).items():
        if key in expected:
            need(expected[key]==value,f"历史底层记录和本轮清单不同：{key}")
        expected[key]=value
    for key,expected_hash in expected.items():
        need(sha256(ROOT/key)==expected_hash,f"阶段审计期间源文件发生变化：{key}")
    dump(RUN/"upstream_integrity.json",dict(files_checked=len(expected),sha256=expected))
    return len(expected)


def manifest(snap, versions, values, findings, prior_count):
    commands = [[ ".venv/phase02/Scripts/python.exe", "-B","-X","utf8", f"{rel(OUT)}/{script}.py"]
                for script in ("inputs","screen_species","classify_species","compare_species","publish")]
    test_logs = {}
    for kind in ("base","phase02c","phase03b1"):
        path=RUN/"tests"/f"{kind}.log"
        if path.is_file():
            text=path.read_text(encoding="utf-8-sig")
            number=re.search(r"Ran (\d+) tests?",text)
            need(number and re.search(r"^OK\s*$",text,re.MULTILINE),f"测试未通过：{kind}")
            test_logs[kind]=dict(passed=int(number[1]),path=rel(path))
    need(len(test_logs)==3,"现有测试或回归测试缺少运行记录")
    search={}
    for s in snap["selected_species"]:
        path=RUN/s/"search_status.json"
        receipt=json.loads(path.read_bytes())
        need(receipt["snapshot_sha256"]==sha256(OUT/"config/v03_execution_snapshot.yaml") and
             receipt["execution_script_sha256"]==sha256(OUT/"screen_species.py"),f"{s} 搜索快照或执行脚本摘要有变")
        search[s]=receipt | {"blast_commands":json.loads((RUN/s/"blast_commands.json").read_bytes())}
    artifacts = {}
    for path in sorted(OUT.rglob("*")):
        if not path.is_file() or path.name=="run_manifest.json" or "__pycache__" in path.parts or (
                "runs" in path.parts and (path.name=="proteome.fasta" or path.name.startswith("protein_db."))):
            continue
        artifacts[rel(path)]={"bytes":path.stat().st_size,"sha256":sha256(path)}
    obj=dict(status="PARTIAL",execution_status="completed",rule="v0.3_provisional",
        generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        frozen_snapshot_sha256=sha256(OUT/"config/v03_execution_snapshot.yaml"),versions=versions,
        input_manifest=rel(OUT/"input_manifest.tsv"),historical_and_frozen_files_verified=prior_count,
        historical_commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
        selected_species=snap["selected_species"],search=search,comparative_statistics=values,
        comparative_findings=findings,commands=commands,tests=test_logs,artifacts=artifacts,
        implementation_corrections=[
            dict(area="GFF3 coordinate audit",description="Accept both #!genome- and ##genome- metadata prefixes; the same assembly accession and coordinates remain required.",regression="test_gff_ensembl_assembly_and_cds_parent"),
            dict(area="Pfam inventory presentation",description="Record exact FAR model accession revisions; the source receipt does not name an overall Pfam release for those two archived files.")])
    dump(OUT/"run_manifest.json",obj)


if __name__=="__main__":
    snap=read_snapshot()
    values=json.loads((COMPARISON/"comparison_totals.json").read_bytes())
    versions=fingerprints(snap)
    findings=reports(snap,values)
    historical_count=historical_integrity()
    manifest(snap,versions,values,findings,historical_count)
    print(f"已核对 {historical_count} 个历史或冻结输入，生成 Phase 03B-1 报告与交接",flush=True)
