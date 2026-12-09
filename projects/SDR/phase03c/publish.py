"""生成家族结果、总报告、交接说明和输出校验清单。"""
from collections import Counter

from run_phylogeny import BOUNDARY, FAMILIES, OUT, SHARED, SPECIES
from phase23_shared import AUDIT, ROOT, artifact_manifest, checked, emit, read_json, relative, table, tsv, write


SCENARIOS={"strict":"冻结严格比较","provisional":"暂定接纳","evidence_rich":"附加证据较强子集","strict_core":"严格成员高占有列",
           "full":"全长与短型","shared_core":"两短型共有核心列","cluster_balanced":"每簇一条参考","omit_shared_cluster":"移除共享参考簇"}
REPORTS={f:OUT/f/"Report.md" for f in (*FAMILIES,BOUNDARY)}


def runs(data):
    return [(k,d) for k,d in data.items() if k in SCENARIOS and d["status"]=="estimated"]


def main_table(data):
    return table(("集合","基因座","树末端","ML 模型","双支持／内部边","对齐列","保守列","警示末端"),
        [(SCENARIOS[k],d["loci"],d["tips"],d["model"],f'{d["joint_supported"]}／{d["internal_splits"]}',
          d["columns"],d["conserved_columns"],d["flagged_member_tips"]) for k,d in runs(data)])


def source_links(data):
    links=[]
    for s,d in runs(data):
        files=[("成员","members.tsv"),("MSA","alignment.fasta"),("树","ml.treefile"),("模型报告","ml.iqtree"),
               ("分支支持","branch_support.tsv"),("保守列","alignment_columns.tsv"),("基序","motif_occurrences.tsv"),
               ("异常序列","sequence_QC.tsv"),("物种统计","species_member_counts.tsv"),
               ("物种对距离","species_pair_divergence.tsv"),("PDF","overview.pdf"),("SVG","overview.svg"),("PNG","overview.png")]
        links.append(f"- **{SCENARIOS[s]}**　"+" · ".join(f"[{k}]({s}/{f})" for k,f in files))
    return "\n".join(links)


def family_report(fam,data):
    diff=data["sensitivity"]
    strict=data.get("strict",{})
    use=diff["basis"]
    provisional=data["provisional"]
    counts=[(sid,strict.get("species_counts",{}).get(sid,0),
             *([data[use]["species_counts"][sid]] if use!="strict" else []),provisional["species_counts"][sid]) for sid in SPECIES]
    headers=("物种","冻结严格集",*(["证据较强子集"] if use!="strict" else []),"暂定接纳集")
    if use=="strict":
        caution="两棵树对应同一历史鉴定口径下的不同纳入范围。"
    else:
        caution=("历史严格集中为 0 座，因此严格树与相应统计不可估计。历史排除记录显示缺少符合原标准的核心域或 FAR 证据。"
                 "证据较强子集要求高置信 SDR、家族支持、完整模型和无主要冲突，用于附加敏感性分析。")
    if fam=="SDR114C":
        core=data["strict_core"]
        change=data["core_sensitivity"]
        caution+=(f" 925 aa 的 historical:1544 明显长于成员。附加树移除此锚点，并保留严格成员占有率至少 80% 的 "
                  f"{core['columns']} 个比对列。限制到同一批 111 座后，与严格全比对树共享 {change['shared_splits']} 个分割，"
                  f"其中 {change['jointly_supported_shared_splits']} 个在两棵树均达到双支持指标。")
    divergences=[]
    motifs=[]
    for s,d in runs(data):
        p=[r for r in tsv(OUT/fam/s/"species_pair_divergence.tsv") if
           r["species_1"]!=r["species_2"] and r["median_pairwise_p_distance"]!="NA"]
        lo=min(p,key=lambda x:float(x["median_pairwise_p_distance"]))
        hi=max(p,key=lambda x:float(x["median_pairwise_p_distance"]))
        divergences.append((SCENARIOS[s],f'{lo["species_1"]}／{lo["species_2"]} {float(lo["median_pairwise_p_distance"]):.3f}',
                            f'{hi["species_1"]}／{hi["species_2"]} {float(hi["median_pairwise_p_distance"]):.3f}',
                            f'{d["median_interspecies_p_distance"]:.3f}',d["member_exact_sequence_groups"]))
        motifs.append((SCENARIOS[s],d["cofactor_like_member_tips"],d["catalytic_YxxxK_like_member_tips"],
                       d["core_columns"],d["informative_columns"],d["missing_support"],d["ufboot_correlation"]))
    write(REPORTS[fam],f"""
# {fam} 家族分析

{caution}

{main_table(data)}

## 七物种成员分布

{table(headers,counts)}

## 序列分化

物种对使用共同可判读的氨基酸列，计算未校正差异比例。每对至少覆盖较短序列的 60%，且共同残基不少于 50。统计纳入旁系及同源拷贝，样本数、倍性和基因座构成会影响中位数。计数中的零指当前数据口径未纳入成员。

{table(("集合","物种对中位数最小","物种对中位数最大","跨物种对中位数的中位数","精确序列组"),divergences)}

## 支持度与敏感性

两棵树限制到 {diff['shared_loci']} 个共有基因座后，共有 {diff['shared_splits']} 个无根分割，Robinson–Foulds 距离为 {diff['rf_distance']}，分割 Jaccard 为 {diff['split_jaccard']}。{diff['jointly_supported_shared_splits']} 个共有分割在两边均具有 SH-aLRT ≥80 和 UFBoot ≥95。共同基因座中 {diff['shared_loci_with_isoform_change']} 座在两套纳入口径下选中的异构体不同。树末端的官方 ID、蛋白序列和筛选字段保留在成员名录。

保守列按至少 80% 成员覆盖及可判读残基中至少 90% 一致计算。基序表为 TG...G.G 和 Y...K 的位置扫描。MAFFT 对齐、同一对齐中的高支持与基序保留供谱系和模型解释。酶活及正交关系需要额外证据。对精确重复序列及支持缺失的内部边以分支表为准。

{table(("集合","检出辅因子样模式的成员","检出 YxxxK 样模式的成员","高占有列","简约信息列","支持缺失边","UFBoot 收敛相关系数"),motifs)}

{source_links(data)}
""")


def boundary_report(data):
    tracks={}
    for s,_ in runs(data):
        tracks[s]={r["protein_id"]:r for r in tsv(OUT/BOUNDARY/s/"boundary_placement.tsv")}
    focus=[pid for pid,r in tracks["full"].items() if r["gene_id"] in
           {"AET1Gv20441900","TuG1812G0100001929.01","HORVU.MOREX.r3.1HG0047060"}]
    placement=table(("蛋白","全长与短型最近锚","共有核心最近锚","每簇一参考最近锚","移除共享簇最近锚"),
        [(pid,*[tracks[s][pid]["nearest_anchor_label"] for s in
                ("full","shared_core","cluster_balanced","omit_shared_cluster")]) for pid in sorted(focus)])
    anchors=list(tsv(OUT/BOUNDARY/"full/members.tsv"))
    clusters={fam:len({r["cluster"] for r in anchors if r["family"]==fam and r["role"]=="reference"})
              for fam in ("SDR7C","SDR73C")}
    labels=[r["original_id"] for r in anchors if r["role"]=="reference" and r["family"]=="SDR73C" and r["cluster"]==SHARED]
    counts=table(("场景","SDR73C 最近","SDR7C 最近","两组参考分隔边","双高支持分隔边","UFBoot 收敛相关系数"),
        [(SCENARIOS[s],d["nearest_SDR73C_tips"],d["nearest_SDR7C_tips"],d["anchor_separating_splits"],
          d["well_supported_anchor_separating_splits"],d["ufboot_correlation"]) for s,d in runs(data)])
    not_converged=[SCENARIOS[s] for s,d in runs(data) if not d["ufboot_converged"]]
    convergence_note=("未达到 0.99 全树 UFBoot 收敛相关系数的场景为 "+"、".join(not_converged)+"。该场景的支持值作诊断参考。"
                      if not_converged else "四场景均达到 0.99 的全树 UFBoot 收敛相关系数。")
    agreement=sum(all(rows[pid]["nearest_anchor_label"]=="SDR73C" for rows in tracks.values())
                  for pid in tracks["full"])
    write(REPORTS[BOUNDARY],f"""
# SDR73C／SDR7C 家族边界

纳入 22 个复核座，包含两个争议座的多个非重复蛋白模型。AET .7 与 .2 同序列，.7 关联保留于排除表。.3 的同源命中低于 v0.3 门槛，序列保留在前序证据包。大麦候选序列只保留一次，Q42850 精确匹配参考排除。

SDR7C 有 {clusters['SDR7C']} 个历史参考簇，缺少已归档的实验阳性。SDR73C 有 {clusters['SDR73C']} 个归档簇。{'、'.join(labels)} 共享一个簇。每簇一条参考的场景在该簇仅保留 P21218，以控制相关参考的重复采样。移除该簇后只余短参考 historical:785，属于对锚点依赖性的压力检验。独立且全长的参考仍不足以冻结家族界线。

{main_table(data)}

{counts}

{agreement} 条候选蛋白在四个场景均最靠近 SDR73C 参考。四棵树均有一条分支将全部这些候选及可用 SDR73C 锚点与 SDR7C 参考分开，SH-aLRT 和 UFBoot 均为 100。{convergence_note}

## 优先座模型

{placement}

最近锚点按无根树枝长距离描述，树上存在多条相关参考时仍按各自同源簇记录。短型和长型在共享核心列中比较，移除共享簇场景检验参考依赖。复核队列由 SDR73C 参考敏感座构成，SDR7C 一侧以参考为主。这组距离和分隔边支持本队列的家族假设，座级边界状态继续待审。参考物种、证据类别、簇和树末端名称可回溯至成员表。

{source_links(data)}

[四场景逐蛋白对照](comparison_across_scenarios.tsv) · [核心列长短配对](shared_core/disputed_long_short_pairs.tsv) · [全长模型放置](full/boundary_placement.tsv) · [核心列放置](shared_core/boundary_placement.tsv) · [单簇参考放置](cluster_balanced/boundary_placement.tsv) · [移除共享簇放置](omit_shared_cluster/boundary_placement.tsv) · [排除记录](excluded_isoforms.tsv)
""")


def verify_inputs():
    for r in tsv(OUT/"input_manifest.tsv"):
        checked(ROOT/r["path"],r)


def publish():
    verify_inputs()
    summary=read_json(OUT/"analysis_summary.json")
    for fam in FAMILIES:
        family_report(fam,summary[fam])
    boundary_report(summary[BOUNDARY])
    rows=[]
    for f,d in summary.items():
        for s,v in d.items():
            if s in SCENARIOS:
                rows.append(dict(family=f,scenario=s,status=v["status"],loci=v.get("loci",0),tips=v.get("tips",0),
                                 model=v.get("model","NA"),joint_supported=v.get("joint_supported","NA"),
                                 internal_splits=v.get("internal_splits","NA"),
                                 conserved_columns=v.get("conserved_columns","NA")))
    emit(OUT/"scenario_summary.tsv",rows)
    counts=table(("家族","冻结严格数","暂定接纳数","严格／补充与暂定共有分割","两套均双高支持"),
        [(f,summary[f]["strict"].get("loci",0),summary[f]["provisional"]["loci"],
          summary[f]["sensitivity"]["shared_splits"],summary[f]["sensitivity"]["jointly_supported_shared_splits"])
         for f in FAMILIES])
    b=summary[BOUNDARY]
    w=read_json(OUT/"test_results.json")
    core114=summary["SDR114C"]["core_sensitivity"]
    write(OUT/"Phase03C_Report.md",f"""
# Phase 03C 重点家族系统发育分析

已完成有数据的五家族及 SDR73C／SDR7C 边界计算。交付状态为 PARTIAL，原因是 SDR460A 冻结严格集为空。Phase 03B-2.3 的 22 座、58 条异构体裁决独立存放。其中 19 座 SDR73C 为暂定归属，两个争议座及大麦精确匹配座保留家族未定。

{counts}

SDR460A 的冻结严格比较集为空，保留 105 座证据较强子集与 122 座暂定接纳集的比较，严格树不可估计。其余四个家族完成严格与暂定两套树。总计 {sum(r['status']=='estimated' for r in rows)} 个有数据的场景。每个场景均交付 MAFFT 对齐、IQ-TREE 2 模型选择及无根 ML 树、分支支持、保守位点、物种计数、分化统计和三种科研图件。

SDR114C 去除 925 aa 历史参考，并以 {summary['SDR114C']['strict_core']['columns']} 个高占有比对列复做严格成员树。与严格全比对树共有 {core114['shared_splits']} 个分割，两边均达到双支持指标的分割有 {core114['jointly_supported_shared_splits']} 个。

边界分析在全长混合、共有核心、每簇一条参考、移除共享参考簇四个场景中分别得到 {b['full']['well_supported_anchor_separating_splits']}、{b['shared_core']['well_supported_anchor_separating_splits']}、{b['cluster_balanced']['well_supported_anchor_separating_splits']}、{b['omit_shared_cluster']['well_supported_anchor_separating_splits']} 个双高支持的参考分隔边。两个争议基因的短模型对应下游编码起点，官方 GFF3、基因组、cDNA、CDS 和蛋白可逐段对账。AET 有三条非典型剪接连接，是否真实表达仍需读段支持。边界现有参考高度相关，移除共享簇后 SDR73C 只余一条短历史锚点，座级归属待进一步审定。

## 方法与可比性

严格与暂定成员沿用冻结名录及原有 v0.3 状态。每个基因座按家族证据、身份、模型完整性、域和同源分数排序选择异构体。系统发育分析从官方归档蛋白提取序列，并用带来源和簇标识的参考定位。ModelFinder 在 LG、WAG、JTT、VT、Dayhoff、PMB 六类经验交换矩阵及 IQ-TREE 可选的位点速率模型中按 BIC 选择。节点保留 1000 次 SH-aLRT 和 1000 次 UFBoot。定根、正交关系及亚基因组扩张需独立证据。语义上两套分析口径下的差异也包含抽样变化。

本阶段以本地官方蛋白、冻结证据、校验过的裁决叠加层为输入。运行 {w['passed']} 项适用测试通过，失败 {w['failed']} 项。[IQ-TREE 2 官方版本](https://github.com/iqtree/iqtree2/releases/tag/v2.4.0)

## Phase 04 建议

- 先用 SDR114C、SDR117E、SDR119C、SDR368C 的严格比较集及双支持一致分支开展共线性、同源拷贝和跨物种正交验证。
- SDR460A 保持单列，结合独立参考和现有域模型覆盖原因，再评估能否纳入同口径比较。
- 对两个边界争议座复核原始 RNA 比对或全长转录本，并补充跨簇全长参考后重新评估 SDR73C／SDR7C 边界。大麦保留异种同源支持及相关簇限制。

{' · '.join(f'[{f}]({f}/Report.md)' for f in (*FAMILIES,BOUNDARY))}

[Phase 03B-2.3 裁决](../phase03b23/Phase03B23_Report.md) · [场景汇总](scenario_summary.tsv) · [测试回执](test_results.json) · [交接说明](Handoff.md) · [输出校验](run_manifest.json)
""")
    write(OUT/"Handoff.md","""
# Phase 03C 交接与复现

成员来源为 Phase 03B-2 冻结目录，加上独立 Phase 03B-2.3 裁决的边界样本。各树目录的成员表映射原始 ID、选择证据、版本及序列摘要。阶段保留所有官方历史归档。裁决为自动化证据整理。

从仓库根目录运行。MAFFT 使用 Phase 02 归档版本。IQ-TREE 2 路径可通过 `SDR_IQTREE2` 指定，或将官方 Windows 2.4.0 发行包解压到 `.venv/phase02/iqtree2`。官方 Windows 发行包本地 SHA-256 为 `93f488a6cfef96ef664b23fefe5be97c2c80ebcae9cd2031c0cac92b467278be`。图件依赖 matplotlib 3.11.2，PDF 标签测试依赖 pypdf 7.3.1，预览使用 Poppler。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
& $py -B -X utf8 projects/SDR/phase03b23/splice_models.py
& $py -B -X utf8 projects/SDR/phase03b23/adjudicate.py
& $py -B -X utf8 projects/SDR/phase03c/run_phylogeny.py prepare
& $py -B -X utf8 projects/SDR/phase03c/run_phylogeny.py infer --workers 6 --threads 2
& $py -B -X utf8 projects/SDR/phase03c/analyze_trees.py
& $py -B -X utf8 projects/SDR/phase03c/plot_families.py --render-pdf
& $py -B -X utf8 projects/SDR/phase03c/verify_phase.py
& $py -B -X utf8 projects/SDR/phase03c/publish.py
& $py -B -X utf8 projects/SDR/phase03c/verify_phase.py --hash-only
```

同一输入和参数可读取 IQ-TREE 检查点。不同参数的实验单独建目录。树为无根 ML 结果，图用矩形布局。分支支持阈值仅用于结果摘要，原 v0.3 规则保持原样。共有核心场景提供原始列映射。各图同时交付 PDF、SVG、PNG。输入清单记录实际校验值。输出清单逐文件记录 SHA-256。

[主报告](Phase03C_Report.md) · [输入清单](input_manifest.tsv) · [输出清单](run_manifest.json) · [IQ-TREE 2 官方版本](https://github.com/iqtree/iqtree2/releases/tag/v2.4.0)
""")
    artifact_manifest(OUT,status="PARTIAL",strict_SDR460A="not_estimable_archived_strict_set_empty",
                      estimated_scenarios=sum(r["status"]=="estimated" for r in rows),
                      unresolved_scope="SDR73C_SDR7C_and_Hv_exact_self_locus",tests=w)


if __name__=="__main__":
    publish()
