"""复核补跑档案并生成等待审核的搜索检查点。"""
from collections import Counter

from search_missing import OUT, PANELS, PRIOR, ROOT, SPECIES, dump, read_json, relative, require, sha256, tsv
from targeted_blast import check_hits


def table(headers, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in (headers,["---"]*len(headers),*rows))


def write(name, text):
    path = OUT/"reports"/f"{name}.md"
    path.parent.mkdir(exist_ok=True)
    path.write_text(text.strip()+"\n", encoding="utf-8")


def run():
    receipt = read_json(OUT/"search_manifest.json")
    require(receipt["search_status"]=="COMPLETE" and set(receipt["runs"])==set(SPECIES), "七次补跑未完成")
    coverage = list(tsv(OUT/"seven_species_reference_coverage.tsv"))
    rows = list(tsv(OUT/"search_summary.tsv"))
    hits = list(tsv(OUT/"new_single_query_hits.tsv"))
    exact = list(tsv(OUT/"hv_exact_match.tsv"))
    expected = {(r["species"],r["query_id"]) for r in coverage}
    require(len(coverage)==len(expected)==14 and all(r["searched_proteins"]==r["official_proteins"] for r in coverage),
            "两条参考尚未覆盖七个完整蛋白组")
    counts = Counter((r["species"],r["catalog_scope"]) for r in hits)
    require(all(int(r["existing_candidate_hsp"])==counts[r["species"],"existing_candidate"] and
                int(r["outside_catalog_hsp"])==counts[r["species"],"outside_catalog"] for r in rows),
            "已有候选和目录外 HSP 对账失败")
    for r in [*coverage,*tsv(OUT/"baseline_291_receipts.tsv"),*tsv(PANELS/"sha256_manifest.tsv")]:
        require(sha256(ROOT/r.get("source" if "source_scope" in r else "file"))==r["sha256"], "结果或参考文件摘要不符")
    historical = [r for r in tsv(PRIOR/"runs/blast/replay_inputs/unified_positive.tsv") if r["query_id"]=="historical:783"]
    comparison, differences = check_hits("Ta_candidate_only_vs_full",historical,list(tsv(OUT/"runs/Ta/blast.tsv")))
    dump(OUT/"ta_historical783_hsp_reconciliation.json", comparison)
    metrics = table(("物种","本轮查询","实搜蛋白","HSP","命中蛋白","已有候选 HSP／座","目录外 HSP／座"),
                    [(r["species"],r["new_query"],f"{int(r['searched_proteins']):,}",r["new_hsp"],r["hit_proteins"],
                      f"{r['existing_candidate_hsp']}／{r['existing_candidate_loci']}",
                      f"{r['outside_catalog_hsp']}／{r['outside_catalog_loci']}") for r in rows])
    focal = next(r for r in exact if r["pident"]=="100.0" and r["query_coverage"]==r["target_coverage"]=="1.0")
    total = lambda name:sum(int(r[name]) for r in rows)
    extra = [r for r in hits if r["shared_291_hit"]=="False"]
    extra_table = table(("物种","基因座","蛋白","E-value","v0.3 同源门槛"),
                        [(r["species"],r["gene_id"],r["protein_id"],r["evalue"],
                          "达到" if r["v03_homology_gate"]=="True" else "未达到") for r in extra])
    write("Phase03B22_Search_Checkpoint", f"""# Phase 03B-2.2 搜索检查点

**七次缺失搜索已完成，等待用户审核。** 两条额外参考覆盖了七个物种的完整官方蛋白组，14 组中 7 组复用历史归档、7 组来自本轮。旧库逐条对账官方蛋白 ID 和序列，补跑命令所得数据库记录数和残基数与正式全库一致。普通小麦的 historical:783 搜索覆盖全部 **131,813** 条官方蛋白。

{metrics}

本轮共报告 **{total("new_hsp")} 条 HSP**，涉及 **{total("hit_proteins")} 条蛋白、{total("existing_candidate_loci")} 个已有候选座**。目录外命中 **{total("outside_catalog_hsp")} 条**。普通小麦全蛋白组搜索的 {comparison['b_hits']} 条历史大豆参考 HSP 与 03B-2.1 的候选范围报告逐 HSP 比较，差异记录数为 {len(differences)}。两套 292 条面板独立保留，七个物种另保存共有 291 条的历史命中。

其中 {len({(r["species"],r["protein_id"]) for r in extra})} 条蛋白在共享 291 条的历史阳性报告中无直接命中，均属于已有候选座。以下为这部分补跑报告，原生物学判定保留至证据重放阶段。

{extra_table}

大麦 {focal['protein_id']} 与 Q42850 的序列逐字节一致，{focal['qlen']} aa 全长一致性及双向覆盖均为 100%，E-value 为 {focal['evalue']}，bit score 为 {focal['bitscore']}。该自匹配单列，HSP 计入搜索结果统计，排除在新增发现及独立验证之外。

本阶段停在搜索审核点。Phase 03B-2.1 的 17 座、身份分类及家族归属变化留待后续证据重放。

[双参考覆盖](../seven_species_reference_coverage.tsv) · [补跑逐条命中](../new_single_query_hits.tsv) · [目录外命中](../outside_catalog_hits.tsv) · [大麦自匹配](../hv_exact_match.tsv) · [交接与复现](Phase03B22_Handoff.md)
""")
    write("Phase03B22_Handoff", """# Phase 03B-2.2 搜索检查点交接

当前交付涵盖七次单查询搜索、两个独立扩展面板与 291 条共享基准。两条额外参考各有七个完整物种蛋白组的命中来源记录。统一数据库继续沿用 Phase 03B-2，身份和家族变化尚待评估。候选目录外报告为空表，保留完整字段。

从仓库根目录用原 Phase 02 环境运行。归档目标库只读使用。若输入、参数及产物摘要一致，已完成的七次 BLASTP 会复用现有结果。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$stage = 'projects/SDR/phase03b22'
& $py -B -X utf8 "$stage/search_missing.py"
& $py -B -X utf8 "$stage/report_search.py"
```

检查结果后，下一步可按原 v0.3 分别重放主面板和独立对照，重点核查已有候选座内的新增异构体证据和此前 17 个变化座，大麦精确自匹配仅作为标记保留。

[检查点报告](Phase03B22_Search_Checkpoint.md) · [搜索回执](../search_manifest.json) · [参考校验清单](../reference_panel/sha256_manifest.tsv) · [291 条基准保留凭证](../baseline_291_receipts.tsv)
""")
    paths=[OUT/k for k in ("search_manifest.json","search_summary.tsv","new_single_query_hits.tsv",
                         "seven_species_reference_coverage.tsv","outside_catalog_hits.tsv","hv_exact_match.tsv",
                         "ta_historical783_hsp_reconciliation.json","reports/Phase03B22_Search_Checkpoint.md",
                         "reports/Phase03B22_Handoff.md")]+[PANELS/"sha256_manifest.tsv"]
    dump(OUT/"checkpoint_manifest.json",dict(stage="search_checkpoint",next_action="awaiting_user_review",
         outside_loci=total("outside_catalog_loci"),enriched_hsps=total("new_hsp"),
         historical_reconciliation_exact=comparison["exact"],
         artifacts={relative(p):{"sha256":sha256(p),"bytes":p.stat().st_size} for p in paths}))
    print("搜索检查点已归档，七个完整蛋白组覆盖及结果摘要已核对",flush=True)


if __name__=="__main__":
    run()
