"""验证精确序列折叠后命中和归类的等价性。"""
from collections import Counter, defaultdict
from math import isclose
import shutil
import time

from stage import (B1, BT, COHORTS, HMM_TABLES, OUT, SDR, SNAPSHOT, classifier, classify, dump, emit, indexed,
                   read_json, read_species, relative, report, require, run_search, sha256, tsv, write_tsv)
from transcripts import Protein, deduplicate


BENCH = OUT / "benchmark"
GATE = BENCH / "production_decision.json"
TABLES = [(f"{h}.tsv", h) for h in HMM_TABLES] + [(f"{c}/blast.tsv", c) for c in COHORTS]


def sample_criteria(relations, groups):
    selection = defaultdict(set)
    for name, criteria in (("manual_review_queue", "representation_gap"), ("family_assignment_discordance", "family_conflict")):
        for r in tsv(BT/f"comparison/{name}.tsv"):
            if r["species"] == "Aet" and (criteria == "family_conflict" or r["priority"] == "high"):
                selection[r["gene_id"]].add(criteria)
    for row in tsv(B1/"results/Aet/isoform_evidence.tsv"):
        if row["boundary_bits_gap"] != "NA" and float(row["boundary_bits_gap"]) <= 12:
            selection[row["gene_id"]].add("competitive_blast_boundary")
    cross_duplicates = sorted({tuple(sorted({relations[p]["gene_id"] for p in pids})) for pids in groups.values()
                               if len(pids)>1 and len({relations[p]["gene_id"] for p in pids})>1})
    for genes in cross_duplicates[:24]:
        for gid in genes:
            selection[gid].add("cross_locus_identical")
    for cohort in COHORTS:
        borderline = [r for r in tsv(B1/"runs/Aet"/cohort/"blast.tsv") if 0.0008 <= float(r["evalue"]) <= 0.001]
        for r in sorted(borderline, key=lambda x:(-float(x["evalue"]),x["protein_id"]))[:20]:
            selection[relations[r["protein_id"]]["gene_id"]].add("historical_blast_reporting_boundary")
    emit(BENCH/"aet_panel_selection.tsv", [dict(gene_id=g, selection_reasons=";".join(sorted(reasons)))
                                          for g,reasons in sorted(selection.items())])
    return selection


def mapping(sid, proteins, relations, groups):
    directory = BENCH/"runs"/sid
    directory.mkdir(parents=True, exist_ok=True)
    fieldlists = ("sequence_id protein_id", "sequence_id protein_id transcript_id", "sequence_id protein_id transcript_id gene_id")
    by_id = dict(genes=[], transcripts=[], proteins=[])
    unique = {f"sha256_{key}": proteins[pids[0]] for key,pids in groups.items()}
    with (BENCH/"unique_proteins.fasta").open("a", encoding="ascii", newline="\n") as handle:
        for uid, seq in unique.items():
            handle.write(f">{sid}|{uid}\n{seq}\n")
    aliases = {}
    for key, pids in groups.items():
        uid = f"sha256_{key}"
        aliases[uid] = pids
        for pid in pids:
            r = relations[pid]
            by_id["proteins"].append(dict(species=sid, sequence_id=f"{sid}|{uid}", protein_id=pid))
            by_id["transcripts"].append(by_id["proteins"][-1] | dict(transcript_id=r["transcript_id"]))
            by_id["genes"].append(by_id["transcripts"][-1] | dict(gene_id=r["gene_id"]))
    require(set(p for pids in aliases.values() for p in pids) == proteins.keys(), f"{sid} 精确去重不能恢复全部 ID")
    require(all(unique[uid] == proteins[p] for uid,pids in aliases.items() for p in pids), f"{sid} 非完全等同序列")
    return unique, aliases, dict(zip(by_id, [(fields, by_id[name]) for name, fields in zip(by_id, fieldlists)]))


def expand(source, dest, aliases):
    dest.mkdir(parents=True, exist_ok=True)
    for name, _ in TABLES:
        rows = list(tsv(source/name))
        fields = list(rows[0]) if rows else (source/name).read_text(encoding="utf-8-sig").splitlines()[0].split("\t")
        write_tsv(dest/name, fields, (r|{"protein_id":pid} for r in rows for pid in aliases[r["protein_id"]]))
    receipt = read_json(source/"search_status.json")
    dump(dest/"search_status.json", receipt | dict(expanded_to_protein_ids=sum(map(len,aliases.values())),
         source_unique_search=relative(source/"search_status.json")))


def partition_hits(rows, blast):
    sample = defaultdict(list)
    for row in rows:
        fields = ("protein_id","query_id","qstart","qend","sstart","send","length","qlen","slen") if blast else (
                  "protein_id","model","protein_from","protein_to","hmm_from","hmm_to","env_from","env_to")
        sample[tuple(row[k] for k in fields)].append(row)
    return sample


def compare_hits(sid, label, aa, bb, blast):
    difference = []
    counts = Counter()
    scores = ("bitscore","pident") if blast else ("sequence_bits","domain_bits","hmm_coverage")
    statistics = ("evalue",) if blast else ("sequence_evalue","domain_evalue","conditional_domain_evalue")
    for key in sorted(aa.keys() | bb.keys()):
        sort_key = lambda r: tuple(float(r[k]) for k in (*scores,*statistics)) + (r["passed"],)
        a = sorted(aa.get(key, []), key=sort_key)
        b = sorted(bb.get(key, []), key=sort_key)
        counts["a_hits"] += len(a)
        counts["b_hits"] += len(b)
        if len(a) != len(b):
            counts["missing_hits"] += max(0,len(a)-len(b))
            counts["new_hits"] += max(0,len(b)-len(a))
            difference.append(dict(species=sid, module=label, protein_id=key[0], reference=key[1],
                 coordinates=":".join(key[2:]), difference="hit_coordinate_or_multiplicity", a=str(len(a)), b=str(len(b))))
        for x,y in zip(a,b):
            counts["aligned_hits"] += 1
            for field in (*scores,*statistics,"passed"):
                equal = x[field] == y[field] if field == "passed" else isclose(float(x[field]),float(y[field]),rel_tol=1e-9)
                if not equal:
                    group = "evalue_different" if field in statistics else "score_or_threshold_different"
                    counts[group] += 1
                    difference.append(dict(species=sid,module=label,protein_id=key[0],reference=key[1],
                         coordinates=":".join(key[2:]),difference=field,a=x[field],b=y[field]))
    return counts, difference


def work_folder(mode):
    work = BENCH/"work"/mode
    shutil.copytree(OUT/"config", work/"config", dirs_exist_ok=True)
    panel = work.parent/"phase02c/benchmark/hard_negative_panel.tsv"
    panel.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(SDR/"phase02c/benchmark/hard_negative_panel.tsv", panel)
    return work


def compare_classifications(sid, a_dir, b_dir, protein_ids, relations, rescues):
    row_list = []
    conflicts = []
    a_genes, b_genes = (indexed(tsv(p/"final_classification.tsv"), "gene_id") for p in (a_dir,b_dir))
    a_iso, b_iso = (indexed(tsv(p/"isoform_evidence.tsv"), "protein_id") for p in (a_dir,b_dir))
    for pid in sorted(a_iso.keys() | b_iso.keys()):
        x,y = a_iso.get(pid,{}), b_iso.get(pid,{})
        for field in ("direct_candidate","identity_status","family_call","family_confidence","far_architecture",
                      "competing_pfam","best_sdr_query_id","best_v03_negative_query_id","best_supplemental_negative_query_id",
                      "supplemental_negative_dominant","supplemental_negative_clear_review"):
            # 无直接命中、无候选座的蛋白无分类记录。等价语义对应空值与 not_candidate。
            defaults = {"direct_candidate":"False","identity_status":"not_candidate","far_architecture":"False",
                        "supplemental_negative_dominant":"False","supplemental_negative_clear_review":"False",
                        "family_confidence":"not_admitted"}
            left,right = (r.get(field,defaults.get(field,"NA")) for r in (x,y))
            if left != right:
                conflicts.append(dict(species=sid,module="v03_isoform",protein_id=pid,reference="",
                                      coordinates=relations[pid]["gene_id"],difference=field,a=left,b=right))
    for gene in sorted(a_genes.keys() | b_genes.keys()):
        a,b = a_genes.get(gene,{}), b_genes.get(gene,{})
        values = {f"{side}_{key}":r.get(key,"NA") for side,r in (("a",a),("b",b))
                  for key in ("identity_status","family_call","family_confidence","conflicting_assignment",
                              "representative_protein","hit_isoforms","admitted_isoforms")}
        row_list.append(dict(species=sid,gene_id=gene,**values,
                             candidate_agreement=bool(a)==bool(b),
                             classification_agreement=all(values["a_"+k]==values["b_"+k] for k in
                               ("identity_status","family_call","family_confidence","conflicting_assignment")),
                             historical_rescue_locus=gene in rescues))
    require(a_iso.keys() <= protein_ids and b_iso.keys() <= protein_ids, "恢复结果含非原始目标 ID")
    return row_list, conflicts, a_iso, b_iso


def main():
    require(SNAPSHOT.is_file(), "运行前先冻结执行环境")
    BENCH.mkdir(exist_ok=True)
    (BENCH/"unique_proteins.fasta").write_bytes(b"")
    all_maps = defaultdict(list)
    comparisons, deviations, summaries, modules, rescue_rows = [], [], [], [], []
    results = {mode:work_folder(mode) for mode in ("a","b")}
    for sid in ("Hv","Aet"):
        proteins, relations, qc = read_species(sid)
        groups = deduplicate({p:Protein(s.encode(),set(),set()) for p,s in proteins.items()})
        if sid == "Aet":
            selected = sample_criteria(relations,groups)
            proteins = {p:s for p,s in proteins.items() if relations[p]["gene_id"] in selected}
            relations = {p:relations[p] for p in proteins}
            groups = {k:[p for p in ids if p in proteins] for k,ids in groups.items() if any(p in proteins for p in ids)}
            qc = dict(species=sid, official_isoforms=len(proteins), protein_coding_loci=len(selected), target_scope="targeted_panel")
        unique, aliases, maps = mapping(sid,proteins,relations,groups)
        for kind, (fields, rows) in maps.items():
            all_maps[kind].extend(rows)
        raw_b = BENCH/"runs"/sid/"unique"
        b_receipt = run_search(unique,raw_b,"exact_dedup_native_space")
        b_root = BENCH/"runs"/"expanded"
        expanded = b_root/sid
        expand(raw_b,expanded,aliases)
        if sid == "Hv":
            a_root = B1/"runs"
            a_receipt = read_json(a_root/sid/"search_status.json")
            a_dir = B1/"results"/sid
            coords = classifier.coord_audit(sid,relations)
        else:
            a_root = BENCH/"runs"/"all"
            a_receipt = run_search(proteins,a_root/sid,"panel_all_isoforms")
            coords = classifier.coord_audit(sid,relations)
            a_dir = classify(sid,results["a"],a_root,proteins,relations,qc,coords)
        b_dir = classify(sid,results["b"],b_root,proteins,relations,qc,coords)
        panel_diffs = []
        for filename, label in TABLES:
            aa = partition_hits(tsv(a_root/sid/filename), label in COHORTS)
            bb = partition_hits(tsv(expanded/filename), label in COHORTS)
            counts, difference = compare_hits(sid,label,aa,bb,label in COHORTS)
            panel_diffs.extend(difference)
            modules.append(dict(species=sid,module=label,**{k:counts[k] for k in ("a_hits","b_hits","aligned_hits",
                        "missing_hits","new_hits","evalue_different","score_or_threshold_different")}, equivalent=not difference))
        expected_rescues = {r["gene_id"]:r["admitted_alternative_proteins"].split(";")
                            for r in tsv(BT/"comparison/manual_review_queue.tsv") if r["species"]==sid and r["priority"]=="high"}
        loci, identity_diffs, iso_a, iso_b = compare_classifications(sid,a_dir,b_dir,proteins.keys(),relations,expected_rescues)
        rescue_concordant = 0
        for gene,pids in sorted(expected_rescues.items()):
            approved = {"high_confidence","probable"}
            a_ok = {p for p in pids if iso_a.get(p,{}).get("identity_status") in approved}
            b_ok = {p for p in pids if iso_b.get(p,{}).get("identity_status") in approved}
            rescue_concordant += bool(a_ok) and a_ok == b_ok
            rescue_rows.append(dict(species=sid,gene_id=gene,archived_ids=";".join(pids),matched_a=";".join(sorted(a_ok)),
                                    matched_b=";".join(sorted(b_ok)), all_original_retained=a_ok==b_ok==set(pids)))
        comparisons.extend(loci)
        deviations.extend(panel_diffs+identity_diffs)
        all_ok = not (panel_diffs or identity_diffs or any(not r["classification_agreement"] for r in loci))
        summaries.append(dict(species=sid, scope="full_proteome" if sid=="Hv" else "targeted_panel",
                              a_targets=len(proteins),b_targets=len(unique),targets_saved=len(proteins)-len(unique),
                              id_recovered=sum(map(len,aliases.values())), original_genes=len({r["gene_id"] for r in relations.values()}),
                              a_seconds=a_receipt["elapsed_seconds"],a_time_scope="historical" if sid=="Hv" else "this_run",
                              b_seconds=b_receipt["elapsed_seconds"],blast_db_stat_correction="native",hmm_z_domz="native",
                              raw_differences=len(panel_diffs),isoform_differences=len(identity_diffs),
                              candidate_set_differences=sum(not r["candidate_agreement"] for r in loci),
                              locus_classification_differences=sum(not r["classification_agreement"] for r in loci),
                              archived_rescue_loci=len(expected_rescues),rescue_loci_concordant=rescue_concordant,
                              equivalent=all_ok))
        print(f"{sid} 去重试验 {len(proteins):,} → {len(unique):,}，命中差异 {len(panel_diffs):,}",flush=True)
    suffix = {"proteins":"protein","transcripts":"transcript","genes":"gene"}
    for kind, rows in all_maps.items():
        emit(BENCH/f"sequence_to_{suffix[kind]}_mapping.tsv",rows)
    emit(BENCH/"dedup_equivalence_summary.tsv",summaries)
    emit(BENCH/"dedup_module_comparison.tsv",modules)
    emit(BENCH/"dedup_search_discrepancies.tsv",deviations,["species","module","protein_id","reference","coordinates","difference","a","b"])
    emit(BENCH/"dedup_gene_classification_comparison.tsv",comparisons)
    emit(BENCH/"dedup_rescue_comparison.tsv",rescue_rows)
    passed = all(r["equivalent"] for r in summaries)
    # 仅在原生报告空间实测，所有不一致模块继续用完整输入。完整输入也保留为保守基线。
    dump(GATE,dict(dedup_equivalence_status="PASSED_IN_TESTED_SCOPE" if passed else "FAILED_NATIVE_SEARCH_SPACE",
                   production_mode="all_official_isoforms", production_dedup_modules=[],
                   reason="preserve_full_proteome_native_reporting", evidence=relative(BENCH/"dedup_module_comparison.tsv")))
    body = "\n".join(f"| {r['species']} | {r['scope']} | {r['a_targets']} | {r['b_targets']} | {r['raw_differences']} | "
                     f"{r['candidate_set_differences']} | {r['locus_classification_differences']} | "
                     f"{r['archived_rescue_loci']} / {r['rescue_loci_concordant']} | {r['a_seconds']} / {r['b_seconds']} |"
                     for r in summaries)
    report("Dedup_Equivalence_Report", f"""# 精确蛋白去重等价性

| 物种 | 范围 | 原目标 | 去重目标 | 命中差异记录 | 候选集合差异 | 基因座判定差异 | 历史救援座／试验接纳一致 | A/B 秒 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
{body}

大麦 A 复用历史完整蛋白组。粗山羊草 A 和 B 对同一专项面板实测，包括历史救援、家族冲突、跨座完全相同蛋白和报告阈值附近案例。目标蛋白按官方 FASTA 的大写序列计算 SHA-256，保留 X 和所有星号。每组恢复所有原始蛋白、转录本及基因座。BLAST 的查询方向仍是参考蛋白查询目标库。查询队列完全相同。BLAST 的 `-max_target_seqs` 随目标总数设置，当前命令保留 BLAST 数据库原生搜索空间及 HMMER 原生 Z/domZ。

比较逐个 HSP、结构域坐标、分数、E-value、阈值及定位到原蛋白的命中数，同时比较最佳参考、FAR 架构、家族及竞争证据、接纳状态和救援。浮点相对容差为 1e-9。逐 HSP 差异可能混合报告空间、同分排序和搜索启发式的影响。单独修改数据库长度或 Z 无法直接证明全部原始报告等价，本轮未采用未经验证的补偿模式。大麦 A 耗时为历史记录。

正式筛查使用原始全异构体。模块级统计列出哪些证据层在这两次试验中保持一致，未将部分通过的结果推广到其它物种。

[逐模块结果](../benchmark/dedup_module_comparison.tsv) · [逐条差异](../benchmark/dedup_search_discrepancies.tsv) · [逐座比较](../benchmark/dedup_gene_classification_comparison.tsv) · [搜索决定](../benchmark/production_decision.json)
""")


if __name__ == "__main__":
    main()
