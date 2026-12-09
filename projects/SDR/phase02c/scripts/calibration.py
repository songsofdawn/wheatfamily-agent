"""比较原家族模型、候选重建模型与 Pfam 的有据阈值。"""
from collections import Counter, defaultdict
import io
from statistics import median

from pyhmmer.easel import Alphabet, MSAFile
from pyhmmer.plan7 import Background, Builder, Pipeline

from common_c import B, OUT, ROOT, SDR, present, read_tsv, report, save, sha256
from families.build_reference_catalog import write_fasta
from families.inputs import fasta
from families.run_hmm_search import digital, load_models
from phase02b_models import EXCLUDE_TARGETS, align, choose_seeds, training_rows
from screen import CFG, RULES, auxiliary, pfam, reference


FOCUS = {"SDR108E","SDR110C","SDR65C","SDR7C","SDR1E","SDR50E","SDR12C","SDR93E"}


def score(model, records, sequences):
    targets = digital({r["reference_id"]:sequences[r["reference_id"]] for r in records})
    pipeline = Pipeline(model.alphabet,F1=1,F2=1,F3=1,T=0,domT=0)
    hits = pipeline.search_hmm(model,targets)
    return {h.name:(h.score,h.best_domain.score) for h in hits.reported if h.best_domain.reported}


def pass_metrics(name, family, origin, policy, cuts, own, other, hard, scores):
    def passing(group):
        return len({r["cluster"] for r in group if cuts and all(
            value >= bound for value,bound in zip(scores.get(r["reference_id"],(-float("inf"),)*2),cuts,strict=True))})
    all_counts = [len({r["cluster"] for r in group}) for group in (own,other,hard)]
    counts = [passing(group) if cuts else "NA" for group in (own,other,hard)]
    return dict(model=name,family=family,origin=origin,policy=policy,sequence_bits=cuts[0] if cuts else "NA",
                domain_bits=cuts[1] if cuts else "NA",target_detected_clusters=counts[0],target_clusters=all_counts[0],
                other_SDR_admitted_clusters=counts[1],other_SDR_clusters=all_counts[1],
                hard_negative_admitted_clusters=counts[2],hard_negative_clusters=all_counts[2],
                availability="available" if cuts else "not_defined")


def alignment_observations(path):
    alignment = list(dict(fasta(path)).values())
    if not alignment:
        return {}
    columns = list(zip(*alignment,strict=True))
    occupancy = [sum(c != "-" for c in col)/len(alignment) for col in columns]
    occupied = [col for col,fraction in zip(columns,occupancy,strict=True) if fraction >= .80]
    conserved = sum(max(Counter(c for c in col if c != "-").values()) /
                    sum(c != "-" for c in col) >= .90 for col in occupied)
    import re
    motifs = [sum(bool(re.search(p,s.replace("-",""))) for s in alignment) for p in ("TG...G.G","Y...K")]
    return dict(alignment_columns=len(columns),occupancy_80_columns=len(occupied),conserved_90_columns=conserved,
                cofactor_pattern_seeds=motifs[0],catalytic_pattern_seeds=motifs[1])


def groups(row, cal, hard):
    own = [r for r in cal if r["family"] == row["family"]]
    other = [r for r in cal if r["family"] != row["family"]]
    absent = [r for r in hard if r["cluster"] not in {a["cluster"] for a in own + other}]
    return own,other,absent


def review(model, row, origin, own, other, hard, sequences, threshold_rows, scores_rows):
    scores = score(model,own+other+hard,sequences)
    name, family = model.name, row["family"]
    def limits(records,reducer):
        return [reducer(scores.get(r["reference_id"],(0,0))[i] for r in records) for i in (0,1)] if records else None
    low, high, high_negative = limits(own,min), limits(other+hard,max), limits(hard,max)
    gaps = [a-b for a,b in zip(low,high,strict=True)] if low and high else None
    possible = bool(gaps and min(gaps) >= RULES["min_calibration_gap_bits"])
    custom = [(a+b)/2 for a,b in zip(low,high,strict=True)] if possible else None
    sufficient = len({r["cluster"] for r in own}) >= CFG["calibration_min_target_clusters"]
    current = ((float(row["sequence_cutoff"]),float(row["domain_cutoff"]))
               if origin == "Phase02B" and present(row.get("sequence_cutoff")) else None)
    choices = {"gathering":model.cutoffs.gathering,"trusted":model.cutoffs.trusted,
               "Phase02B_custom":current,"separating_midpoint":custom}
    if low and high:
        choices |= {"target_floor":low,"above_non_target_max":[b+0.01 for b in high]}
    for policy,cuts in choices.items():
        threshold_rows.append(pass_metrics(name,family,origin,policy,cuts,own,other,hard,scores))
    roles = [(r,"target") for r in own]+[(r,"other_SDR") for r in other]+[(r,"hard_negative") for r in hard]
    for r,role in roles:
        a,b = scores.get(r["reference_id"],("NA","NA"))
        scores_rows.append(dict(family=family,model=name,origin=origin,reference_id=r["reference_id"],
                                expected_family=r["family"],cluster=r["cluster"],role=role,sequence_bits=a,domain_bits=b))
    mixed = {r["cluster"] for r in own} & {r["cluster"] for r in other}
    strongest = max(other,key=lambda r:scores.get(r["reference_id"],(0,0))[0],default={})
    weakest = min(own,key=lambda r:scores.get(r["reference_id"],(0,0))[0],default={})
    return dict(calibration_target_clusters=len({r["cluster"] for r in own}),
                calibration_other_clusters=len({r["cluster"] for r in other}),
                calibration_negative_clusters=len({r["cluster"] for r in hard}),
                weakest_target=weakest.get("reference_id"), strongest_other=strongest.get("reference_id"),
                strongest_other_family=strongest.get("family"), shared_label_clusters=len(mixed),
                positive_floor_sequence=low[0] if low else "NA",positive_floor_domain=low[1] if low else "NA",
                non_target_ceiling_sequence=high[0] if high else "NA",non_target_ceiling_domain=high[1] if high else "NA",
                hard_negative_ceiling_sequence=high_negative[0] if high_negative else "NA",
                hard_negative_ceiling_domain=high_negative[1] if high_negative else "NA",
                gap_sequence=gaps[0] if gaps else "NA",gap_domain=gaps[1] if gaps else "NA",
                phase02c_status="calibration_missing_or_small" if not sufficient else
                "family_labels_conflict" if mixed else "separated_in_development" if possible else "holdout_score_overlap")


def rebuild(family, rows, sequences, directory):
    pool = [r for r in rows if r["family"] == family]
    if not pool:
        return None
    center = median(int(r["length"]) for r in pool)
    core = [r for r in pool if .75*center <= int(r["length"]) <= 1.25*center and
            not set(sequences[r["reference_id"]])-set("ACDEFGHIKLMNPQRSTVWY")]
    seeds = choose_seeds(core,RULES["max_seeds"])
    if len(seeds) < 4 or len({r["species"] for r in seeds}) < 2:
        return None
    target = directory / (family + ".fa")
    aligned = directory / (family + ".afa")
    hmm = directory / (family + ".hmm")
    write_fasta(target,[(r["reference_id"],sequences[r["reference_id"]]) for r in seeds])
    align(ROOT,directory,target,aligned)
    alphabet = Alphabet.amino()
    with MSAFile(io.BytesIO(aligned.read_bytes()),digital=True,alphabet=alphabet) as h:
        msa = h.read()
    msa.name = family + "_C"
    model, _, _ = Builder(alphabet,seed=42).build_msa(msa,Background(alphabet))
    with hmm.open("wb") as handle:
        model.write(handle)
    archived, = load_models([hmm])
    return archived,aligned,hmm,seeds,len(core),center


def main():
    directory = OUT / "runs/calibration"
    directory.mkdir(exist_ok=True)
    records, sequences = reference()
    # 既有、独立于 HMM 种子的历史留出组；旧开发负例不来自当期评分面板。
    cal = [r for r in records if r["reference_id"] in sequences and r["partition"] == "calibration"
           and r["species"] not in EXCLUDE_TARGETS and r["label"] != "negative"]
    published_panel = {r["panel_id"] for r in read_tsv(OUT / "runs/panel_source_records.tsv")}
    hard = [r for r in records if r["reference_id"] in sequences and r["label"] == "negative"
            and r["partition"] in {"training","development"} and r["reference_id"] not in published_panel]
    training = [r for r in training_rows(records,sequences) if r["label"] != "negative" and int(r["length"])>=90]
    seeds = read_tsv(B / "runs/models/training_seeds.tsv")
    seed_rows, calibration_rows, thresholds, scores = [], [], [], []
    for row in read_tsv(B / "reference/hmm_family_coverage.tsv"):
        family, name = row["family"],row["model"]
        own, other, negative = groups(row,cal,hard)
        result = dict(family=family,model=name,origin="Phase02B",previous_status=row["status"],
                      historical_rows=row["historical_rows"],recovered_rows=row["recovered_rows"],
                      training_rows=row["training_rows"],seed_clusters=row["seed_clusters"],model_sha256=row["model_sha256"],
                      focus=family in FOCUS)
        calibration_rows.append(result)
        if name == "NA":
            result["phase02c_status"] = "insufficient_seeds"
            continue
        if {r["cluster"] for r in seeds if r["model"] == name} & {r["cluster"] for r in own+other+negative}:
            raise ValueError(f"{name} 种子与留出组相交")
        model, = load_models([B / f"runs/models/{name}.hmm"])
        result.update(alignment_observations(B / f"runs/models/{name}.afa"))
        result.update(review(model,row,"Phase02B",own,other,negative,sequences,thresholds,scores))
        if family not in FOCUS:
            continue
        rebuilt = rebuild(family,training,sequences,directory)
        if not rebuilt:
            continue
        fresh,aligned,hmm,new_seeds,core,center = rebuilt
        result = result | dict(model=fresh.name,origin="Phase02C_exploratory",training_rows=core,
                               seed_clusters=len(new_seeds),model_sha256=sha256(hmm),seed_length_median=center)
        result.update(alignment_observations(aligned))
        result.update(review(fresh,row,"Phase02C_exploratory",own,other,negative,sequences,thresholds,scores))
        calibration_rows.append(result)
        seed_rows.extend(dict(model=fresh.name,reference_id=r["reference_id"],cluster=r["cluster"],species=r["species"])
                         for r in new_seeds)
    # Pfam GA/TC 可比较已知域的检出和开发阴性纳入；宽域并无命名家族真值。
    for model in [*load_models(ROOT / row["path"] for row in pfam().values()),*auxiliary()]:
        observed = score(model,cal+hard,sequences)
        for policy,cuts in (("gathering",model.cutoffs.gathering),("trusted",model.cutoffs.trusted)):
            thresholds.append(pass_metrics(model.accession,"NA","Pfam",policy,cuts,cal,[],hard,observed))
    fields = list(dict.fromkeys(k for r in calibration_rows for k in r))
    save("benchmark/hmm_family_calibration.tsv",fields,calibration_rows)
    save("benchmark/hmm_threshold_comparison.tsv",list(thresholds[0]),thresholds)
    save("runs/hmm_calibration_scores.tsv",list(scores[0]),scores)
    save("runs/calibration/new_seeds.tsv","model reference_id cluster species",seed_rows)
    # 独立阴性仅用于定阈完成后的诊断。此结果不反馈给 review() 或模型筛选。
    strict_negatives = [r for r in read_tsv(OUT / "benchmark/hard_negative_panel.tsv")
                        if r["partition"] == "strict_observed_holdout"]
    observed = [{**r,"reference_id":r["panel_id"]} for r in strict_negatives]
    independent_seq = dict(fasta(OUT / "runs/panel_sequences.fasta"))
    diagnostic = []
    for row in calibration_rows:
        if row["model"] == "NA":
            continue
        folder = directory if row["origin"]=="Phase02C_exploratory" else B / "runs/models"
        filename = row["family"] + ".hmm" if folder == directory else row["model"] + ".hmm"
        model, = load_models([folder / filename])
        scores_panel = score(model,observed,independent_seq)
        for r in observed:
            a,b = scores_panel.get(r["reference_id"],("NA","NA"))
            diagnostic.append(dict(model=row["model"],family=row["family"],panel_id=r["panel_id"],
                                   sequence_bits=a,domain_bits=b,role="postcalibration_strict_negative"))
    save("benchmark/hmm_strict_negative_scores.tsv",list(diagnostic[0]),diagnostic)
    table = "\n".join(f"| {r['family']} | {r['model']} | {r['seed_clusters']} | {r.get('calibration_target_clusters','NA')} | "
                      f"{r.get('gap_sequence','NA')} / {r.get('gap_domain','NA')} | {r['phase02c_status']} |"
                      for r in calibration_rows if r["focus"])
    count = Counter(r["phase02c_status"] for r in calibration_rows if r["origin"] == "Phase02B")
    separated = ", ".join(r["family"] for r in calibration_rows if r["origin"] == "Phase02B"
                          and r["phase02c_status"]=="separated_in_development")
    report("HMM_Calibration_Report.md",f"""
# Phase 02C 家族 HMM 校准

旧 49 家族按实际参考分区重算。已有模型的校准状态汇总为 {dict(count)}。使用按旧参考簇划出的非 At/Os 留出组和 {len(hard)} 条旧开发阴性。新实验验证面板没有参与定阈。家族负类同时包含其他 SDR 和有身份依据的非 SDR 蛋白。每簇任意一个异构记录通过即计为命中。缺失报告得分只在阈值边界计算中按 0 处理，原始得分表保留 NA。

超过最少留出簇门槛并有开发间隔的家族为 {separated}。定阈后另保存全部模型对 {len(observed)} 个严格独立阴性簇的得分，便于核对宽域竞争证据。新模型按重新打开的归档 HMM 评分，避免文本模型序列化的微小数值差。

| 重点家族 | 模型 | 种子簇 | 目标留出簇 | 最低目标减最高非目标 bits（整序列/域） | 判定 |
|---|---|---:|---:|---|---|
{table}

重建种子取训练簇，每簇一次，按物种轮取。质量筛查剔除非标准残基及偏离家族长度中位数 ±25% 的种子。MAFFT `--auto --thread 1`，PyHMMER Builder 随机种子 42。输出记录 ≥80% 非缺口列、在这些列中 ≥90% 一致的列数，以及序列上两类常见基序出现次数。基序仅作为质量观察。共享目标与异家族标签的簇视为参考分类冲突。重叠家族可依据最低目标和最高异家族记录细查分支；当前数据未验证亚家族阈值。

原 Pfam GA 和 TC 按模型自带值比较。自建模型无官方 GA/TC，表中作不可用。阈值表保留原自定义、两侧端点及具有 ≥5 bits 间隔时的中点。广义 Pfam 部分展示 SDR 留出参考检出率，家族层面不适用。重建模型用于比较，当前规程继续用原已启用模型，待新实验对照和近邻差异复评后再决定替换。

[模型审计](../benchmark/hmm_family_calibration.tsv) · [阈值对照](../benchmark/hmm_threshold_comparison.tsv) · [逐条分数](../runs/hmm_calibration_scores.tsv) · [严格阴性得分](../benchmark/hmm_strict_negative_scores.tsv) · [新种子](../runs/calibration/new_seeds.tsv)
""")


if __name__ == "__main__":
    main()
