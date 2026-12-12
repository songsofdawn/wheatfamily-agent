"""复核论文核心数字、校正范围、引用和交付文件完整性。"""
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from math import isclose
from pathlib import Path
from statistics import median

from assemble_indexes import BASE, HERE, ROOT, SDR, fingerprint, rows, sha, table

D = "phase05d/final_analysis/"
C = "phase05c/full_analysis/"
B = "phase05b/expansion/"
FAMILIES = ("SDR114C", "SDR117E", "SDR119C", "SDR368C")


def stage(path):
    return rows(SDR + path)


def one(records, **conditions):
    match, = [r for r in records if all(r[k] == v for k, v in conditions.items())]
    return match


def counts(record, fields):
    return tuple(int(record[field]) for field in fields.split())


def run_git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, encoding="utf-8").strip()


def check_fingerprint(path, expected):
    if int(expected["bytes"]) == path.stat().st_size and expected["sha256"] == sha(path):
        return
    assert expected["lf_sha256"] != "NA" and expected["lf_sha256"] == fingerprint(path)["lf_sha256"], path


def audit_cohorts(text):
    strict = stage("phase03b2/datasets/strict_comparison_set.tsv")
    provisional = stage("phase05b/sensitivity/cohort_membership.tsv")
    keys = {r["stable_locus_key"] for r in strict}
    assert len(keys) == len(strict) == 316 and len(provisional) == 393
    assert keys < {r["stable_locus_key"] for r in provisional}
    coding = stage(B + "species_family_summary.tsv")
    totals = Counter(r["SDR_family"] for r in strict)
    assert tuple(totals[f] for f in FAMILIES) == (111, 142, 45, 18)
    matrix = Counter((r["species_id"], r["SDR_family"]) for r in strict)
    for species in ("Ta", "Td", "Tdic", "Tu", "Aet", "Hv", "Sc"):
        family_counts = tuple(matrix[species, f] for f in FAMILIES)
        denominators = set()
        for f in FAMILIES:
            r = one(coding, species_id=species, family=f)
            assert int(r["frozen_loci"]) == matrix[species, f]
            denominators.add(int(r["coding_denominator"]))
        coding_count, = denominators
        line, = [l for l in text.splitlines() if l.startswith("| *") and f"({species})," in l]
        content = line.split("|")[2:-1]
        assert tuple(int(s.strip().replace(",", "")) for s in content) == (
            *family_counts, sum(family_counts), coding_count)
    assert sum(int(r["unplaced_n"]) for r in coding if r["species_id"] == "ALL") == 10
    assert len(stage(B + "isoform_features.tsv")) == 784
    assert counts(one(coding, species_id="ALL", family="SDR117E"), "far_n unplaced_n") == (142, 8)
    columns = stage(B + "family_distribution.tsv")
    for family, species, chrom, number, coding_loci in [
        ("SDR114C", "Ta", "2A", 9, 5789), ("SDR114C", "Ta", "2B", 9, 6098),
        ("SDR114C", "Tu", "2", 9, 6464), ("SDR117E", "Sc", "4R", 6, 4837),
        ("SDR368C", "Sc", "5R", 3, 5155),
    ]:
        row = one(columns, family=family, species_id=species, group_type="chromosome", group_id=chrom)
        assert counts(row, "strict_loci_in_group coding_loci") == (number, coding_loci)
    tree = stage("phase03c/scenario_summary.tsv")
    assert [
        counts(one(tree, family=f, scenario="strict"), "joint_supported internal_splits")
        for f in FAMILIES
    ] == [(67, 111), (99, 142), (26, 45), (6, 18)]
    contrasts = stage("phase05b/tree_sensitivity/tree_comparison.tsv")
    full = [one(contrasts, family=f, contrast="matched_full_replacement") for f in FAMILIES[:3]]
    assert sum(int(r["replaced_tips"]) for r in full) == 56
    assert [(round(float(r["RF_normalized"]), 3), *counts(r, "left_joint_high_both_high left_joint_high"))
            for r in full] == [(0.225, 58, 68), (0.120, 90, 99), (0.378, 15, 26)]
    return "316/393 个队列、七套表 1 分母、784 个转录本、染色体与树敏感性"


def audit_evolution(text):
    registry = stage(C + "duplication_pair_registry.tsv")
    assert len(registry) == len({r["pair_key"] for r in registry}) == 125
    assert Counter(r["relationship"].split("_")[0] for r in registry) == {
        "tandem": 40, "proximal": 83, "segmental": 2}
    assert len({r[f"stable_locus_{end}"] for r in registry for end in ("a", "b")}) == 121
    passed = [r for r in registry if r["formal_rate_qc"] == "True"]
    qualified_local = [r for r in passed if r["relationship"].startswith(("tandem", "proximal"))]
    clusters = stage(C + "duplication_cluster_summary.tsv")
    assert (len(passed), len(qualified_local), len({r["cluster_id"] for r in qualified_local}),
            len(clusters), sum(int(r["rate_pairs"]) > 0 for r in clusters)) == (56, 54, 31, 44, 31)
    assert sum(int(r["rate_pairs"]) for r in clusters) == 54
    assert all(0.01 <= float(r["dS"]) < 2 for r in passed)
    covered = stage(C + "rate_coverage_summary.tsv")
    all_priority = one(covered, analysis_batch="A_priority", family="all")
    assert counts(all_priority, "model_QC main_alignment formal_qualified initial_candidate_groups "
                                "formal_qualified_groups comparable_CDS_equal low_dS") == (
        394, 336, 288, 26, 19, 12, 38)
    support = stage(C + "family_rate_summary.tsv")
    measured = [l for l in text.splitlines() if re.match(r"^\| SDR\d+\w \| \d+/\d+ \|", l)]
    assert len(measured) == 4
    for f, line in zip(FAMILIES, measured, strict=True):
        family, fraction, group, dn, ds, omega, interval = [s.strip() for s in line.split("|")[1:-1]]
        assert family == f
        rr = one(covered, analysis_batch="A_priority", family=f)
        assert fraction == f'{rr["formal_qualified"]}/{rr["model_QC"]}'
        for metric, displayed in [("dN", dn), ("dS", ds), ("Ka_Ks", omega)]:
            r = one(support, family=f, metric=metric, unit="group_median")
            assert r["n"] == group and f'{float(r["median"]):.4f}' == displayed
        expected = f'{float(r["ci025"]):.4f}–{float(r["ci975"]):.4f}' if r["ci025"] != "NA" else "Not estimated"
        assert interval == expected
    duplicates = one(covered, analysis_batch="B", family="all")
    assert counts(duplicates, "estimate_run formal_qualified") == (117, 56)
    filters = [int(r["rates"]) for r in stage(C + "rate_filter_sensitivity.tsv")
               if r["analysis_batch"] == "A_priority" and r["family"] == "all"]
    assert (min(filters), max(filters)) == (277, 330)
    version = stage(C + "version_sensitivity_summary.tsv")
    assert [int(one(version, cohort="strict", version=v, history_relationship_group="A")["formal_pairs"])
            for v in ("04A", "04D")] == [355, 353]
    slot = one(stage(C + "copy_retention_summary.tsv"), family="all", target_species="all")
    assert counts(slot, "raw_source_rows evidence_units comparable_detected_slots strict_detected "
                        "provisional_only_detected searched_no_detection_unconfirmed_slot confident_absence") == (
        3939, 2946, 179, 143, 36, 261, 0)
    cooccur = stage(C + "homoeolog_cooccurrence.tsv")
    assert [int(one(cooccur, species=s, cohort=c)["with_all_target_lineages"])
            for s in ("Ta", "Td", "Tdic") for c in ("strict", "provisional")] == [12, 15, 7, 12, 5, 15]
    history = stage("phase04d/01_methods/relationships_before_after.tsv")
    candidates = [sum(int(r["count"]) for r in history if r["run"] == run
                      and r["cohort"] == cohort and r["relationship"] == "collinear_orthology_candidate"
                      and r["family"] in FAMILIES)
                  for run in ("commit14", "uncapped_audit") for cohort in ("strict", "provisional")]
    assert candidates == [353, 537, 350, 533]
    focal = stage(C + "focal_SDR117E_integrated_evidence.tsv")
    for comparison, estimate in [("Ta_4A_7A", 0.194), ("Td_4A_7A", 0.164)]:
        rate = one(focal, focal_id=comparison, scenario="E", method="CODEML_F3x4")
        assert round(float(rate["Ka_Ks"]), 3) == estimate
    shallow = one(focal, focal_id="Ta_Td_7A", scenario="E", method="CODEML_F3x4")
    assert float(shallow["dS"]) == 0.00895
    codons = stage(C + "focal_Td7A_common_codon_audit.tsv")
    assert sum(r["retained"] == "True" for r in codons) == 478
    assert sum(r["E_T_synonymous_change"] == "True" for r in codons if r["retained"] == "True") == 1
    return "125 条复制边、54/31/2 正式口径、288/394 速率、4 个家族区间和同源座分母"


def audit_expression():
    matrix = stage(D + "expression_matrix.tsv")
    sample_columns = [k for k in matrix[0] if "_Z" in k]
    values = [float(r[k]) for r in matrix for k in sample_columns]
    assert (len(matrix), len(sample_columns), len(values), values.count(0)) == (95, 15, 1425, 409)
    summary = stage(D + "gene_expression_summary.tsv")
    eligible = [r for r in summary if r["preference_eligible"] == "True"]
    assert len(eligible) == 85
    assert [r["gene_id"] for r in summary if r["all_zero"] == "True"] == ["TraesCS5B03G0021200"]
    for family, organ, den, peak, breadth in zip(FAMILIES[:3], ("root", "spike", "grain"),
                                                (30, 37, 15), (11, 21, 12), (9, 2, 2), strict=True):
        pref = [r for r in eligible if r["family"] == family]
        assert (len(pref), sum(organ in r["peak_organs"].split(";") for r in pref)) == (den, peak)
        assert median(int(r["stages_ge1"]) for r in summary if r["family"] == family) == breadth
    triads = stage(D + "homoeolog_group_audit.tsv")
    assert len(triads) == 15 and all(counts(r, "edges") == (3,) for r in triads)
    assert sum(r["shared_peak_organ"] != "NA" for r in triads) == 8
    shares = stage(D + "homoeolog_expression_comparison.tsv")
    assert len(shares) == 225 and sum(float(r["total_TPM"]) >= 1 for r in shares) == 117
    kronos = stage(D + "kronos_focal_expression.tsv")
    assert len(kronos) == 16 and all(float(r["mean_TPM"]) == float(r["SD_TPM"]) == 0 for r in kronos)
    assert sum(int(r["n"]) for r in kronos) == 2 * 24
    return "95 × 15 表达矩阵、85 个达阈值座、15 个三元组与 Kronos 2 × 24 记录"


def audit_motifs_and_annotations():
    windows = stage(D + "promoter_qc.tsv")
    scans = stage(D + "cis_element_summary.tsv")
    for size, sites, loci in [("2000", 8247, 301), ("1000", 4489, 288)]:
        cohort = [r for r in windows if r["window_bp"] == size]
        assert len(cohort) == 316 and sum(r["qc"] == "usable" for r in cohort) == 311
        hits = [r for r in scans if r["window_bp"] == size and r["tf_class"] == "ALL" and r["species_id"] == "all"]
        assert sum(int(r["hit_n"]) for r in hits) == sites
        assert sum(int(r["loci_with_hit"]) for r in hits) == loci
        if size == "2000":
            assert sum(int(r["acgt_bp"]) for r in cohort) == 586721
    coverage = [r for r in stage(D + "annotation_coverage_summary.tsv") if r["family"] == "ALL"]
    assert sum(int(r["GO_loci"]) for r in coverage) == 283
    audit = stage(D + "enrichment_cohort_audit.tsv")
    for branch, total, significant in [("GO", 38977, 61), ("KEGG", 655, 18)]:
        data = stage(D + branch + "_enrichment_results.tsv")
        assert len(data) == total and sum(r["FDR_le_0_05"] == "True" for r in data) == significant
        tests = defaultdict(list)
        for r in data:
            tests[(r["species"], r["cohort"], r["domain"])].append(r)
        for (s, c, d), family in tests.items():
            eligible = one(audit, species=s, analysis=branch, domain=d, cohort=c)
            assert eligible["state"] == "tested"
            running = 1.0
            ordered = sorted(family, key=lambda item: float(item["p_value"]))
            for rank, r in reversed(list(enumerate(ordered, start=1))):
                assert counts(r, "study_effective background_effective") == counts(
                    eligible, "study_effective background_effective")
                running = min(running, float(r["p_value"]) * len(family) / rank)
                assert isclose(float(r["BH_FDR"]), running, rel_tol=1e-11, abs_tol=0.0)
        spec = [("Ta", "GO:0080019", (39, 95, 45, 69910), 1.31e-106)] if branch == "GO" else [
            ("Ta", "taes00073", (27, 51, 131, 13087), 1.85e-39),
            ("Hv", "hvg00073", (18, 29, 46, 4828), 4.87e-29)]
        for s, term, observed, q in spec:
            row = one(data, species=s, term_id=term, cohort="ALL")
            assert counts(row, "study_hits study_effective background_hits background_effective") == observed
            assert isclose(float(row["BH_FDR"]), q, rel_tol=0.005)
    construct = stage(D + "functional_reference_mapping.tsv")
    assert len(construct) == 3
    far4 = one(construct, functional_name="TaFAR4")
    assert (far4["protein_aa"], far4["protein_accession"], far4["exact_official_proteins"]) == (
        "507", "AMR68894.1", "TraesCS5A03G1240000.1.CDS")
    for name, n, identity in [("TaFAR2", "3", "99.595"), ("TaFAR3", "2", "99.598")]:
        row = one(construct, functional_name=name)
        assert row["exact_official_proteins"] == "NA" and row["near_best_distinct_loci"] == n
        match = one(stage(D + "functional_reference_similarity.tsv"), qseqid=name, rank="1")
        assert (match["pident"], match["query_coverage"], match["subject_coverage"]) == (identity, "1.0", "1.0")
    return "311 个窗口、候选基序数、全部 GO/KEGG BH 校正及 3 个 FAR 构建体"


def audit_delivery(text):
    titles = ["Abstract", "Introduction", "Materials and Methods", "Results", "Discussion",
              "Conclusions", "Data Availability", "Code Availability", "References",
              "Supplementary Materials Index"]
    assert re.findall(r"^## (.+)$", text, re.M) == titles and "{{" not in text and "**Keywords**" in text
    bio, ref = text.split("## References\n\n")
    citations = set()
    for tag in re.findall(r"\[([\d,–]+)\]", bio):
        for key in tag.split(","):
            bounds = key.split("–")
            citations.update(range(int(bounds[0]), int(bounds[-1]) + 1))
    register = stage("phase05e/references/reference_register.tsv")
    assert citations == set(map(int, re.findall(r"^(\d+)\. ", ref, re.M))) == {
        int(r["id"]) for r in register}
    assert len([r for r in register if r["verification"] == "VERIFIED"]) == 17
    legends = (HERE / "figure_legends.md").read_text(encoding="utf-8")
    fig = {r["figure_id"] for r in stage("phase05e/figure_index.tsv")} - {"ARCHIVE"}
    assert fig == set(re.findall(r"\*\*Figure (S?\d+)\.", legends))
    assert set(re.findall(r"\bFigure (S?\d+)", bio)) == fig
    claims = stage("phase05e/claim_traceability.tsv")
    assert len({r["claim_id"] for r in claims}) == len(claims)
    assert all(all(v for v in row.values()) for row in claims)
    for kind, prefix, name in [
        ("05A", "phase05a/Claim_Evidence_Matrix.tsv", "claim_id"),
        ("05C", C + "Manuscript_Claim_Evidence_Phase05C.tsv", "claim_id"),
        ("05D", D + "Manuscript_Claim_Evidence_Phase05D.tsv", "claim_id"),
    ]:
        legacy = {r[name] for r in stage(prefix)}
        mapped = {key for r in claims for key in r["upstream_claim_ids"].split(";")}
        assert legacy <= mapped, kind
    for file in [HERE / "manuscript.md", HERE / "supplement/README.md"]:
        for link in re.findall(r"\]\(([^)]+)\)", file.read_text(encoding="utf-8")):
            if not link.startswith("https://"):
                assert (file.parent / link).is_file(), link
    for source in stage("phase05e/input_manifest.tsv"):
        actual = ROOT / source["path"]
        check_fingerprint(actual, source)
    subprocess.run(["git", "merge-base", "--is-ancestor", BASE, "HEAD"], cwd=ROOT, check=True)
    outside = run_git("status", "--porcelain=v1", "--untracked-files=all", "--", ".",
                      ":(exclude)projects/SDR/phase05e")
    assert not outside, outside
    return "论文 10 个必需章节、21 条引文、15 张图号及其图源、源文件 SHA-256 与历史保护"


def main():
    text = (HERE / "manuscript.md").read_text(encoding="utf-8")
    result = [audit_cohorts(text), audit_evolution(text), audit_expression(),
              audit_motifs_and_annotations(), audit_delivery(text)]
    for checked in result:
        print("PASS", checked)
    if "--seal" in sys.argv:
        files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name != "sha256_manifest.tsv")
        table("sha256_manifest.tsv", [
            dict(path=p.relative_to(ROOT).as_posix(), **fingerprint(p)) for p in files
        ])
    if (HERE / "sha256_manifest.tsv").exists():
        output = stage("phase05e/sha256_manifest.tsv")
        assert {r["path"] for r in output} == {
            p.relative_to(ROOT).as_posix() for p in HERE.rglob("*")
            if p.is_file() and p.name != "sha256_manifest.tsv"}
        for r in output:
            p = ROOT / r["path"]
            check_fingerprint(p, r)
        print("PASS", len(output), "个输出 SHA-256，自指清单单独排除")


if __name__ == "__main__":
    main()
