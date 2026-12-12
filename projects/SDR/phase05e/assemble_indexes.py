"""从冻结索引生成论文图表清单、补充入口及直接输入指纹。"""
import csv
import hashlib
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path, PurePosixPath

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SDR = "projects/SDR/"
BASE = "b47783203f023b82e1a64482fa4135d3b8f42e04"


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def table(path, values):
    with (HERE / path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=tuple(values[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(values)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fingerprint(path):
    data = path.read_bytes()
    result = dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest(), lf_sha256="NA")
    try:
        data.decode("utf-8")
    except UnicodeDecodeError:
        return result
    if b"\0" not in data:
        result["lf_sha256"] = hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()
    return result


def paths(value):
    return [p.strip().replace("@", SDR, 1) if p.strip().startswith("@") else p.strip()
            for p in value.split(";") if p.strip()]


def in_stage(base, value):
    return [p if p.startswith(SDR) else base + p for p in paths(value)]


B = "phase05b/expansion/"
BS = "phase05b/sensitivity/"
BT = "phase05b/tree_sensitivity/"
C = "phase05c/full_analysis/"
D = "phase05d/final_analysis/"
FIGURE_PLANS = [
    (B, "figure_id", "1A 1B 3A S6A 2A 2B 2C S2A S2B S2C S2D S3E S3F", "05B-2"),
    (BS, "id", "S1A S1B S1C S3A S3B S3C S3D S1D", "05B-3"),
    (BT, "id", "S4A S4B S4C", "05B-4"),
    (C, "figure", "3C 3B 4A 4B S5", "05C"),
    (D, "figure", "S7A S7B 5A 5B S9AB S10 S9C S8", "05D"),
]


def panel(new, stage, old, label, artwork, data, disposition="compose"):
    group = re.match(r"S?\d+", new)
    return dict(figure_id=group[0] if group else "ARCHIVE", panel_id=new, source_stage=stage,
                legacy_id=str(old), label=label, artwork_paths=";".join(artwork),
                data_paths=";".join(data), phase05e_2_action=disposition)


def figure_rows():
    result = []
    for folder, key, slots, stage in FIGURE_PLANS:
        base = SDR + folder
        for source, slot in zip(rows(base + "figure_index.tsv"), slots.split(), strict=True):
            name = source[key]
            title = source.get("title") or source.get("en") or str(name).replace("_", " ")
            result.append(panel(slot, stage, name, title,
                                in_stage(base, source["svg"] + ";" + source["png"]),
                                in_stage(base, source["data"])))
    extras = [
        ("S6B", "phase04/04A/", "phylogeny_collinearity.pdf", "pairwise_evolutionary_evidence.tsv"),
        ("S6C", "phase04e/", "SDR117E_local_synteny.png", "SDR117E_Local_Synteny.tsv"),
        ("S6D", "phase04e/", "SDR117E_breakpoint_brackets.png", "SDR117E_Breakpoint_Evidence.tsv"),
        ("S6E", "phase04e/", "candidate_coding_models.png", "candidate_transcript_evidence.tsv"),
    ]
    for slot, folder, art, data in extras:
        result.append(panel(slot, folder, art, Path(art).stem, [SDR + folder + "figures/" + art],
                            [SDR + folder + data]))
    for art in sorted((ROOT / SDR / "phase04/04A/figures").glob("*_strict.png")):
        result.append(panel("ARCHIVE", "04A", art.name, art.stem,
                            [art.relative_to(ROOT).as_posix()],
                            [SDR + "phase04/04A/pairwise_evolutionary_evidence.tsv"], "source_archive"))
    for scenario in rows(SDR + "phase03c/scenario_summary.tsv"):
        if scenario["status"] != "estimated":
            continue
        base = SDR + f'phase03c/{scenario["family"]}/{scenario["scenario"]}/'
        result.append(panel("ARCHIVE", "03C", base.removeprefix(SDR) + "overview",
                            f'{scenario["family"]} {scenario["scenario"]}',
                            [base + "overview.svg", base + "overview.pdf", base + "overview.png"],
                            [base + "members.tsv", base + "alignment.fasta", base + "ml.treefile",
                             base + "branch_support.tsv", base + "iqtree_plan.json"],
                            "source_archive"))
    return result


def archive_claims():
    target = "claim_traceability.tsv"
    manuscript_rows = [r for r in rows(SDR + "phase05e/" + target) if r["claim_id"].startswith("E")]
    coverage = {key for row in manuscript_rows for key in row["upstream_claim_ids"].split(";")}
    archive = SDR + "phase05a/Claim_Evidence_Matrix.tsv"
    for old in rows(archive):
        key = old["claim_id"]
        if key in coverage:
            continue
        structural = key in {"C12", "C13", "C14", "C15", "C16", "C17"}
        manuscript_rows.append(dict(
            claim_id="A-" + key,
            manuscript_section="Supplement — local annotation overlay" if structural else "Archive — boundary cases",
            scientific_claim=old["论文允许使用的表述"],
            unit_and_denominator=old["适用物种"] + " / " + old["适用家族"] + "；逐项分母见原证据表",
            sources=";".join(paths(old["支持文件"])),
            figures_tables="Figure S6;Table S6" if structural else "Table S1",
            version="Phase 05A with cited original stage; frozen cohort unchanged",
            evidence_grade=old["证据类型"], citation="Internal",
            limitations=old["限制"],
            acceptance="ARCHIVED_BOUNDED" if structural else "ARCHIVED_OUTSIDE_PRIMARY_COHORT",
            upstream_claim_ids=key,
        ))
    for row in manuscript_rows:
        row["sources"] = ";".join(paths(row["sources"]))
    table(target, manuscript_rows)
    return manuscript_rows


def supplement_index(figures, sources):
    section = [
        "# Supplementary materials draft",
        "",
        "Tables S1–S9 are linked bundles of source tables. Use the official assembly-qualified locus key and the original stage identifiers when joining related tables. For paths within `sources.tsv`, an @ prefix resolves to `projects/SDR/`.",
        "",
        "## Table notes and linked source files",
        "",
    ]
    explanations = [
        "Distinguish the full candidate screen, provisional SDR catalogue, four-family core provisional cohort and strict cohort.",
        "E, R and T are separate model roles. Counts and lengths use the denominator on each row. Supplemental tree records use the archived input tips.",
        "04D is the primary pair version. Compare the 04A records under matched filters. Complete candidate groups and historical three-edge triads have different definitions.",
        "Candidate duplication edges, clusters, assembly projections and verified reciprocal slots are different units. No ancestral-copy denominator was available.",
        "Rate qualification depends on sequence, codon alignment, synonymous information and estimator diagnostics. Group medians and pair-level records are retained.",
        "Zavitan 4A and both Svevo Rel.2.0 correspondences are independent overlays. The G04/G05 annotation records support reference-model visibility. Short reads support a shared G04 GT–AG junction and local G07 signals, with full models unresolved and no direct G05 splice confirmation.",
        "Atlas TPM is a descriptive gene-level mean. Kronos values refer to two catalogued transcript entries in dissected endosperm. PRJNA780107 replication and native Svevo expression are BLOCKED.",
        "Both nominal lengths are included. Count matches by window and profile family, respecting sequence eligibility, overlapping profiles and ACGT content.",
        "The domain-specific GO and cohort-specific KEGG test families include eligible denominator records and all tests. Construct matches use the complete published peptide.",
    ]
    for source, note in zip(sources, explanations, strict=True):
        section += [f'### Table {source["table_id"]}. {source["title"]}', "", note, ""]
        section += [f'- [{p}]({ "../../../../" + p})' for p in paths(source["repo_paths"])]
        section.append("")
    section += [
        "## Figures and analysis entry points", "",
        "See the [panel and source index](../figure_index.tsv) and [legends](../figure_legends.md). Legacy 03C overviews and redundant 04A views remain linked as archival sources.",
        "",
    ]
    methods = [
        ("Frozen identification and inputs", "phase03b2/config/v03_execution_snapshot.yaml"),
        ("Tree execution receipts", "phase03c/run_manifest.json"),
        ("Historical collinearity rules", "phase04/04A/Report.md"),
        ("Uncapped search replay", "phase04d/01_methods/Report.md"),
        ("Independent assembly overlays", "phase04e/Handoff.md"),
        ("Gene structures and denominators", B + "run_manifest.json"),
        ("Cohort sensitivity", BS + "run_manifest.json"),
        ("Tree model sensitivity", BT + "run_manifest.json"),
        ("Coding-rate and duplication workflows", C + "run_manifest.json"),
        ("Expression, upstream and annotation workflows", D + "run_manifest.json"),
    ]
    section += [f"- [{label}](../../../../{SDR + file})" for label, file in methods]
    (HERE / "supplement/README.md").write_text("\n".join(section) + "\n", encoding="utf-8")
    return [SDR + file for _, file in methods]


def bibliography():
    extra = [
        ("18", "Ensembl Plants", "2026", "Ensembl Plants release 63 BioMart archive", "https://jun2026-plants.ensembl.org/biomart/martview", "release 63 genome and annotations"),
        ("19", "WheatOmics 2.0 and ENA", "snapshot", "Chinese Spring developmental atlas PRJEB5314", "https://wheatomics.sdau.edu.cn/expression/", "PRJEB5314 paired matrix and archived 2024 GrainGenes crosswalk"),
        ("20", "KEGG", "snapshot", "KEGG REST and organism-specific gene and pathway records", "https://www.kegg.jp/kegg/rest/", "taes T07757 and hvg T11213; snapshot receipts in Table S9"),
        ("21", "European Nucleotide Archive", "archived CDS", "TaFAR construct records KJ675403.1, KT963076.1 and KT963077.1", "https://www.ebi.ac.uk/ena/browser/view/KT963077", "ENA accessions, exact peptides and local EMBL receipts mapped in Table S9"),
    ]
    records = json.loads((HERE / "references/doi_verification.json").read_text(encoding="utf-8"))
    lines = []
    bibliography_rows = []
    for r in records:
        if r["state"] != "VERIFIED":
            raise ValueError(f'DOI 核验未通过：{r}')
        author = r["authors"]
        if author:
            author = re.split(r";|, (?=[A-Z][a-z]+ [A-Z])", author)[0].rstrip(".")
            author = author + " et al." if r["id"] not in {"3", "9", "13", "14"} else {
                "3": "International Wheat Genome Sequencing Consortium",
                "9": "Katoh K and Standley DM", "13": "Yang Z",
                "14": "Benjamini Y and Hochberg Y",
            }[r["id"]]
        elif r["id"] == "3":
            author = "International Wheat Genome Sequencing Consortium"
        else:
            raise ValueError(f'缺作者：{r}')
        title = r["title"].rstrip(".")
        url = "https://doi.org/" + r["doi"]
        volume = ":".join(filter(None, (r["volume"], r["pages"])))
        lines.append(f'{r["id"]}. {author} ({r["year"]}). {title}. *{r["journal"]}* {volume}. [DOI]({url})')
        bibliography_rows.append(dict(id=r["id"], author=r["authors"] or author, year=r["year"],
                                      title=title, identifier=r["doi"], source_url=r["registry"],
                                      verification="VERIFIED", use=r["use"]))
    for number, author, year, title, url, use in extra:
        lines.append(f"{number}. {author}. {title}. [Provider]({url})")
        bibliography_rows.append(dict(id=number, author=author, year=year, title=title,
                                      identifier="provider_resource", source_url=url,
                                      verification="ARCHIVED_SOURCE", use=use))
    table("references/reference_register.tsv", bibliography_rows)
    manuscript = HERE / "manuscript.md"
    text = manuscript.read_text(encoding="utf-8")
    updated = re.sub(r"(?s)(## References\n\n).*?(\n\n## Supplementary Materials Index)",
                     lambda m: m[1] + "\n".join(lines) + m[2], text)
    manuscript.write_text(updated, encoding="utf-8")


def input_manifest(figures, claims, supplements, methods):
    inventory = defaultdict(set)
    for r in figures:
        for p in paths(r["artwork_paths"]) + paths(r["data_paths"]):
            inventory[p].add("图源 " + r["panel_id"])
    for r in claims:
        for p in paths(r["sources"]):
            inventory[p].add("科研陈述 " + r["claim_id"])
    for r in supplements:
        for p in paths(r["repo_paths"]):
            inventory[p].add("补表 " + r["table_id"])
    for p in methods:
        inventory[p].add("归档分析入口")
    other = [
        "PROJECT_CONTEXT.md", "AGENTS.md",
        SDR + "phase05a/Phase05_Roadmap.md", SDR + "phase05a/Claim_Evidence_Matrix.tsv",
        SDR + "phase05b/Phase05B_Final_Handoff.md",
        SDR + B + "Phase05B_Expansion_Report.md", SDR + B + "Phase05B_2C_Report.md",
        SDR + BS + "Phase05B_3_Report.md", SDR + BT + "Phase05B_4_Report.md",
        SDR + "phase03c/Phase03C_Report.md", SDR + "phase04e/SDR117E_Evolutionary_Report.md",
        SDR + "phase04e/SDR117E_Breakpoint_Report.md",
    ]
    for prefix, phase in ((C, "05C"), (D, "05D")):
        other.extend(SDR + prefix + file for file in [
            f"Phase{phase}_Final_Report.md", f"Phase{phase}_Final_Handoff.md",
            f"Manuscript_Methods_Phase{phase}.md", f"Manuscript_Results_Phase{phase}.md",
            f"Manuscript_Claim_Evidence_Phase{phase}.tsv", "Figure_Legends.md", "input_manifest.tsv",
        ])
    other.extend(SDR + folder + "figure_index.tsv" for folder, _, _, _ in FIGURE_PLANS)
    for p in other:
        inventory[p].add("阶段交接或输入版本来源")
    tracked = set(subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT,
                                          encoding="utf-8").split("\0"))
    result = []
    for p, role in sorted(inventory.items()):
        path = ROOT / p
        if not path.is_file():
            raise FileNotFoundError(p)
        origin = (PurePosixPath(p).parts[2:5] if p.startswith(SDR) else PurePosixPath(p).parts[:2])
        result.append(dict(path=p, source="/".join(origin), snapshot=BASE,
                           availability="git_tracked" if p in tracked else "local_only",
                           **fingerprint(path), purpose=";".join(sorted(role))))
    table("input_manifest.tsv", result)


def main():
    figures = figure_rows()
    table("figure_index.tsv", figures)
    claims = archive_claims()
    sources = rows(SDR + "phase05e/supplement/sources.tsv")
    methods = supplement_index(figures, sources)
    bibliography()
    input_manifest(figures, claims, sources, methods)


if __name__ == "__main__":
    main()
