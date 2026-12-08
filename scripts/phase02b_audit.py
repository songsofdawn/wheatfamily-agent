"""复核历史争议位点，并在参考基因组窗口内进行 TBLASTN。"""
from collections import defaultdict
import csv
import gzip
import re
from statistics import median
import subprocess

from common import read_tsv, write_tsv
from families.benchmark_identification import UNIQUE, profile
from families.build_reference_catalog import rice_crosswalk, write_fasta
from families.classify_candidates import group
from families.inputs import annotation, fasta, mapping_path
from families.run_blast_search import executable, run_blast
from phase02b_reference import PREVIOUS


FOCAL = {"Q9FX01", "A3C4S4", "Q9SN86"}
AUDIT_FIELDS = """species issue reference_id historical_gene historical_protein family old_length current_gene_ids
current_protein_ids current_lengths previous_mapping old_pfam old_pfam_score previous_ga
previous_subthreshold previous_state legacy_region new_windows proposed_current_locus top_blastp_genes top_blastp_identity
top_blastp_query_coverage top_blastp_subject_coverage tblastn_hsps tblastn_best_identity
tblastn_query_coverage tblastn_strand tblastn_overlapping_genes disposition explanation evidence_path""".split()


def coordinates(path, legacy):
    rows = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] not in {"gene", "pseudogene"}:
                continue
            pattern = r"(?:^|;)Alias=(LOC_Os\d\dg\d+)(?:;|$)" if legacy else r"(?:^|;)ID=gene:([^;]+)"
            match = re.search(pattern, fields[-1])
            if match:
                rows[match[1]] = (fields[0].removeprefix("Chr"), int(fields[3]), int(fields[4]), fields[6])
    return rows


def covered_fraction(hits, length):
    positions = {index for start, end in hits for index in range(min(start, end), max(start, end) + 1)}
    return len(positions) / length


def local_tblastn(root, directory, queries, old_coords, coords, crosswalk, genome):
    anchors = defaultdict(list)
    for legacy, current in crosswalk.items():
        if legacy not in old_coords or len(current) != 1 or next(iter(current)) not in coords:
            continue
        start = old_coords[legacy]
        dest = coords[next(iter(current))]
        if start[0] == dest[0]:
            anchors[start[0]].append((start[1], dest[1] - start[1]))
    windows = {}
    requests = defaultdict(list)
    for rid, row in queries.items():
        if row["historical_gene"] not in old_coords:
            continue
        chrom, start, end, _ = old_coords[row["historical_gene"]]
        near = sorted(anchors[chrom], key=lambda pair: abs(pair[0] - start))[:8]
        if near:
            offset = round(median(shift for _, shift in near))
            requests[chrom].append((rid, max(1, start + offset - 30000), end + offset + 30000, len(near), offset))
    chunks = {}
    for chrom, sequence in fasta(genome):
        for rid, start, end, n_anchors, offset in requests.get(chrom, []):
            end = min(len(sequence), end)
            tag = rid.replace(":", "_")
            chunks[tag] = sequence[start - 1:end]
            windows[tag] = dict(reference_id=rid, chromosome=chrom, start=start, end=end,
                                n_anchors=n_anchors, median_offset=offset)
    write_fasta(directory / "genomic_windows.fasta", chunks.items())
    write_fasta(directory / "historical_queries.fasta", [(rid, row["sequence"]) for rid, row in queries.items()])
    write_tsv(directory / "genomic_windows.tsv", "reference_id chromosome start end n_anchors median_offset".split(),
              windows.values())
    cols = "qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore sframe".split()
    args = [str(executable(root, "tblastn")), "-query", "historical_queries.fasta", "-subject", "genomic_windows.fasta",
            "-evalue", "1e-5", "-outfmt", "6 " + " ".join(cols), "-out", "tblastn.raw.tsv"]
    with (directory / "tblastn.log").open("wb") as handle:
        subprocess.run(args, cwd=directory, stdout=handle, stderr=subprocess.STDOUT, check=True, timeout=240)
    observations = defaultdict(list)
    with (directory / "tblastn.raw.tsv").open(newline="", encoding="utf8") as handle:
        for values in csv.reader(handle, delimiter="\t"):
            hit = dict(zip(cols, values, strict=True))
            window = windows[hit["sseqid"]]
            if window["reference_id"] != hit["qseqid"]:
                continue
            start = window["start"] - 1 + int(hit["sstart"])
            end = window["start"] - 1 + int(hit["send"])
            strand = "+" if start <= end else "-"
            overlapping = {gene for gene, (chrom, a, b, sign) in coords.items() if chrom == window["chromosome"]
                           and sign == strand and max(min(start, end), a) <= min(max(start, end), b)}
            observations[hit["qseqid"]].append(hit | dict(chromosome=window["chromosome"], genome_start=start,
                                                        genome_end=end, strand=strand,
                                                        overlap_genes=",".join(sorted(overlapping)) or "NA"))
    write_tsv(directory / "tblastn_local_hsps.tsv",
              cols + "chromosome genome_start genome_end strand overlap_genes".split(),
              (row for hits in observations.values() for row in hits))
    return observations, {row["reference_id"]: row for row in windows.values()}


def audit(root, project, entries, rules):
    phase = root / PREVIOUS
    historical = {r["record_id"]: r for r in read_tsv(phase / "reference/metadata/sdr_historical_reference.tsv")}
    mappings = read_tsv(phase / "reference/metadata/sdr_reference_gene_mapping.tsv")
    directory = project / "runs/missed_member_audit"
    directory.mkdir(parents=True, exist_ok=True)
    catalogs, targets, queries = {}, {}, {}
    all_results = []
    for species in ("At", "Os"):
        import json
        snapshot = json.loads((phase / "benchmark" / species / "latest.json").read_bytes())
        path = root / snapshot["path"]
        original = group(read_tsv(path / f"sdr_benchmark_{species}.tsv"), "gene_id")
        by_protein = group(read_tsv(path / "multi_pfam.tsv"))
        sequence = dict(fasta(root / entries[species]["files"]["protein"]))
        ids = annotation(mapping_path(root, species))
        catalogs[species] = ids
        targets[species] = sequence
        old = dict(fasta(phase / "reference/raw/MSU6.1.all.pep.gz")) if species == "Os" else {}
        for row in [r for r in mappings if r["species"] == species]:
            rid = row["record_id"]
            genes = set(row["current_gene_ids"].split(","))
            proteins = [pid for pid, relations in ids.items() if any(r["gene_id"] in genes for r in relations)] if (
                rid in FOCAL or row["cohort"] == "historical") else []
            hits = [hit for p in proteins for hit in by_protein.get(p, [])]
            candidates = [hit for gene in genes for hit in original.get(gene, [])]
            comparable_miss = (row["cohort"] == "historical" and row["mapping_status"] in UNIQUE
                               and not any(x["multi_pfam"] == "True" for x in candidates))
            uncertain = species == "Os" and row["cohort"] == "historical" and row["mapping_status"] not in UNIQUE
            if rid not in FOCAL and not (comparable_miss or uncertain):
                continue
            issue = "experimental_regression" if rid in FOCAL else "missing_pfam" if comparable_miss else "unresolved_mapping"
            historical_inputs = historical.get(rid, {})
            best = sorted(hits, key=lambda hit: float(hit["domain_bits"]), reverse=True)
            row = row | dict(issue=issue, current_lengths=",".join(f"{pid}:{len(sequence[pid])}" for pid in proteins) or "NA",
                             old_pfam=historical_inputs.get("pfam", "NA"), old_pfam_score=historical_inputs.get("pfam_score", "NA"),
                             previous_mapping=row["mapping_status"],
                             previous_ga=",".join(sorted({h["model"] for h in hits if h["passed"] == "True"})) or "NA",
                             previous_state=",".join(sorted({c["confidence"] for c in candidates})) or "no_candidate",
                             previous_subthreshold=";".join(f"{h['model']}:{float(h['domain_bits']):.2f}/{float(h['hmm_coverage']):.2f}"
                                                            for h in best[:6]) or "NA")
            if row["historical_protein"] in old:
                row.update(sequence=old[row["historical_protein"]], old_length=len(old[row["historical_protein"]]))
                queries[rid] = row
            all_results.append(row)
    local_rows, window_map, best_proteins = {}, {}, {}
    legacy = project / "reference/raw/MSU61.gff3.gz"
    old_coords = coordinates(legacy, True)
    coords = coordinates(root / entries["Os"]["files"]["gff3"], False)
    crosswalk = rice_crosswalk(phase / "reference/raw/RAP-MSU_2026-02-05.txt.gz")
    if queries:
        local_rows, window_map = local_tblastn(root, directory, queries, old_coords, coords, crosswalk,
                                               root / entries["Os"]["files"]["genome"])
        bt = directory / "historical_vs_proteome"
        bt.mkdir(exist_ok=True)
        matches, _ = run_blast(root, targets["Os"], {rid: r["sequence"] for rid, r in queries.items()}, bt, rules)
        best_proteins = group(matches, "query_id")
    for row in all_results:
        rid = row["record_id"]
        row.update(evidence_path=directory.relative_to(root).as_posix())
        if rid == "Q9FX01":
            row.update(disposition="confirmed_development_positive", explanation="宽域 PF01073/PF01370 通过 GA，原规则缺少同区域家族或外种证据。原始实验支持 SDR31E。")
        elif rid == "A3C4S4":
            row.update(disposition="confirmed_development_positive", explanation="宽域 GA 命中，原留出家族 HMM 或外种同源未提供充分证据。UniProt 实验记录支持 SDR93E。")
        elif rid == "Q9SN86":
            row.update(disposition="confirmed_development_negative", explanation="宽域 PF01073 及 MDH 的 PF00056 同时通过；相互竞争，实验和域架构支持苹果酸脱氢酶。")
        elif row["species"] == "At":
            row.update(disposition="FAR_architecture_outside_previous_panel",
                       explanation="历史 SDR117E 脂酰还原酶。用 FAR 专用 PF07993/PF03015 核对新证据，原多 Pfam 未包含该架构。")
        else:
            if row["historical_gene"] in old_coords:
                chrom, a, b, strand = old_coords[row["historical_gene"]]
                row["legacy_region"] = f"{chrom}:{a}-{b}({strand})"
            window = window_map.get(rid)
            if window:
                row["new_windows"] = f"{window['chromosome']}:{window['start']}-{window['end']}"
            blast = sorted(best_proteins.get(rid, []), key=lambda h: h["bitscore"], reverse=True)
            if blast:
                best = blast[0]
                high_genes = {rel["gene_id"] for hit in blast if hit["bitscore"] >= best["bitscore"] * 0.98
                              for rel in catalogs["Os"][hit["protein_id"]]}
                row.update(top_blastp_genes=",".join(sorted(high_genes)), top_blastp_identity=best["pident"],
                           top_blastp_query_coverage=best["query_coverage"], top_blastp_subject_coverage=best["target_coverage"])
            hits = local_rows.get(rid, [])
            if hits:
                best = max(hits, key=lambda h: float(h["bitscore"]))
                same = [h for h in hits if h["strand"] == best["strand"] and abs(int(h["genome_start"]) -
                        int(best["genome_start"])) <= 15000]
                row.update(tblastn_hsps=len(same), tblastn_best_identity=best["pident"],
                           tblastn_query_coverage=covered_fraction([(int(h["qstart"]), int(h["qend"])) for h in same],
                                                                   int(best["qlen"])),
                           tblastn_strand=best["strand"],
                           tblastn_overlapping_genes=",".join(sorted({g for h in same for g in h["overlap_genes"].split(",")}
                                                                     - {"NA"})) or "NA")
            if row["issue"] == "missing_pfam":
                causes = {
                    "LOC_Os04g22380": "历史 314 aa 且 PF00106 位分 63.4。现 RAP 同一映射座只有 64 aa。局部 HSP 触及相邻两个注释座；最佳现蛋白为邻座 Os04g0291100，仍需核对是否为同座注释变化。",
                    "LOC_Os02g38440": "历史 325 aa 且 PF00106 位分 81.1。现映射座蛋白只剩 61 aa，而同链基因组 HSP 覆盖历史蛋白约九成。最相似全蛋白位于第 4 染色体，基因座身份应依赖局部证据。",
                    "LOC_Os11g25220": "历史蛋白 139 aa 且旧表没有 Pfam 阳性。现蛋白 92 aa，PF00106 次阈值域仅覆盖 0.16；投影窗口支持对应截短模型。",
                    "LOC_Os03g30870": "历史蛋白 321 aa 且旧表没有 Pfam 阳性。现模型 273 aa，最佳 BLASTP 与当前映射座相同、同一性约 92%，且现期 Pfam 无报告域。",
                }
                row.update(disposition="mapped_current_model_no_old_panel_GA",
                           explanation=causes[row["historical_gene"]])
            elif hits:
                nearby = row["tblastn_overlapping_genes"]
                near_ids = set(nearby.split(",")) - {"NA"}
                blast_ids = set(row.get("top_blastp_genes", "NA").split(",")) - {"NA"}
                candidates = near_ids & blast_ids
                if len(candidates) == 1 and row.get("top_blastp_identity") == 100.0 and row.get("top_blastp_query_coverage", 0) >= 0.90:
                    row.update(disposition="same_chromosome_exact_candidate",
                               proposed_current_locus=next(iter(candidates)),
                               explanation="同染色体锚点窗口和接近全长的完全相同蛋白指向该候选；保留旧关系，尚待坐标版本或转录证据确认。")
                elif not near_ids:
                    row.update(disposition="homology_without_same_strand_gene",
                               explanation="投影窗口含可比 HSP，但主命中附近没有同链注释 gene；可能有未注释片段或坐标差异。")
                else:
                    row.update(disposition="genomic_homology_requires_locus_confirmation",
                               proposed_current_locus=",".join(sorted(candidates)) or "NA",
                               explanation="局部 HSP 与当前注释重叠；全蛋白组最佳匹配可能落在旁系位点，结合坐标与原转换证据复核。")
            else:
                row.update(disposition="unresolved_no_local_evidence",
                           explanation="投影窗口未检出可归属 HSP 或无可搜索历史序列。组装差异及近缘旁系仍需单独复核。")
    write_tsv(project / "benchmark/Phase02B_Missed_Member_Audit.tsv", AUDIT_FIELDS, all_results)
    return all_results
