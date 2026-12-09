"""从压缩基因组流式提取候选 CDS 和可定位的同源区间。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess

from classify import emit, paths
from common import atomic_bytes, compression_open
from families.build_reference_catalog import write_fasta
from families.run_blast_search import executable
from search import OUT, ROOT, RUN, fasta_records, table
from validate_genomes import attributes, relation_values


LOCAL = RUN / "genome_qc"
COMPLEMENT = bytes.maketrans(b"ACGTRYMKWSBDHVN", b"TGCAYRKMWSVHDBN")
HSP_FIELDS = "qseqid sseqid pident length qlen qstart qend sstart send sframe evalue bitscore".split()


def extract(path, requested):
    """读取完整压缩流，每次处理约 8 MiB 的完整 FASTA 行。"""
    pieces = defaultdict(bytearray)
    offset = cursor = 0
    intervals = []
    with compression_open(path) as handle:
        remainder = b""
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            data, _, remainder = (remainder + chunk).rpartition(b"\n")
            if data.startswith(b">"):
                data = b"\n" + data
            segments = data.split(b"\n>")
            for idx, segment in enumerate(segments):
                if idx:
                    header, _, segment = segment.partition(b"\n")
                    seqid = header.split()[0].decode("ascii")
                    intervals = requested.get(seqid, [])
                    offset = cursor = 0
                if cursor == len(intervals):
                    continue
                bases = segment.replace(b"\r", b"").replace(b"\n", b"")
                limit = offset + len(bases)
                while cursor < len(intervals) and intervals[cursor][1] <= offset:
                    cursor += 1
                end_cursor = cursor
                while end_cursor < len(intervals) and intervals[end_cursor][0] < limit:
                    start, end, ident = intervals[end_cursor]
                    if end > offset:
                        pieces[ident].extend(bases[max(start - offset, 0):min(end - offset, len(bases))])
                    end_cursor += 1
                offset = limit
        if remainder:
            raise ValueError("基因组 FASTA 最后一行缺少换行符")
    for intervals in requested.values():
        for start, end, ident in intervals:
            if len(pieces[ident]) != end - start:
                raise ValueError(f"基因组区间长度不符：{ident}")
    return pieces


def annotation(gff, members, windows):
    targets = {r["gff_transcript_id"] for r in members}
    features = defaultdict(list)
    overlapping = defaultdict(list)
    by_chrom = defaultdict(list)
    for window in windows:
        by_chrom[window["seqid"]].append(window)
    with compression_open(gff) as handle:
        for line in handle:
            if line.startswith(b"#"):
                continue
            chrom, _, kind, a, b, _, strand, phase, raw = line.decode().rstrip("\r\n").split("\t")
            if kind == "CDS":
                info = attributes(raw)
                for tid in relation_values(info, "Parent"):
                    if tid in targets:
                        features[tid].append((chrom, int(a), int(b), strand, phase))
            elif kind in {"gene", "pseudogene"} and chrom in by_chrom:
                start, end = int(a), int(b)
                for r in by_chrom[chrom]:
                    if start <= int(r["end"]) and end >= int(r["start"]):
                        gid = attributes(raw)["ID"].split(":", 1)[-1]
                        overlapping[r["window_id"]].append((start, end, gid))
    return features, overlapping


def reconstruct(r, exons, slices):
    if not exons:
        return b"", "missing_cds_features"
    ordered = sorted(exons, key=lambda x: (x[1], x[2]), reverse=r["strand"] == "-")
    output = bytearray()
    issues = []
    if any(x[0] != r["seqid"] or x[3] != r["strand"] for x in ordered):
        return b"", "gff_cds_coordinate_conflict"
    for idx, (chrom, start, end, strand, phase) in enumerate(ordered):
        bases = bytes(slices[chrom, start, end]).upper()
        if strand == "-":
            bases = bases.translate(COMPLEMENT)[::-1]
        if phase != ".":
            # GFF3 内部外显子的 phase 表示跨边界的密码子，只在首段修剪。
            shift = int(phase)
            if idx == 0:
                if shift:
                    issues.append("nonzero_initial_phase")
                    bases = bases[shift:]
            elif shift != (-len(output)) % 3:
                issues.append("inconsistent_internal_phase")
        output.extend(bases)
    return bytes(output), ";".join(sorted(set(issues))) or "none"


def search_window(r, sequences, representative, settings):
    prefix = r["window_id"]
    source = LOCAL / f"{prefix}.query.fa"
    target = LOCAL / f"{prefix}.genome.fa"
    raw = LOCAL / f"{prefix}.raw.tsv"
    members = r["sources"].split(";")
    write_fasta(source, ((g, sequences[representative[g]].removesuffix("*")) for g in members))
    command = [settings["tblastn"], "-query", source.name, "-subject", target.name,
               "-evalue", "1e-5", "-outfmt", "6 " + " ".join(HSP_FIELDS), "-out", raw.name]
    with (LOCAL / f"{prefix}.log").open("wb") as log:
        subprocess.run(command, cwd=LOCAL, check=True, stdout=log, stderr=subprocess.STDOUT)
    with raw.open(encoding="utf-8") as handle:
        return r, [dict(zip(HSP_FIELDS, line.rstrip().split("\t"), strict=True)) for line in handle]


def best_genomic_locus(hsps):
    # 比较同一查询、同一链、相距不超过 20 kb 的共线 HSP；重叠 HSP 不重复计覆盖。
    clusters = []
    by_query = defaultdict(list)
    for h in hsps:
        if float(h["pident"]) >= 40 and int(h["length"]) >= 20:
            by_query[h["qseqid"], int(h["sframe"]) > 0].append(h)
    for (_, forward), group in by_query.items():
        ordered = sorted(group, key=lambda h: min(int(h["sstart"]), int(h["send"])))
        chain, right = [], 0
        for h in ordered:
            start, end = sorted((int(h["sstart"]), int(h["send"])))
            if chain and start - right > 20_000:
                clusters.append((forward, chain))
                chain = []
                right = 0
            chain.append(h)
            right = max(right, end)
        clusters.append((forward, chain))
    best = (0.0, 0.0, [])
    for forward, cluster in clusters:
        chains = []
        for h in cluster if forward else reversed(cluster):
            lo, hi = int(h["qstart"]), int(h["qend"])
            span = set(range(lo, hi + 1))
            adjacent = [(covered | span, chain + [h]) for covered, chain in chains
                        if int(chain[-1]["qstart"]) < lo and int(chain[-1]["qend"]) < hi]
            covered, chain = max(adjacent, key=lambda r: len(r[0]), default=(span, [h]))
            chains.append((covered, chain))
            coverage = len(covered) / int(h["qlen"])
            bits = max(float(hit["bitscore"]) for hit in chain)
            if (coverage, bits) > best[:2]:
                best = (coverage, bits, chain)
    return best


def main():
    LOCAL.mkdir(parents=True, exist_ok=True)
    inputs = paths()
    members = list(table(OUT / "Ta_SDR_member_evidence.tsv"))
    loci = {r["gene_id"]: r for r in table(OUT / "Ta_SDR_final_classification.tsv")}
    representative = {g: r["representative_protein"] for g, r in loci.items()}
    intervals = list(table(OUT / "Ta_SDR_homeolog_copy_intervals.tsv"))
    selected = []
    for i, row in enumerate(intervals, 1):
        row["window_id"] = f"window_{i:04d}"
        if row["copy_status"] == "pending_genomic_check":
            selected.append(row)
    spans = defaultdict(set)
    exons, overlapping = annotation(inputs["gff3"], members, selected)
    for items in exons.values():
        for chrom, start, end, _, _ in items:
            spans[chrom].add((start-1, end, (chrom, start, end)))
    for r in selected:
        spans[r["seqid"]].add((int(r["start"])-1, int(r["end"]), r["window_id"]))
    spans = {chrom: sorted(rows, key=lambda r: (r[0], r[1], str(r[2]))) for chrom, rows in spans.items()}
    print(f"从基因组提取 {sum(map(len, spans.values()))} 个区间", flush=True)
    slices = extract(inputs["genome"], spans)
    wanted_cds = {r["cds_fasta_id"] for r in members}
    wanted_proteins = {r["protein_id"] for r in members}
    cdss = {h[0]: s for h, s in fasta_records(inputs["cds"]) if h[0] in wanted_cds}
    proteins = {h[0]: s.decode("ascii") for h, s in fasta_records(inputs["protein"]) if h[0] in wanted_proteins}
    qc_rows = []
    for r in members:
        features = exons[r["gff_transcript_id"]]
        reconstructed, phases = reconstruct(r, features, slices)
        observed = cdss[r["cds_fasta_id"]]
        relation = "exact" if reconstructed == observed else (
            "equal_without_terminal_stop" if reconstructed == observed[:-3] and observed[-3:] in {b"TAA",b"TAG",b"TGA"}
            else "discordant_or_incomplete")
        tags = []
        for field in ("reference_truncation_flag", "possible_fusion_flag", "extra_region_flag", "partial_domain_flag"):
            if r[field] == "True":
                tags.append(field.removesuffix("_flag"))
        if r["translation_recomputed"] not in {"exact", "terminal_stop_only", "alternative_start"}:
            tags.append(r["translation_recomputed"])
        if int(r["internal_stop_count"]):
            tags.append("internal_stop")
        if r["integrity"] == "ambiguous_residues":
            tags.append("ambiguous_residues")
        if relation == "discordant_or_incomplete":
            tags.append("genomic_cds_discordance")
        if phases != "none":
            tags.extend(phases.split(";"))
        qc_rows.append({key:r[key] for key in ("gene_id", "transcript_id", "protein_id", "seqid", "start", "end",
            "strand", "identity_status", "translation_recomputed", "internal_stop_count", "integrity",
            "positive_reference_locus_count", "best_hard_negative_query_id")} |
            dict(cds_bases=len(observed), known_cds_exons=len(features), genomic_cds_match=relation,
                 genomic_cds_phases=phases, flags=";".join(sorted(set(tags))) or "none"))
    emit("Ta_SDR_quality_control.tsv", qc_rows)
    for row in selected:
        seq = bytes(slices[row["window_id"]]).upper()
        header = f">{row['window_id']}\n".encode("ascii")
        fasta_text = b"\n".join(seq[i:i + 70] for i in range(0, len(seq), 70))
        atomic_bytes(LOCAL / f"{row['window_id']}.genome.fa", header + fasta_text + b"\n")
        row["n_fraction"] = round(seq.count(b"N") / len(seq), 6)
    settings = dict(tblastn=str(executable(ROOT, "tblastn")), subjects=len(selected),
                    evalue=1e-5, hsp_min_identity=40, hsp_min_amino_acids=20, strong_query_coverage=0.6,
                    hsp_cluster_max_gap_bp=20_000, require_collinear_hsp_chain=True, threads_per_process=1, workers=4)
    (LOCAL / "settings.json").write_text(json.dumps(settings | {
        "tblastn": executable(ROOT,"tblastn").name}, indent=2), encoding="utf-8")
    print(f"基因组 CDS 核对完成，搜索 {len(selected)} 个共线区间", flush=True)
    all_hits = []
    with ThreadPoolExecutor(max_workers=4) as executor:
        for row, hits in executor.map(lambda r: search_window(r, proteins, representative, settings), selected):
            for h in hits:
                all_hits.append(dict(window_id=row["window_id"], seqid=row["seqid"],
                    genome_start=int(row["start"]) + min(int(h["sstart"]), int(h["send"])) - 1,
                    genome_end=int(row["start"]) + max(int(h["sstart"]), int(h["send"])) - 1) | h)
            cov, bits, selected_hsps = best_genomic_locus(hits)
            row.update(hsps=len(hits), best_query_coverage=round(cov, 4), best_hsp_bits=bits)
            if selected_hsps:
                lo = int(row["start"]) - 1 + min(min(int(h["sstart"]), int(h["send"])) for h in selected_hsps)
                hi = int(row["start"]) - 1 + max(max(int(h["sstart"]), int(h["send"])) for h in selected_hsps)
                coding_overlap = sorted(g for start, end, g in overlapping[row["window_id"]] if start <= hi and end >= lo)
                row.update(genomic_hit_start=lo, genomic_hit_end=hi, gff_genes_overlapping_hit=";".join(coding_overlap) or "NA")
                row["copy_status"] = ("annotated_homolog_review" if coding_overlap else "possible_missing_annotation") if cov >= 0.60 else "partial_genomic_homology_review"
            else:
                row["copy_status"] = "assembly_gap_review" if row["n_fraction"] >= 0.05 else "no_qualifying_genomic_hit"
    emit("Ta_SDR_homeolog_copy_review.tsv", intervals,
         """window_id group_id missing_subgenome sources seqid start end flank_pairs annotated_partners copy_status
         n_fraction hsps best_query_coverage best_hsp_bits genomic_hit_start genomic_hit_end gff_genes_overlapping_hit""".split())
    emit("Ta_SDR_homeolog_genomic_hsps.tsv", all_hits, ["window_id","seqid","genome_start","genome_end",*HSP_FIELDS])
    print("拷贝复核", Counter(r["copy_status"] for r in intervals), flush=True)


if __name__ == "__main__":
    main()
