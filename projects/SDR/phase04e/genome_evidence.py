"""重取官方窗口，逐坐标核对 Phase 04D 候选 CDS 和剪接基因组证据。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from pathlib import Path
import re
import sys

from Bio.Seq import Seq

OUT = Path(__file__).resolve().parent.relative_to(Path.cwd())
SDR = OUT.parent
OLD = SDR / "phase04d/02_annotation"
sys.path.insert(0, str((SDR / "phase04").resolve()))
from common import emit, fasta, put_fasta, sha, tsv

REGIONS = ("G05", "G07", "G04")
COMPLEMENT = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")


def reverse(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def extract(path, windows):
    """以 1-based 闭区间从完整 FASTA 顺序读取，可同时取得多个窗口。"""
    targets = defaultdict(list)
    for name, chrom, start, end in windows:
        targets[chrom].append((name, start, end))
    remaining = {name: end-start+1 for name, chrom, start, end in windows}
    chunks = defaultdict(bytearray)
    active = []
    position = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        while remaining and (block := handle.read(4 * 1024 * 1024)):
            block += handle.readline()
            for i, segment in enumerate(re.split(br"(?m)^>", block)):
                if i:
                    header, _, segment = segment.partition(b"\n")
                    active = targets.get(header.split()[0].decode(), [])
                    position = 0
                if not active:
                    continue
                seq = segment.replace(b"\n", b"").replace(b"\r", b"")
                nxt = position+len(seq)
                for name, start, end in active:
                    lo, hi = max(start, position+1), min(end, nxt)
                    if lo <= hi:
                        chunks[name].extend(seq[lo-position-1:hi-position])
                        remaining[name] -= hi-lo+1
                        if remaining[name] == 0:
                            del remaining[name]
                position = nxt
    if remaining:
        raise ValueError(f"窗口未完全提取 {remaining}")
    return {name: bytes(seq).upper() for name, seq in chunks.items()}


def model_exons(model):
    return [tuple(int(n) for n in re.split("[-:]", field)) for field in model["cds_features"].split(";")]


def cds_splices(model, raw, offset):
    strand = model["strand"]
    extract_seq = lambda a, b: raw[a-offset:b-offset+1]
    exons = model_exons(model)
    parts = [extract_seq(a, b) if strand == "+" else reverse(extract_seq(a, b)) for a, b, _ in exons]
    consumed = 0
    phases = []
    junctions = []
    for i, ((a, b, phase), part) in enumerate(zip(exons, parts)):
        expected_phase = (-consumed) % 3
        phases.append(phase == expected_phase)
        consumed += len(part)
        if i == len(parts)-1:
            continue
        c, d, next_phase = exons[i+1]
        lo, hi = (b+1, c-1) if strand == "+" else (d+1, a-1)
        intron = extract_seq(lo, hi)
        if strand == "-":
            intron = reverse(intron)
        junctions.append(dict(
            region=model["region"], model_id=model["model_id"], junction_number=i+1, species=model["species"],
            chromosome=model["chromosome"], strand=strand, intron_start_1based=lo, intron_end_1based=hi,
            intron_length=hi-lo+1, donor_acceptor=(intron[:2]+b"-"+intron[-2:]).decode(),
            upstream_CDS_phase=phase, downstream_CDS_phase=next_phase, split_codon_bases_before_intron=consumed % 3,
            transcript_oriented_donor_flank=(part[-12:]+b"|"+intron[:12]).decode(),
            transcript_oriented_acceptor_flank=(intron[-12:]+b"|"+parts[i+1][:12]).decode(),
            evidence_level="基因组支持", short_read_status="NA_not_assayed", independent_reads="NA",
            unique_fragments="NA", median_MAPQ="NA", median_exon_depth="NA", read_phasing="NA",
            full_length_transcript="unknown"
        ))
    stitched = b"".join(parts)
    extension = "NA"
    if stitched[-3:] not in (b"TAA", b"TAG", b"TGA") and len(stitched) % 3 == 0:
        a, b, _ = exons[-1]
        lo, hi = (b+1, b+3) if strand == "+" else (a-3, a-1)
        terminal = extract_seq(lo, hi)
        if strand == "-":
            terminal = reverse(terminal)
        if terminal in (b"TAA", b"TAG", b"TGA"):
            stitched += terminal
            extension = f"{lo}-{hi}"
    return stitched, phases, junctions, extension


def overlapping_features(path, models):
    rows = defaultdict(list)
    wanted = defaultdict(list)
    for model in models:
        wanted[model["chromosome"]].append(model)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[0] not in wanted or f[2] in {"chromosome", "region", "contig", "scaffold"}:
                continue
            a, b = int(f[3]), int(f[4])
            for m in wanted[f[0]]:
                if a <= int(m["end"]) and b >= int(m["start"]):
                    rows[m["model_id"]].append(f"{f[2]}:{a}-{b}:{f[6]}:{f[8]}")
    return rows


def main():
    regions = {r["region"]:r for r in tsv(OLD / "regions.tsv") if r["region"] in REGIONS}
    models = [r for r in tsv(OLD / "candidate_CDS_models.tsv") if r["region"] in REGIONS]
    sources = {(r["species_id"], r["file_type"]):r for r in tsv("database/metadata/genome_manifest.tsv")}
    old_cds = dict(fasta(OLD / "reconstructed_CDS.fasta"))
    comparisons = defaultdict(list)
    for r in tsv(OLD / "related_protein_model_comparison.tsv"):
        comparisons[r["model"]].append(r)
    def species_data(species):
        verified = {}
        for kind in ("genome", "gff3"):
            source = sources[species, kind]
            p = Path(source["local_path"])
            checksum = sha(p)
            if checksum != source["local_sha256"]:
                raise ValueError(f"官方输入 SHA-256 与验收清单不一致 {p}")
            verified[kind] = (p, checksum)
        p, source_sha = verified["genome"]
        windows = [(name, r["chromosome"], int(r["start"]), int(r["end"]))
                   for name, r in regions.items() if r["species"] == species]
        sequences = extract(p, windows)
        receipts = []
        for name, chrom, lo, hi in windows:
            region_sha = hashlib.sha256(sequences[name]).hexdigest()
            assert region_sha == regions[name]["genome_sequence_sha256"]
            receipts.append(dict(region=name, species=species, assembly=sources[species, "genome"]["assembly_accession"],
                                 chromosome=chrom, window_start_1based=lo, window_end_1based=hi,
                                 official_path=p.as_posix(), official_url=sources[species, "genome"]["download_url"],
                                 official_compressed_sha256=source_sha, sliced_sha256=region_sha,
                                 matches_phase04d=True, gff3_sha256=verified["gff3"][1]))
        features = overlapping_features(verified["gff3"][0], [m for m in models if m["species"] == species])
        return sequences, receipts, features
    sequences, receipts, gff = {}, [], {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for s, r, g in pool.map(species_data, ("Td", "Tdic")):
            sequences.update(s)
            receipts.extend(r)
            gff.update(g)

    transcript_rows, junction_rows, cds_rows = [], [], []
    for model in sorted(models, key=lambda m: (REGIONS.index(m["region"]), m["model_id"])):
        rid, mid = model["region"], model["model_id"]
        cds, phases, junctions, extension = cds_splices(model, sequences[rid], int(regions[rid]["start"]))
        if mid in old_cds and old_cds[mid] != cds:
            raise ValueError(f"重取 CDS 与历史证据差异 {mid}")
        aa = str(Seq(cds.decode()).translate())
        signatures = {(j["intron_start_1based"], j["intron_end_1based"]) for j in junctions}
        for j in junctions:
            alternatives = [m for m in models if m["region"] == rid and m["model_id"] != mid]
            shared = [m["model_id"] for m in alternatives
                      if (j["intron_start_1based"], j["intron_end_1based"]) in
                      {(x["intron_start_1based"], x["intron_end_1based"])
                       for x in cds_splices(m, sequences[rid], int(regions[rid]["start"]))[2]}]
            j["shared_with_models"] = ";".join(shared) or "NA"
        ol = gff.get(mid, [])
        best = max(comparisons[mid], key=lambda r: float(r["global_identity"]), default={})
        transcript_rows.append(dict(
            region=rid, model_id=mid, species=model["species"], chromosome=model["chromosome"],
            start_1based=model["start"], end_1based=model["end"], strand=model["strand"],
            CDS_exon_coordinates_and_phase=model["cds_features"], CDS_nt=len(cds),
            amino_acids=len(aa.rstrip("*")), start_codon=cds[:3].decode(), stop_codon=cds[-3:].decode(),
            terminal_stop=aa.endswith("*"), adjacent_stop_appended_coordinates=extension,
            internal_stop_count=aa.count("*")-int(aa.endswith("*")), unknown_aa_count=aa.count("X"),
            canonical_CDS_ORF=(cds.startswith(b"ATG") and aa.endswith("*") and "*" not in aa[:-1] and len(cds) % 3 == 0),
            phases_consistent=all(phases), junction_count=len(signatures),
            splice_motifs=";".join(j["donor_acceptor"] for j in junctions),
            CDS_sha256=hashlib.sha256(cds).hexdigest(), phase04d_projection=model["best_query"],
            projection_global_identity=model["full_length_identity"], best_archived_collinear_protein=best.get("related_protein","NA"),
            best_archived_collinear_identity=best.get("global_identity","NA"),
            non_region_GFF3_features_overlapping_span=len(ol), overlapping_GFF3_features=";".join(ol) or "NA",
            evidence_level="基因组支持", short_read_status="NA_not_assayed",
            full_length_transcript="unknown", translation="unknown", status="genome_supported_candidate"
        ))
        junction_rows.extend(junctions)
        cds_rows.append((mid, cds))
    expected = {"G04_M01":3, "G04_M02":4, "G05_M01":7, "G07_M01":3, "G07_M02":2}
    assert {r["model_id"]:r["junction_count"] for r in transcript_rows} == expected
    emit(OUT / "official_region_sha256.tsv", receipts)
    emit(OUT / "candidate_transcript_evidence.tsv", transcript_rows)
    emit(OUT / "splice_junction_evidence.tsv", junction_rows)
    put_fasta(OUT / "candidate_CDS_reextracted.fasta", cds_rows)
    put_fasta(OUT / "official_candidate_windows.fasta", sorted(sequences.items()))
    print("2 个官方组装、3 个区域、5 个候选 CDS、19 条模型级剪接连接")


if __name__ == "__main__":
    main()
