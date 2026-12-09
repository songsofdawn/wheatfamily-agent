"""对异常模型逐座复核同版转录本、外显子和局部基因组。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import subprocess

from audit_common import (A, ANOMALIES, B, GRASSES, ROOT, RUN, archive, best_hit, check, collect, fasta,
                          fasta_records, input_catalog, joined, load_blast, protein_sequences, save, table,
                          unique, values)
from common import atomic_bytes, compression_open
from families.build_reference_catalog import write_fasta
from families.run_blast_search import executable
from genome_qc import extract
from validate_genomes import attributes, relation_values


LOCAL = RUN / "model_genome"
COLS = "qseqid pident length qlen qstart qend sstart send sframe evalue bitscore".split()
PAD = 5000


def annotation(path, members, candidates):
    transcripts = {r["gff_transcript_id"] for r in members}
    features = defaultdict(lambda: defaultdict(list))
    limits, regions, tags = {}, defaultdict(list), {}
    with compression_open(path) as handle:
        for raw in handle:
            if raw.startswith(b"##sequence-region "):
                _, chrom, _, end = raw.decode().split()
                limits[chrom] = int(end)
            if raw.startswith(b"#"):
                continue
            chrom, source, kind, lo, hi, _, strand, phase, attrs = raw.decode().rstrip().split("\t")
            if kind in {"gene", "pseudogene"} and chrom in candidates:
                gid = attributes(attrs)["ID"].split(":", 1)[-1]
                regions[chrom].append((int(lo), int(hi), gid))
            elif kind in {"exon", "CDS", "mRNA", "transcript"}:
                annot = attributes(attrs)
                if kind in {"mRNA", "transcript"} and annot.get("ID") in transcripts:
                    tags[annot["ID"]] = source, annot
                if kind in {"exon", "CDS"}:
                    for tid in relation_values(annot, "Parent"):
                        if tid in transcripts:
                            features[tid][kind].append((int(lo), int(hi), phase, annot.get("exon_id", "NA")))
    return features, limits, regions, tags


def translate_query(gid, seq_id, start, query_seqs, bin_path):
    source = LOCAL / f"{gid}.query.fa"
    target = LOCAL / f"{gid}.genome.fa"
    raw = LOCAL / f"{gid}.hsps.tsv"
    write_fasta(source, ((key, seq.removesuffix("*").replace("*", "X")) for key, seq in query_seqs.items()))
    command = [str(bin_path), "-query", source.name, "-subject", target.name, "-evalue", "1e-5",
               "-num_threads", "1", "-outfmt", "6 " + " ".join(COLS), "-out", raw.name]
    with (LOCAL / f"{gid}.log").open("wb") as log:
        subprocess.run(command, cwd=LOCAL, stdout=log, stderr=subprocess.STDOUT, check=True)
    out = []
    with raw.open(encoding="utf-8") as handle:
        for line in handle:
            h = dict(zip(COLS, line.rstrip().split("\t"), strict=True))
            h["gene_id"], h["seqid"] = gid, seq_id
            h["genome_start"] = start - 1 + min(int(h["sstart"]), int(h["send"]))
            h["genome_end"] = start - 1 + max(int(h["sstart"]), int(h["send"]))
            out.append(h)
    return gid, out


def overlap(a, b, c, d):
    return max(0, min(b, d) - max(a, c) + 1)


def main():
    LOCAL.mkdir(parents=True, exist_ok=True)
    loci = unique(archive("final_classification"), "gene_id")
    by_gene = collect(archive("member_evidence"), "gene_id")
    qc = unique(archive("quality_control"), "protein_id")
    suspect = sorted({r["gene_id"] for r in qc.values() if ANOMALIES.intersection(values(r["flags"]))})
    models = [r for g in suspect for r in by_gene[g]]
    candidate_chrom = {loci[g]["seqid"] for g in suspect}
    inputs = input_catalog()
    features, limits, neighbours, tags = annotation(inputs["gff3"], models, candidate_chrom)
    cds_ids = {r["cds_fasta_id"] for r in models}
    tids = {r["transcript_id"] for r in models}
    cdna = {h[0]: s for h, s in fasta_records(inputs["cdna"]) if h[0] in tids}
    cds = {h[0]: s for h, s in fasta_records(inputs["cds"]) if h[0] in cds_ids}
    peers = defaultdict(list)
    for r in archive("homeolog_pair_evidence"):
        if r["group_eligible"] == "True":
            for a,b in (("gene_a", "gene_b"), ("gene_b", "gene_a")):
                if r[a] in suspect:
                    peers[r[a]].append(r[b])
    pid_set = {r["protein_id"] for r in models} | {loci[g]["representative_protein"] for xs in peers.values() for g in xs}
    proteins = protein_sequences(pid_set)
    refs = unique(table(B / "reference/sdr_reference_metadata.tsv"), "reference_id")
    ref_seqs = dict(fasta(B / "reference/sdr_reference_expanded.fasta"))
    blast = collect(load_blast(A / "runs/expanded_blast/blast.tsv"), "protein_id")
    windows, requests, jobs = {}, defaultdict(list), {}
    model_meta = {}
    for gid in suspect:
        r = loci[gid]
        region = r["seqid"]
        lo, hi = int(r["start"]), int(r["end"])
        window_start = max(1, lo - PAD)
        window_end = min(limits.get(region, hi), hi + PAD)
        windows[gid] = (region, window_start, window_end)
        requests[region].append((window_start - 1, window_end, gid))
        focus = max(by_gene[gid], key=lambda row: (bool(ANOMALIES.intersection(values(qc[row["protein_id"]]["flags"]))),
                    row["reference_truncation_flag"] == "True", row["possible_fusion_flag"] == "True",
                    row["partial_domain_flag"] == "True", row["protein_id"] == r["representative_protein"]))
        query = focus["protein_id"]
        focal = proteins[query]
        sibling = max(by_gene[gid], key=lambda row: int(row["protein_length"]))
        alternative = proteins[sibling["protein_id"]]
        peer_pids = [loci[g]["representative_protein"] for g in peers[gid]
                     if r["family_call"] in {"NA", loci[g]["family_call"]}]
        longest_peer = max(peer_pids, key=lambda p: (len(proteins[p]), p), default="NA")
        grass = best_hit(h for h in blast[query] if h["query_id"] in ref_seqs and
                         refs[h["query_id"]]["species"] in GRASSES and h["pident"] >= 40 and h["length"] >= 35 and
                         (r["family_call"] == "NA" or refs[h["query_id"]]["family"] == r["family_call"]))
        queries = {query: focal}
        comparator_segments = {}
        if grass:
            qid = grass["query_id"]
            queries[qid] = ref_seqs[qid]
            comparator_segments[qid] = (grass["qstart"], grass["qend"])
        if longest_peer != "NA":
            queries[longest_peer] = proteins[longest_peer]
        if len(alternative.rstrip("*")) > len(focal.rstrip("*")):
            queries[sibling["protein_id"]] = alternative
        jobs[gid] = queries
        model_meta[gid] = (focus, sibling, longest_peer, grass, comparator_segments)
    for entries in requests.values():
        entries.sort()
    print(f"流式提取 {len(windows)} 个异常基因座的局部基因组", flush=True)
    slices = extract(inputs["genome"], requests)
    for gid, seq in slices.items():
        text = bytes(seq).upper()
        atomic_bytes(LOCAL / f"{gid}.genome.fa", f">{gid}\n".encode() +
                     b"\n".join(text[i:i+70] for i in range(0, len(text), 70)) + b"\n")
    exe = executable(ROOT, "tblastn")
    with ThreadPoolExecutor(max_workers=4) as executor:
        alignments = dict(executor.map(
            lambda g: translate_query(g, windows[g][0], windows[g][1], jobs[g], exe), suspect))
    by_transcript, result, local_hits = [], [], []
    for gid in suspect:
        focus, sibling, longest_peer, grass, comparator = model_meta[gid]
        main = loci[gid]
        focus_pid = focus["protein_id"]
        observed_flags = set().union(*(set(values(qc[r["protein_id"]]["flags"])) for r in by_gene[gid])) - {"none"}
        chrom, window_start, window_end = windows[gid]
        gff_cds = features[focus["gff_transcript_id"]]["CDS"]
        gff_exons = features[focus["gff_transcript_id"]]["exon"]
        check(bool(gff_cds and gff_exons), f"局部 GFF3 缺少 CDS 或外显子：{focus_pid}")
        hits = alignments[gid]
        other_genes = [(a,b,g) for a,b,g in neighbours[chrom] if g != gid and a <= window_end and b >= window_start]
        extensions, own_cds = [], []
        coding_points = defaultdict(list)
        for h in hits:
            a,b = h["genome_start"], h["genome_end"]
            coding_overlap = sum(overlap(a,b,lo,hi) for lo,hi,_,_ in gff_cds)
            if ((float(h["sframe"]) > 0) == (focus["strand"] == "+") and int(h["length"]) >= 20 and
                    float(h["pident"]) >= 45 and coding_overlap >= (b-a+1)*0.5):
                coding_points[h["qseqid"]].append((int(h["qstart"]),int(h["qend"]),a,b))
        for h in hits:
            a,b = h["genome_start"], h["genome_end"]
            sign = float(h["sframe"]) > 0
            same = sign == (focus["strand"] == "+")
            coding_overlap = sum(overlap(a,b,lo,hi) for lo,hi,_,_ in gff_cds)
            adjacent = joined(g for lo,hi,g in other_genes if overlap(a,b,lo,hi))
            qlo,qhi = int(h["qstart"]),int(h["qend"])
            compatible = h["qseqid"] in comparator or h["qseqid"] in {longest_peer, sibling["protein_id"]} - {focus_pid, "NA"}
            covered = {i for lo,hi,_,_ in coding_points[h["qseqid"]] for i in range(lo,hi+1)}
            if h["qseqid"] in comparator:
                covered.update(range(comparator[h["qseqid"]][0],comparator[h["qseqid"]][1]+1))
            new_segment = sum(i not in covered for i in range(qlo,qhi+1))
            consistent_order = any((qhi < anchor_lo and (b < start if sign else a > end)) or
                                   (qlo > anchor_hi and (a > end if sign else b < start))
                                   for anchor_lo,anchor_hi,start,end in coding_points[h["qseqid"]])
            if h["qseqid"] == focus_pid and same and coding_overlap >= (b-a+1)*0.5:
                own_cds.extend(range(qlo, qhi+1))
            additional = (compatible and same and consistent_order and coding_overlap == 0 and adjacent == "NA" and
                          int(h["length"]) >= 20 and new_segment >= 20 and float(h["pident"]) >= 50)
            intronic = int(focus["start"]) <= a <= b <= int(focus["end"]) and not any(
                overlap(a,b,lo,hi) for lo,hi,_,_ in gff_exons)
            h.update(same_strand=same, focal_cds_overlap_bases=coding_overlap, neighbour_genes=adjacent,
                     comparator_genome_order_consistent=consistent_order,
                     unaligned_comparator_aa=new_segment if compatible else "NA",
                     additional_segment=additional, intronic_segment=intronic)
            local_hits.append(h)
            if additional:
                extensions.append(h)
        for r in by_gene[gid]:
            tid = r["gff_transcript_id"]
            tx = r["transcript_id"]
            seq = cdna.get(tx, b"")
            coding = cds[r["cds_fasta_id"]]
            check(bool(seq), f"当前注释 cDNA 缺失：{tx}")
            source, attr = tags[tid]
            attr_support = [f"{k}={v}" for k,v in attr.items() if any(token in k.lower() for token in ("support","evidence","rna_seq"))]
            by_transcript.append(dict(gene_id=gid, transcript_id=tx, protein_id=r["protein_id"],
                protein_length=r["protein_length"], genomic_cds_match=qc[r["protein_id"]]["genomic_cds_match"],
                translation_status=r["translation_recomputed"], annotated_cdna_length=len(seq),
                cds_in_annotated_cdna=coding in seq, cds_without_stop_in_cdna=coding[:-3] in seq
                    if coding[-3:] in (b"TAA",b"TGA",b"TAG") else coding in seq,
                exon_intervals=joined(f"{a}-{b}:{eid}" for a,b,_,eid in sorted(features[tid]["exon"])),
                cds_intervals=joined(f"{a}-{b}:phase{phase}" for a,b,phase,_ in sorted(features[tid]["CDS"])),
                gff_source=source, gff_evidence_attributes=joined(attr_support),
                independent_rna_junctions="not_mapped_or_verified", flags=qc[r["protein_id"]]["flags"]))
        category = []
        if "reference_truncation" in observed_flags:
            category.append("putative_protein_truncation")
        if "partial_domain" in observed_flags:
            category.append("incomplete_domain")
        if "possible_fusion" in observed_flags or "extra_region" in observed_flags:
            category.append("putative_fusion_or_extension")
        if any(h["intronic_segment"] for h in extensions):
            category.append("possible_missing_exon")
        if not category:
            category.append("insufficient_evidence")
        same_gene_rescue = (int(sibling["protein_length"]) >= int(focus["protein_length"])*1.25 and
                            sibling["core_pfam"] != "NA" and sibling["partial_domain_flag"] == "False" and
                            "partial_domain" in observed_flags)
        level = ("convergent_model_review" if extensions and ("reference_truncation" in observed_flags or
                       "partial_domain" in observed_flags) else "isoform_difference_supported" if same_gene_rescue else
                 "multiple_signals" if len(category) > 1 or "possible_fusion" in observed_flags else "limited")
        result.append(dict(gene_id=gid, original_identity=main["identity_status"], family=main["family_call"],
            original_representative=main["representative_protein"], audit_focus=focus_pid, focus_transcript=focus["transcript_id"],
            protein_length=focus["protein_length"], all_isoform_lengths=joined(sorted(int(r["protein_length"]) for r in by_gene[gid])),
            focus_core_pfam=focus["core_pfam"], focus_broad_pfam=focus["broad_pfam"], focus_competing_pfam=focus["competing_pfam"],
            checked_exons=len(gff_exons), checked_cds_segments=len(gff_cds),
            genomic_interval=f"{chrom}:{window_start}-{window_end}:{focus['strand']}", genome_n_fraction=round(bytes(slices[gid]).upper().count(b"N") / len(slices[gid]), 5),
            same_locus_coding_coverage=round(len(set(own_cds))/int(focus["protein_length"]), 4),
            grass_reference=grass.get("query_id", "NA"), grass_species=refs[grass["query_id"]]["species"] if grass else "NA",
            grass_identity=grass.get("pident", "NA"), grass_reference_coverage=grass.get("query_coverage", "NA"),
            grass_candidate_coverage=grass.get("target_coverage", "NA"),
            wheat_homeolog_reference=longest_peer, alternative_transcript=sibling["transcript_id"],
            longer_annotated_isoform_with_core_domain=same_gene_rescue, extra_segments=joined(
                f"{h['qseqid']}@{h['genome_start']}-{h['genome_end']}:{h['pident']}%" for h in extensions),
            observed_flags=joined(sorted(observed_flags)), audit_anomaly_type=joined(category),
            evidence_level=level, independent_transcript_support="not_mapped_or_verified",
            interpretation=("alternative_isoform_explains_locus_level_truncation_signal" if same_gene_rescue else
                            "model_review_retained"), annotation_action="retain_official_model"))
    save("model_anomaly_audit", result)
    save("model_anomaly_transcripts", by_transcript)
    save("model_anomaly_genomic_hsps", local_hits)
    print(f"异常模型复核 {len(result)} 座，证据分级 {dict(Counter(r['evidence_level'] for r in result))}", flush=True)


if __name__ == "__main__":
    main()
