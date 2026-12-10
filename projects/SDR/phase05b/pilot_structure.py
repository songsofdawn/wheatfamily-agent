"""逐异构体审计和染色体分母计算。"""

from collections import Counter, defaultdict
from pathlib import Path

from pilot_inputs import (
    COORDS, GENOME_STATS, count_coding, ordered, read_annotation, rebuild_cds, relation_values,
    rows, scan_genome, selected_fasta, sha_text, translate, without_namespace,
)

STOPS = {b"TAA", b"TAG", b"TGA"}


def export_id(feature):
    return feature.attrs.get("transcript_id", without_namespace(feature.key))


def get_children(features):
    children = defaultdict(list)
    for feature in features:
        for parent in relation_values(feature.attrs, "Parent"):
            children[parent].append(feature)
    return children


def coordinates(feature, phase=False):
    return ";".join(part.interval + (f":{part.phase}" if phase else "") for part in feature) or "NA"


def contained(child, parent):
    return (child.seqid, child.strand) == (parent.seqid, parent.strand) and (
        parent.start <= child.start <= child.end <= parent.end
    )


def make_model(base, gene, transcript, child, evidence, reference, seqs):
    tid = export_id(transcript)
    parts = [part for part in child if part.kind == "CDS"]
    parts = ordered(parts, transcript.strand)
    exons = ordered([part for part in child if part.kind == "exon"], transcript.strand)
    pids = sorted({part.attrs.get("protein_id", without_namespace(part.key)) for part in parts})
    pid = pids[0] if len(pids) == 1 and pids[0] else "NA"
    cds_id = evidence["cds_fasta_id"] if evidence else tid
    cds = seqs["cds"].get(cds_id)
    protein = seqs["protein"].get(pid)
    five, three = [[part for part in child if part.kind == k]
                   for k in ("five_prime_UTR", "three_prime_UTR")]
    genomic_order = ordered(exons, "+")
    introns = [right.start - left.end - 1 for left, right in zip(genomic_order, genomic_order[1:])]
    transcript_introns = introns if transcript.strand == "+" else list(reversed(introns))
    id_agrees = bool(evidence and (evidence["gff_transcript_id"], evidence["transcript_id"],
                     evidence["protein_id"]) == (transcript.key, tid, pid))
    coords_agree = bool(exons and parts and contained(transcript, gene)
                         and all(contained(part, transcript) for part in exons + parts + five + three)
                         and all(any(contained(part, exon) for exon in exons) for part in parts)
                         and all(length > 0 for length in introns))
    cds_sequence, phases = rebuild_cds(parts, transcript.strand, reference, gene.start) if coords_agree else (None, [])
    phase_ok = bool(parts and phases == [part.phase for part in parts])
    rebuilt_aa = translate(cds_sequence) if cds_sequence is not None else None
    cds_aa = translate(cds) if cds is not None else None
    cds_equal = cds_sequence is not None and cds == cds_sequence
    compared = rebuilt_aa.removesuffix(b"*") if rebuilt_aa is not None else None
    official_compared = protein.removesuffix(b"*") if protein is not None else None
    translation_equal = compared is not None and len(cds_sequence) % 3 == 0 and compared == official_compared
    official_translation_equal = (cds_aa is not None and len(cds) % 3 == 0
                                  and cds_aa.removesuffix(b"*") == official_compared)
    start = cds_sequence[:3] if cds_sequence else b""
    end = cds_sequence[-3:] if cds_sequence else b""
    residue_stop = rebuilt_aa.removesuffix(b"*").count(b"*") if rebuilt_aa is not None else "NA"
    remainder = len(cds_sequence) % 3 if cds_sequence is not None else "NA"
    frame_status = ("in_frame" if phase_ok and remainder == 0 else
                    "phase_or_length_conflict" if cds_sequence is not None else "not_evaluable")
    completeness = ("complete_start_stop" if start == b"ATG" and end in STOPS and residue_stop == 0
                    and frame_status == "in_frame" else "incomplete_or_review")
    issues = []
    for ok, issue in ((id_agrees, "id_mapping"), (coords_agree, "coordinate_or_parent"),
                      (phase_ok, "phase"), (cds_equal, "gff_genome_vs_official_cds"),
                      (official_translation_equal, "official_cds_vs_protein"),
                      (translation_equal, "genome_translation_vs_protein"),
                      (completeness == "complete_start_stop", "model_completeness")):
        if not ok:
            issues.append(issue)
    review = ";".join(issues) or "NA"
    historic = evidence or {}
    shared = {k: base[k] for k in ("species_id", "stable_locus_key", "gene_id", "assembly_version", "annotation_version")}
    mapping = dict(shared, gff_gene_id=gene.key, transcript_id=tid, gff_transcript_id=transcript.key,
                   cds_fasta_id=cds_id, protein_fasta_id=pid)
    structure = dict(mapping, chromosome=gene.seqid, gene_start=gene.start, gene_end=gene.end,
                     strand=transcript.strand, start=transcript.start,
                     end=transcript.end, feature_type=transcript.kind, exon_count=len(exons), cds_parts=len(parts),
                     exon_coordinates=coordinates(exons), exon_lengths=";".join(str(part.size) for part in exons) or "NA",
                     intron_lengths=";".join(map(str, transcript_introns)) or "NA",
                     cds_coordinates_phase=coordinates(parts, phase=True),
                     cds_nt=sum(part.size for part in parts), five_prime_utr_coordinates=coordinates(ordered(five, transcript.strand)),
                     five_prime_utr_annotated_nt=sum(part.size for part in five),
                     three_prime_utr_coordinates=coordinates(ordered(three, transcript.strand)),
                     three_prime_utr_annotated_nt=sum(part.size for part in three),
                     start_codon=start.decode() or "NA", stop_codon=end.decode() or "NA",
                     completeness=completeness, frozen_model_integrity=historic.get("model_integrity", "NA"),
                     frozen_cds_integrity=historic.get("cds_integrity", "NA"), coordinate_check=coords_agree,
                     id_check=id_agrees, review=review, source_gff3=base["gff3_path"])
    phase_order = ";".join(part.phase for part in parts) or "NA"
    reconstruction = dict(mapping, chromosome=gene.seqid, strand=gene.strand,
                          cds_coordinates_phase=structure["cds_coordinates_phase"], observed_phase=phase_order,
                          expected_phase=";".join(phases) or "NA", phase_continuous=phase_ok,
                          rebuilt_nt=len(cds_sequence) if cds_sequence is not None else "NA",
                          official_nt=len(cds) if cds is not None else "NA", split_codon_junctions=sum(p != "0" for p in phases),
                          rebuilt_sha256=sha_text(cds_sequence), official_cds_sha256=sha_text(cds),
                          exact_cds=cds_equal, frame_status=frame_status, review=review,
                          source_gff3=base["gff3_path"], source_genome=base["genome_path"], source_cds=base["cds_path"])
    translation = dict(mapping, cds_length_remainder=remainder, start_codon=structure["start_codon"],
                       stop_codon=structure["stop_codon"], internal_stop_count=residue_stop,
                       translated_aa=len(compared) if compared is not None else "NA",
                       official_aa=len(official_compared) if official_compared is not None else "NA",
                       translated_sha256=sha_text(compared), official_protein_sha256=sha_text(protein),
                       exact_protein=translation_equal, official_cds_translation_match=official_translation_equal,
                       terminal_stop_removed=bool(rebuilt_aa and rebuilt_aa.endswith(b"*")),
                       ambiguous_aa=compared.count(b"X") if compared is not None else "NA",
                       review=review, source_protein=base["protein_path"], source_cds=base["cds_path"])
    return dict(structure=structure, reconstruction=reconstruction, translation=translation,
                cds=cds, protein=protein, evidence=historic)


def inspect_species(sid, source, targets, isoforms):
    paths = {kind: Path(item["local_path"]) for kind, item in source.items()}
    features, genes, transcripts, cds_links, extents = read_annotation(paths["gff3"], targets)
    children = get_children(features)
    gene_entries = {feature.attrs.get("gene_id", without_namespace(feature.key)): feature for feature in features
                    if feature.kind == "gene"}
    spans = defaultdict(list)
    for row in targets:
        gene = gene_entries[row["gene_id"]]
        spans[gene.seqid].append((gene.start, gene.end, row["gene_id"]))
    request_cds = {row["cds_fasta_id"] for row in isoforms.values()}
    request_aa = {row["protein_id"] for row in isoforms.values()}
    for feature in features:
        if feature.kind in {"mRNA", "transcript"}:
            request_cds.add(export_id(feature))
        elif feature.kind == "CDS":
            request_aa.add(feature.attrs.get("protein_id", without_namespace(feature.key)))
    cds_ids, cds = selected_fasta(paths["cds"], request_cds)
    protein_ids, pep = selected_fasta(paths["protein"], request_aa)
    lengths, windows = scan_genome(paths["genome"], spans)
    bounds = {seqid: end for seqid, end in extents.items() if end > lengths.get(seqid, 0)}
    if bounds:
        raise ValueError(f"GFF3 记录超出同版 FASTA {sid} {len(bounds)} 个 seqid")
    models = {}
    for row in targets:
        gene = gene_entries[row["gene_id"]]
        reference = windows[row["gene_id"]]
        if gene.size != len(reference):
            raise ValueError(f"目标基因座窗口未完整提取 {gene.key}")
        base = row | {f"{k}_path": p.as_posix() for k, p in paths.items()}
        models[row["gene_id"]] = [
            make_model(base, gene, tx, children[tx.key], isoforms.get(export_id(tx)), reference,
                       {"cds": cds, "protein": pep})
            for tx in sorted(children[gene.key], key=lambda feature: feature.key) if tx.kind in {"mRNA", "transcript"}
        ]
        print(f"{sid} {row['gene_id']} {len(models[row['gene_id']])} 条转录本已核对", flush=True)
    coding, included = count_coding(genes, transcripts, cds_links, cds_ids, protein_ids)
    return models, lengths, coding, genes, included


def compare_coordinates(frozen, models):
    historical = {row["transcript_id"]: row for row in rows(COORDS)
                  if row["locus"] == f"{frozen['species_id']}|{frozen['gene_id']}"
                  and row["assembly"] == frozen["assembly_version"]}
    if not historical:
        return "NA"
    observed = {item["structure"]["transcript_id"]: item["structure"] for item in models}
    same = historical.keys() == observed.keys()
    for transcript in historical.keys() & observed.keys():
        prior, current = historical[transcript], observed[transcript]
        same &= prior["chromosome"] == current["chromosome"]
        same &= prior["gene_strand"] == current["strand"]
        same &= set(prior["exon_coordinates"].split(";")) == set(current["exon_coordinates"].split(";"))
        same &= set(prior["CDS_coordinates_phase"].split(";")) == set(current["cds_coordinates_phase"].split(";"))
    first = next(iter(historical.values()))
    same &= (first["gene_start_1based"], first["gene_end_1based"]) == (frozen["start"], frozen["end"])
    return same


def denominators(sid, source, lengths, coding, genes, included, chroms, focus):
    archived = next(row for row in rows(GENOME_STATS) if row["species_id"] == sid)
    report = Path(f"database/genomes/{sid}/metadata/sequence_report.txt")
    official = {r["sequence-name"]: int(r["sequence-length"]) for r in rows(report)
                if r["sequence-role"] == "assembled-molecule" and r["replicon-type"] == "Chromosome"}
    if (len(lengths) != int(archived["sequence_count"]) or sum(lengths.values()) != int(archived["total_bases"])
            or any(lengths.get(chrom) != official.get(chrom) or chrom not in official for chrom in chroms)):
        raise ValueError(f"FASTA 长度与官方染色体/Phase 01 统计不一致 {sid}")
    organelles = {name for name in lengths if name.lower() in
                  {"mt", "pt", "mt dna", "mitochondrion", "chloroplast", "chrm", "chrc"}}
    unplaced = lengths.keys() - set(chroms) - organelles
    categories = [("chromosome", chrom, {chrom}) for chrom in chroms]
    categories += [("subgenome", sub, {chrom for chrom in chroms if chrom.endswith(sub)})
                   for sub in sorted({chrom[-1] for chrom in chroms})]
    categories += [("unplaced", "unplaced", unplaced), ("organelle", "organelle", organelles),
                   ("total", "all_sequences", set(lengths))]
    annotated = Counter(seqid for seqid, _ in genes.values())
    result = []
    for category, key, members in categories:
        count = sum(coding[name] for name in members)
        bp = sum(lengths[name] for name in members)
        target_genes = [row["gene_id"] for row in focus if row["chromosome"] in members]
        if any(f"gene:{name}" not in included for name in target_genes):
            raise ValueError(f"焦点座缺少分母连接 {sid} {key}")
        result.append(dict(species_id=sid, assembly_version=source["genome"]["assembly_accession"],
                           annotation_version=source["gff3"]["annotation_version"], group_type=category,
                           group_id=key, sequence_count=len(members), span_bp=bp,
                           gff3_annotated_coding_genes=sum(annotated[name] for name in members),
                           mapped_protein_coding_genes=count,
                           unmapped_coding_gene_count=sum(annotated[name] for name in members) - count,
                           focal_loci=len(target_genes), focal_gene_ids=";".join(target_genes) or "NA",
                           focal_per_mb=f"{len(target_genes) * 1e6 / bp:.9f}" if bp else "NA",
                           focal_per_1000_coding=f"{len(target_genes) * 1000 / count:.9f}" if count else "NA",
                           source_gff3=source["gff3"]["local_path"], source_genome=source["genome"]["local_path"],
                           chromosome_length_check="FASTA_and_ENA" if category == "chromosome" else "FASTA"))
    return result
