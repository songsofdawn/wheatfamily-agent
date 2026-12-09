"""仅用注释和序列管理基因、转录本、蛋白及完全相同序列。"""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from hashlib import sha256
from itertools import combinations

from common import compression_open
from validate_genomes import CODONS, attribute, attributes, fasta_records, relation_values, without_namespace


@dataclass(slots=True)
class Transcript:
    raw_id: str
    id: str
    parents: tuple
    kind: str
    biotype: str
    tags: tuple
    annotation_flags: set
    strand: str
    sources: str
    proteins: set = field(default_factory=set)
    first_segment: tuple | None = None


@dataclass(slots=True)
class Protein:
    seq: bytes
    transcripts: set
    genes: set
    records: int = 1
    conflicting_records: bool = False


def flags(info, tags=()):
    values = {tag for tag in tags if "incomplete" in tag.lower() or "partial" in tag.lower()
              or tag.lower() in {"cds_start_nf", "cds_end_nf", "mrna_start_nf", "mrna_end_nf"}}
    return values | {key for key in ("partial", "incomplete", "start_range", "end_range")
                     if attribute(info, key).lower() not in {"", "false", "0", "no"}}


def read_gff(path):
    genes, transcripts = {}, {}
    with compression_open(path) as handle:
        for line in handle:
            if line.startswith(b"##FASTA"):
                break
            if line.startswith(b"#") or not line.strip():
                continue
            _, source, kind, start, end, _, strand, phase, raw = line.decode().rstrip("\r\n").split("\t")
            if kind in {"exon", "five_prime_UTR", "three_prime_UTR", "UTR", "region", "chromosome",
                        "supercontig", "biological_region", "start_codon", "stop_codon"}:
                continue
            info = attributes(raw)
            ident = attribute(info, "ID")
            if ident.startswith("gene:") or (kind in {"gene", "pseudogene", "ncRNA_gene"} and ident):
                value = (attribute(info, "gene_id") or without_namespace(ident), attribute(info, "biotype", kind))
                if ident in genes and genes[ident] != value:
                    raise ValueError(f"GFF3 基因 ID 冲突：{ident}")
                genes[ident] = value
            elif ident.startswith("transcript:") or attribute(info, "transcript_id") or (
                    ident and kind in {"mRNA", "transcript", "ncRNA", "tRNA", "rRNA", "lnc_RNA",
                                       "pseudogenic_transcript"}):
                tags = tuple(relation_values(info, "tag"))
                if ident in transcripts:
                    raise ValueError(f"GFF3 转录本 ID 重复：{ident}")
                transcripts[ident] = Transcript(ident, attribute(info, "transcript_id") or without_namespace(ident),
                                                tuple(relation_values(info, "Parent")), kind,
                                                attribute(info, "biotype", kind), tags, flags(info, tags), strand, source)

    # CDS 可以排在其父转录本之前。第二遍只读 CDS，避免把片段全集留在内存。
    with compression_open(path) as handle:
        for line in handle:
            if line.startswith(b"##FASTA"):
                break
            cols = line.split(b"\t", 3)
            if len(cols) != 4 or cols[2] != b"CDS" or line.startswith(b"#"):
                continue
            start, end, _, strand, phase, raw = cols[3].decode().rstrip("\r\n").split("\t")
            info = attributes(raw)
            ident = attribute(info, "ID")
            protein = attribute(info, "protein_id") or (without_namespace(ident) if ident.startswith("CDS:") else "")
            tags = flags(info, relation_values(info, "tag"))
            segment = (-int(end) if strand == "-" else int(start), phase)
            for parent in relation_values(info, "Parent"):
                tx = transcripts.get(parent)
                if tx is None:
                    raise ValueError(f"GFF3 CDS 未找到父转录本：{parent}")
                if protein:
                    tx.proteins.add(protein)
                tx.annotation_flags.update(tags)
                tx.first_segment = min(tx.first_segment or segment, segment)
    return genes, transcripts


def header_value(header, key):
    prefix = key + ":"
    return next((item[len(prefix):] for field in header[1:] for item in field.split() if item.startswith(prefix)), "")


def read_proteins(path):
    proteins = {}
    for header, seq in fasta_records(path):
        pid = header[0]
        tx, gene = header_value(header, "transcript"), header_value(header, "gene")
        current = proteins.get(pid)
        if current is None:
            proteins[pid] = Protein(seq, {tx} if tx else set(), {gene} if gene else set())
        else:
            current.records += 1
            current.conflicting_records |= current.seq != seq
            if tx:
                current.transcripts.add(tx)
            if gene:
                current.genes.add(gene)
    return proteins


def read_links(genes, transcripts, proteins):
    aliases = defaultdict(set)
    for tx in transcripts.values():
        for pid in tx.proteins:
            if pid in proteins:
                aliases[pid].add(tx.raw_id)
    by_id = defaultdict(set)
    for tx in transcripts.values():
        by_id[tx.id].add(tx.raw_id)
    links, issues = defaultdict(list), {}
    for pid, protein in proteins.items():
        candidates = set().union(*(by_id[tid] for tid in protein.transcripts))
        gff = aliases.get(pid, set())
        matched = candidates & gff if gff and protein.transcripts else candidates or gff
        if len(matched) != 1:
            issues[pid] = "conflicting_links" if candidates or gff else "no_transcript_link"
            continue
        raw_id = next(iter(matched))
        retained_genes = {genes[p][0] for p in transcripts[raw_id].parents if p in genes}
        if len(retained_genes) != 1 or (protein.genes and protein.genes != retained_genes):
            issues[pid] = "conflicting_gene_link"
            continue
        if protein.conflicting_records:
            issues[pid] = "conflicting_duplicate_protein_id"
            continue
        links[raw_id].append(pid)
    return links, issues


def translation(cds, protein, tx, config):
    start = cds[:3]
    remainder = len(cds) % 3
    translated = bytes(CODONS.get(cds[i:i+3], ord("X")) for i in range(0, len(cds)-remainder, 3))
    observed = protein.removesuffix(b"*")
    coding = translated.removesuffix(b"*")
    terminal = translated.endswith(b"*") and not remainder
    alternative = start in {b"GTG", b"TTG", b"CTG", b"ACG"} and bool(coding) and b"M" + coding[1:] == observed
    agreement = observed == coding or alternative
    internal = coding.count(b"*") + int(translated.endswith(b"*") and remainder != 0)
    ambiguous_protein = sum(observed.count(bytes((aa,))) for aa in config["ambiguous_residues"].encode())
    valid = bool(cds and observed and agreement and not internal and b"*" not in observed)
    phase = tx.first_segment[1] if tx.first_segment else ""
    reasons = []
    for condition, reason in (
        (not cds, "missing_cds"), (not observed, "empty_protein"), (not agreement, "translation_mismatch"),
        (internal or b"*" in observed, "internal_stop"), (start != config["start_codon"].encode(), "non_atg_start"),
        (not terminal, "no_in_frame_terminal_stop"), (remainder, "incomplete_terminal_codon"),
        (phase not in {"0", ""}, "nonzero_or_unknown_first_cds_phase"),
        (tx.annotation_flags, "annotation_incomplete"), (ambiguous_protein or b"X" in translated, "ambiguous_sequence"),
    ):
        if condition:
            reasons.append(reason)
    mismatch = "not_comparable" if not cds or not protein else "alternative_start" if alternative and observed != coding else (
        "agrees_after_terminal_stop_normalization" if agreement else "mismatch")
    return dict(cds_length=len(cds), protein_length=len(observed), start_codon=start.decode(),
                terminal_codon=cds[-3:].decode() if len(cds) >= 3 else "",
                start_is_atg=start == config["start_codon"].encode(),
                terminal_stop=terminal and cds[-3:].decode() in config["stop_codons"], frame_remainder=remainder,
                translation_status=mismatch, cds_internal_stops=internal, protein_internal_stops=observed.count(b"*"),
                uncertain_residues=ambiguous_protein, translated_x=translated.count(b"X"), first_cds_phase=phase,
                short_protein=0 < len(observed) < config["short_protein_aa_below"],
                cds_status="complete" if valid and not reasons else "valid_partial" if valid else "invalid",
                quality_reasons=";".join(reasons))


def choose(options):
    """为一个基因选择代表，输入字段全部来自官方注释和 CDS 审计。"""
    admitted = [row for row in options if row["cds_status"] in {"complete", "valid_partial"}]
    if not admitted:
        return None, "no_valid_representative"
    winner = min(admitted, key=lambda r: (r["cds_status"] != "complete",
                                          not (r["cds_status"] == "complete" and r["canonical"]),
                                          -r["cds_length"], not r["canonical"],
                                          r["transcript_id"], r["protein_id"], r["gff_transcript_id"]))
    rationale = "longest_valid_cds" if winner["cds_status"] != "complete" else (
        "official_canonical" if winner["canonical"] else "longest_complete_cds")
    return winner, rationale


def digest(sequence):
    return sha256(sequence).hexdigest()


def deduplicate(proteins):
    groups = defaultdict(list)
    for pid, protein in proteins.items():
        key = digest(protein.seq)
        if groups[key] and proteins[groups[key][0]].seq != protein.seq:
            raise ValueError("检测到蛋白序列 SHA-256 冲突")
        groups[key].append(pid)
    return groups


def one_edit(a, b):
    if len(a) > len(b):
        a, b = b, a
    if len(a) == len(b):
        if a == b:
            return False
        differences = (1 for x, y in zip(a, b) if x != y)
        next(differences)
        return next(differences, 0) == 0
    if len(b) != len(a) + 1:
        return False
    i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), len(a))
    return a[i:] == b[i+1:]


def sequence_statistics(by_gene, proteins, hash_by_id):
    pairs, near = 0, 0
    within = Counter()
    for options in by_gene.values():
        counts = Counter(hash_by_id[row["protein_id"]] for row in options)
        for key, count in counts.items():
            within[key] += count - 1
        representatives = {hash_by_id[r["protein_id"]]: proteins[r["protein_id"]].seq for r in options}
        pairs += len(representatives) * (len(representatives) - 1) // 2
        near += sum(one_edit(a, b) for a, b in combinations(representatives.values(), 2))
    return within, pairs, near
