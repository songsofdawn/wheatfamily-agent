"""描述整个物种内只相差一次残基编辑的唯一序列对。"""
from collections import Counter, defaultdict
from itertools import chain
import sys

from audit import OUT, ROOT, SPECIES, tsv, write_tsv

sys.path.insert(0, str(ROOT / "scripts"))
from transcripts import one_edit
from validate_genomes import fasta_records


def near_pairs(sequences):
    """半段精确索引只生成待比较序列，最终逐字符验证编辑距离。"""
    by_length = defaultdict(list)
    for key, seq in sequences:
        by_length[len(seq)].append((key, seq))
    for length, records in sorted(by_length.items()):
        split = length // 2
        tail = length - split
        prefixes, suffixes = defaultdict(list), defaultdict(list)
        for key, seq in chain(records, by_length.get(length + 1, ())):
            prefixes[seq[:split]].append((key, seq))
            suffixes[seq[-tail:] if tail else b""].append((key, seq))
        for key, seq in records:
            head_matches = prefixes[seq[:split]]
            tail_matches = suffixes[seq[-tail:] if tail else b""]
            seen = set()
            for other, longer in chain(head_matches, tail_matches):
                if other in seen or (len(longer) == length and other <= key):
                    continue
                seen.add(other)
                if one_edit(seq, longer):
                    yield key, other, "substitution" if len(longer) == length else "indel"


def main():
    path = OUT / "inventory/protein_sequence_dedup.tsv"
    associations = defaultdict(set)
    for row in tsv(path):
        if row["gene_id"]:
            associations[row["unique_fasta_id"]].add(row["gene_id"])
    grouped = defaultdict(list)
    for header, sequence in fasta_records(OUT / "inventory/unique_proteins.fasta"):
        grouped[header[0].split("|", 1)[0]].append((header[0], sequence))
    summary = []
    for sid in SPECIES:
        counts = Counter()
        details = []
        for first, other, edit in near_pairs(grouped[sid]):
            first_genes, other_genes = associations[first], associations[other]
            shared = first_genes & other_genes
            distinct = bool(first_genes and other_genes and len(first_genes | other_genes) > 1)
            counts[edit] += 1
            counts["within_gene_pair"] += bool(shared)
            counts["within_gene_pair_occurrences"] += len(shared)
            counts["cross_gene_pair"] += distinct
            counts["unmapped_pair"] += not (first_genes and other_genes)
            details.append(dict(species=sid, first_unique_id=first, second_unique_id=other,
                                edit_type=edit, shared_gene_count=len(shared), crosses_gene_boundaries=distinct))
        summary.append(dict(species=sid, unique_sequences=len(grouped[sid]), one_edit_pairs=len(details),
                            **{k: counts[k] for k in ("substitution", "indel", "within_gene_pair",
                                                     "within_gene_pair_occurrences", "cross_gene_pair", "unmapped_pair")}))
        write_tsv(OUT / f"inventory/near_sequence_pairs_{sid}.tsv",
                  "species first_unique_id second_unique_id edit_type shared_gene_count crosses_gene_boundaries".split(),
                  details)
        print(f"{sid} 全物种近似序列对 {len(details):,}，跨基因座 {counts['cross_gene_pair']:,}", flush=True)
    write_tsv(OUT / "inventory/near_sequence_summary.tsv", list(summary[0]), summary)


if __name__ == "__main__":
    main()
