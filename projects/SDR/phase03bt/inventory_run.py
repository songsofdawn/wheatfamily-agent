"""审计已验收材料并生成可供不同家族使用的代表蛋白与映射。"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from itertools import chain
from math import ceil
from pathlib import Path
from statistics import mean, median
import sys

import yaml

from audit import OUT, ROOT, sources, tsv, write_tsv

sys.path.insert(0, str(ROOT / "scripts"))
from validate_genomes import fasta_records
from transcripts import (choose, deduplicate, header_value, read_gff, read_links, read_proteins,
                         sequence_statistics, translation)


SCHEMAS = {
    "inventory/gene_transcript_mapping": """species gene_id gff_gene_id transcript_id gff_transcript_id
        protein_id cds_fasta_id gff_protein_ids protein_id_source transcript_biotype transcript_feature
        annotation_source tags annotation_flags canonical mapping_status""",
    "inventory/translation_consistency": """species gene_id transcript_id gff_transcript_id protein_id cds_fasta_id
        cds_length protein_length start_codon terminal_codon start_is_atg terminal_stop frame_remainder
        translation_status cds_internal_stops protein_internal_stops uncertain_residues translated_x first_cds_phase
        short_protein cds_status quality_reasons""",
    "inventory/protein_sequence_dedup": """species sequence_sha256 unique_fasta_id protein_id transcript_id
        gff_transcript_id gene_id group_proteins group_genes same_gene_duplicate cross_gene_duplicate fasta_records
        mapping_status""",
    "inventory/isoform_count_distribution": "species population measure isoforms gene_count",
    "representative/representative_transcripts": """species gene_id gff_gene_id transcript_id gff_transcript_id
        protein_id cds_fasta_id canonical cds_length protein_length cds_status representative_status selection_rule
        quality_reasons canonical_review""",
    "representative/representative_selection_audit": """species gene_id transcript_id gff_transcript_id protein_id
        canonical cds_length cds_status quality_reasons decision""",
    "representative/representative_sequence_dedup": """species sequence_sha256 unique_fasta_id gene_id transcript_id protein_id
        representative_group_size""",
}
SUMMARY_ZERO_FIELDS = """mapped coding_without_protein noncoding_without_protein unresolved_gene_parent
    annotated_incomplete_transcripts transcripts_with_cds_without_protein phase01_relationship_difference
    mismatch not_comparable invalid complete valid_partial no_valid_representative
    official_canonical longest_complete_cds longest_valid_cds""".split()


def write_inventory_summary(path, rows):
    fields = list(dict.fromkeys(chain.from_iterable(row.keys() for row in rows))) + [
        key for key in SUMMARY_ZERO_FIELDS if not any(key in row for row in rows)]
    write_tsv(path, fields, ({k: row.get(k, 0) for k in fields} for row in rows))


def fasta_row(handle, identifier, sequence):
    handle.write(f">{identifier}\n{sequence.decode()}\n")


def profile(values):
    if not values:
        return {k: 0 for k in ("mean", "median", "p90", "p95", "max")}
    ordered = sorted(values)
    return dict(mean=round(mean(values), 6), median=median(values), p90=ordered[ceil(.90*len(values))-1],
                p95=ordered[ceil(.95*len(values))-1], max=ordered[-1])


def audit_species(sid, files, config, tables, fastas, historical_mapping=None):
    genes, txs = read_gff(ROOT / files["gff3"])
    proteins = read_proteins(ROOT / files["protein"])
    links, orphans = read_links(genes, txs, proteins)
    official = {r["protein_fasta_id"]: (r["gene_id"], r["gff_transcript_id"], r["cds_fasta_id"])
                for r in tsv(historical_mapping)
                if r["protein_fasta_id"] != "NA"} if historical_mapping else {}
    by_transcript_id = defaultdict(list)
    for tx in txs.values():
        by_transcript_id[tx.id].append(tx.raw_id)
    cds_by_tx, cds_ids, cds_conflicts, cds_orphans = {}, {}, set(), []
    for header, seq in fasta_records(ROOT / files["cds"]):
        tid = header_value(header, "transcript") or header[0]
        candidates = by_transcript_id.get(tid, [])
        if len(candidates) != 1:
            cds_orphans.append(header[0])
            continue
        raw_id = candidates[0]
        tx = txs[raw_id]
        fasta_gene = header_value(header, "gene")
        if fasta_gene and fasta_gene not in {genes[p][0] for p in tx.parents if p in genes}:
            cds_orphans.append(header[0])
            continue
        if raw_id in cds_by_tx:
            cds_conflicts.add(raw_id)
        else:
            cds_by_tx[raw_id], cds_ids[raw_id] = seq, header[0]
    coding = {gid: raw for raw, (gid, biotype) in genes.items() if biotype in config["coding_biotypes"]}
    tx_count, coding_tx_count, tx_types, qc, statuses = (Counter() for _ in range(5))
    by_gene, protein_rows, canonical_by_gene = defaultdict(list), {}, defaultdict(list)
    emit = lambda key, row: tables[key].writerow({"species": sid} | row)
    for raw_id, tx in txs.items():
        tx_types[(tx.kind, tx.biotype, tx.sources)] += 1
        canonical = bool(set(config["canonical_tags"]) & set(tx.tags))
        member_pids = sorted(links[raw_id])
        is_coding = tx.biotype in config["coding_biotypes"] or tx.first_segment is not None or bool(member_pids)
        parents = tx.parents or ("",)
        map_state = ("mapped" if member_pids else "coding_without_protein" if is_coding else "noncoding_without_protein")
        if not all(p in genes for p in parents):
            map_state = "unresolved_gene_parent"
        qc[map_state] += 1
        if canonical:
            qc["canonical_transcripts"] += 1
            qc["canonical_coding_transcripts"] += is_coding
        if tx.annotation_flags:
            qc["annotated_incomplete_transcripts"] += 1
        if not member_pids and cds_by_tx.get(raw_id):
            qc["transcripts_with_cds_without_protein"] += 1
        for parent in parents:
            gid = genes.get(parent, ("", ""))[0]
            if gid:
                tx_count[gid] += 1
                if is_coding:
                    coding_tx_count[gid] += 1
                    coding.setdefault(gid, parent)
                if canonical:
                    canonical_by_gene[gid].append(raw_id)
            for pid in member_pids or [""]:
                mapping = dict(gene_id=gid, gff_gene_id=parent, transcript_id=tx.id, gff_transcript_id=raw_id,
                               protein_id=pid, cds_fasta_id=cds_ids.get(raw_id, ""))
                emit("inventory/gene_transcript_mapping", mapping | dict(
                    gff_protein_ids=";".join(sorted(tx.proteins)),
                    protein_id_source="GFF3_and_header" if pid in tx.proteins and tx.id in proteins[pid].transcripts else
                                      "GFF3" if pid in tx.proteins else "FASTA_header" if pid else "",
                    transcript_biotype=tx.biotype, transcript_feature=tx.kind, annotation_source=tx.sources,
                    tags=";".join(tx.tags), annotation_flags=";".join(sorted(tx.annotation_flags)),
                    canonical=canonical, mapping_status=map_state))
                if not pid:
                    continue
                if pid in protein_rows:
                    raise ValueError(f"蛋白对应多条基因关联：{sid}/{pid}")
                if historical_mapping and official.get(pid) != (gid, raw_id, mapping["cds_fasta_id"]):
                    qc["phase01_relationship_difference"] += 1
                stats = translation(cds_by_tx.get(raw_id, b""), proteins[pid].seq, tx, config)
                if raw_id in cds_conflicts:
                    stats["cds_status"] = "invalid"
                    stats["quality_reasons"] += ";duplicate_cds_link"
                row = mapping | stats | dict(canonical=canonical)
                protein_rows[pid] = row
                by_gene[gid].append(row)
                emit("inventory/translation_consistency", {k: row[k] for k in SCHEMAS["inventory/translation_consistency"].split()
                                                           if k != "species"})
                statuses[stats["translation_status"]] += 1
                statuses[stats["cds_status"]] += 1
                qc["short_proteins"] += stats["short_protein"]
                qc["proteins_with_uncertain_residues"] += bool(stats["uncertain_residues"])
                qc["cds_with_internal_stops"] += bool(stats["cds_internal_stops"])
                qc["proteins_with_internal_stops"] += bool(stats["protein_internal_stops"])
                qc["cds_without_atg"] += not stats["start_is_atg"]
                qc["cds_without_in_frame_stop"] += not stats["terminal_stop"]
                qc["cds_with_remainder"] += bool(stats["frame_remainder"])
    for pid, issue in orphans.items():
        protein = proteins[pid]
        emit("inventory/gene_transcript_mapping", dict(protein_id=pid, mapping_status=issue, protein_id_source="FASTA",
             transcript_id=";".join(sorted(protein.transcripts)), gene_id=";".join(sorted(protein.genes))))
    for cid in cds_orphans:
        emit("inventory/gene_transcript_mapping", dict(cds_fasta_id=cid, mapping_status="unresolved_cds_link"))

    groups = deduplicate(proteins)
    hash_by_id = {pid: key for key, pids in groups.items() for pid in pids}
    within, pairs, near = sequence_statistics(by_gene, proteins, hash_by_id)
    cross_groups = cross_excess = 0
    for key, pids in groups.items():
        gene_set = {protein_rows[p]["gene_id"] for p in pids if p in protein_rows}
        same_gene = within[key] > 0
        cross_gene = len(gene_set) > 1
        cross_groups += cross_gene
        cross_excess += max(0, len(gene_set) - 1)
        unique_id = f"{sid}|{key}"
        fasta_row(fastas["unique"], unique_id, proteins[pids[0]].seq)
        for pid in pids:
            row = protein_rows.get(pid, {})
            emit("inventory/protein_sequence_dedup", dict(sequence_sha256=key, unique_fasta_id=unique_id, protein_id=pid,
                 transcript_id=row.get("transcript_id", ""), gff_transcript_id=row.get("gff_transcript_id", ""),
                 gene_id=row.get("gene_id", ""), group_proteins=len(pids), group_genes=len(gene_set),
                 same_gene_duplicate=same_gene, cross_gene_duplicate=cross_gene, fasta_records=proteins[pid].records,
                 mapping_status=orphans.get(pid, "mapped")))

    rep_counts, rep_by_hash = Counter(), defaultdict(list)
    for gid, raw_gene in sorted(coding.items()):
        options = by_gene.get(gid, [])
        winner, rule = choose(options)
        rep_counts[rule] += 1
        fields = SCHEMAS["representative/representative_transcripts"].split()
        inputs = {k: winner[k] for k in fields if winner and k in winner}
        canon = canonical_by_gene.get(gid, [])
        mapped_canon = [r for r in options if r["canonical"]]
        notes = [f"{r['protein_id']}:{r['quality_reasons']}" for r in mapped_canon if r is not winner]
        notes.extend(f"{t}:no_mapped_protein" for t in canon if t not in {r["gff_transcript_id"] for r in mapped_canon})
        status = "no_valid_representative" if winner is None else "provisional" if rule == "longest_valid_cds" else "complete"
        rep = inputs | dict(gene_id=gid, gff_gene_id=raw_gene, representative_status=status,
                            selection_rule=rule, canonical_review=";".join(notes))
        emit("representative/representative_transcripts", rep)
        if winner:
            pid = winner["protein_id"]
            fasta_row(fastas["representative"], f"{sid}|{pid}", proteins[pid].seq)
            rep_by_hash[hash_by_id[pid]].append(rep)
        audit_fields = SCHEMAS["representative/representative_selection_audit"].split()
        for row in options:
            decision = "selected" if row is winner else "invalid" if row["cds_status"] == "invalid" else "ranked_lower"
            emit("representative/representative_selection_audit", {k: row[k] for k in audit_fields if k in row}
                 | {"decision": decision})
        for txid in canon:
            if txid not in {r["gff_transcript_id"] for r in mapped_canon}:
                emit("representative/representative_selection_audit", dict(gene_id=gid, gff_transcript_id=txid,
                     transcript_id=txs[txid].id, canonical=True, quality_reasons="no_mapped_protein", decision="invalid"))
    for key, rows in rep_by_hash.items():
        for row in rows:
            emit("representative/representative_sequence_dedup", {k: row[k] for k in ("gene_id", "transcript_id", "protein_id")}
                 | dict(sequence_sha256=key, unique_fasta_id=f"{sid}|{key}", representative_group_size=len(rows)))

    profiles = {}
    for population, gene_ids in (("all_gff_genes", {r[0] for r in genes.values()}), ("coding_genes", coding)):
        for measure, values in (("transcripts", [tx_count[g] for g in gene_ids]),
                                ("coding_transcripts", [coding_tx_count[g] for g in gene_ids]),
                                ("proteins", [len(by_gene[g]) for g in gene_ids])):
            for count, frequency in sorted(Counter(values).items()):
                emit("inventory/isoform_count_distribution", dict(population=population, measure=measure,
                                                                 isoforms=count, gene_count=frequency))
            profiles.update({f"{population}_{measure}_{k}": v for k, v in profile(values).items()})
    max_count = max(map(len, by_gene.values()), default=0)
    print(f"{sid} 审计完成，{len(txs):,} 转录本、{len(proteins):,} 蛋白 ID、{len(coding):,} 编码座", flush=True)
    summary = dict(species=sid, gff_genes=len(genes), gff_transcripts=len(txs), coding_genes=len(coding),
                   genes_with_mapped_protein=sum(bool(options) for options in by_gene.values()),
                   protein_ids=len(proteins), protein_records=sum(p.records for p in proteins.values()),
                   duplicate_protein_ids=sum(p.records > 1 for p in proteins.values()), orphan_proteins=len(orphans),
                   phase01_only_protein_links=len(official.keys() - protein_rows.keys()), cds_linked=len(cds_by_tx),
                   cds_link_conflicts=len(cds_conflicts), cds_unlinked=len(cds_orphans),
                   max_protein_gene_ids=";".join(g for g, rs in by_gene.items() if len(rs) == max_count))
    dedup = dict(species=sid, unique_sequences=len(groups), duplicate_groups=sum(len(v) > 1 for v in groups.values()),
                 redundant_proteins=len(proteins) - len(groups), within_gene_groups=sum(v > 0 for v in within.values()),
                 within_gene_redundant=sum(within.values()), cross_gene_groups=cross_groups, cross_gene_redundant=cross_excess,
                 near_within_gene_distinct_pairs=near, compared_within_gene_distinct_pairs=pairs,
                 representative_unique_sequences=len(rep_by_hash))
    return summary | dict(qc) | dict(statuses) | dict(rep_counts) | profiles, dedup, [
        dict(species=sid, feature=k, biotype=b, source=s, count=n) for (k, b, s), n in sorted(tx_types.items())]


def run(materials, destination=OUT, configuration=OUT / "config/transcript_selection.yaml", historical=False):
    config = yaml.safe_load(configuration.read_bytes())
    with ExitStack() as stack:
        tables = {}
        for key, fields in SCHEMAS.items():
            path = destination / f"{key}.tsv"
            path.parent.mkdir(parents=True, exist_ok=True)
            writer = csv.DictWriter(stack.enter_context(path.open("w", newline="", encoding="utf-8")),
                                    fields.split(), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            tables[key] = writer
        fastas = {key: stack.enter_context((destination / location).open("w", encoding="ascii", newline="\n"))
                  for key, location in (("unique", "inventory/unique_proteins.fasta"),
                                        ("representative", "representative/representative_proteins.fasta"))}
        results = [audit_species(sid, files, config, tables, fastas,
                                 ROOT / f"database/genomes/{sid}/processed/gene_transcript_protein.tsv" if historical else None)
                   for sid, files in materials.items()]
    write_inventory_summary(destination / "inventory/transcript_inventory.tsv", [r[0] for r in results])
    for name, rows in zip(("dedup_summary", "transcript_biotypes"),
                          ([r[1] for r in results], list(chain.from_iterable(r[2] for r in results))),
                          strict=True):
        fields = list(dict.fromkeys(key for row in rows for key in row))
        write_tsv(destination / f"inventory/{name}.tsv", fields, ({k: row.get(k, 0) for k in fields} for row in rows))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--species")
    for kind in ("gff3", "cds", "protein", "output", "config"):
        parser.add_argument(f"--{kind}", type=Path)
    args = parser.parse_args()
    if any((args.species, args.gff3, args.cds, args.protein, args.output)):
        if not all((args.species, args.gff3, args.cds, args.protein, args.output)):
            parser.error("自定义输入须提供 --species、--gff3、--cds、--protein 和 --output")
        run({args.species: {kind: getattr(args, kind).resolve() for kind in ("gff3", "cds", "protein")}},
            args.output, args.config or OUT / "config/transcript_selection.yaml")
    else:
        run({sid: entry["files"] for sid, entry in sources().items()},
            configuration=args.config or OUT / "config/transcript_selection.yaml", historical=True)
