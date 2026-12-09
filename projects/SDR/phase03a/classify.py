"""重放 v0.3 判定并保留并集、全部相关异构体及反例证据。"""
from collections import Counter, defaultdict
import json
import re

from search import B, C, OUT, ROOT, RUN, RULES, fasta_records, proteome, table, write_tsv
from common import compression_open, read_tsv
from families.build_reference_catalog import write_fasta
from families.classify_candidates import group, sequence_integrity
from families.inputs import fasta
from families.run_blast_search import run_blast
from phase02b_benchmark import ADMITTED, classify_protein, pfam_id
from phase02b_phylogeny import apply_phylogeny
from review import decision, summarize
from screen import pfam, reference
from methods import joined
from validate_genomes import attributes, compare_translation
from phase02b_benchmark import old_rows


def emit(name, rows, fields=None):
    rows = list(rows)
    write_tsv(OUT / name, fields or list(rows[0]), rows)


def paths():
    return {r["role"]: ROOT / r["path"] for r in table(OUT / "Ta_SDR_input_audit.tsv")}


def gff_positions(gff):
    genes, transcripts = {}, {}
    with compression_open(gff) as handle:
        for raw in handle:
            if raw.startswith(b"#"):
                continue
            chrom, _, feature, low, high, _, strand, _, at = raw.decode().rstrip("\r\n").split("\t")
            if feature not in {"gene", "mRNA", "pseudogene", "transcript"}:
                continue
            info = attributes(at)
            ident = info["ID"].split(":", 1)[-1]
            record = dict(seqid=chrom, start=int(low), end=int(high), strand=strand, gff_id=info["ID"])
            target = genes if feature in {"gene", "pseudogene"} else transcripts
            if ident in target:
                raise ValueError(f"GFF3 位置 ID 重复：{ident}")
            target[ident] = record
    return genes, transcripts


def load_blast(path):
    for r in table(path):
        for key in ("pident", "bitscore", "evalue", "query_coverage", "target_coverage"):
            r[key] = float(r[key])
        for key in ("length", "sstart", "send", "qstart", "qend", "qlen", "slen"):
            r[key] = int(r[key])
        r["passed"] = r["passed"] == "True"
        yield r


def top_fields(rows, prefix, metadata):
    best = max(rows, key=lambda r: (r["bitscore"], -r["evalue"], r["query_id"]), default={})
    query = best.get("query_id", "NA")
    meta = metadata.get(query, {})
    return {prefix + "_" + key: best.get(key, "NA") for key in
            ("query_id", "bitscore", "evalue", "pident", "query_coverage", "target_coverage", "sstart", "send")} | {
                prefix + "_family": meta.get("family", "NA"), prefix + "_label": meta.get("label", "NA")}


def evidence():
    inputs = paths()
    seqs, relations = proteome(inputs)
    genes, transcripts = gff_positions(inputs["gff3"])
    for r in relations.values():
        gene, transcript = genes[r["gene_id"]], transcripts[r["transcript_id"]]
        if (gene["seqid"], transcript["seqid"], gene["strand"], gene["gff_id"], transcript["gff_id"]) != (
                r["seqid"], r["seqid"], transcript["strand"], r["gff_gene_id"], r["gff_transcript_id"]):
            raise ValueError(f"GFF3 位置与映射不符：{r['protein_fasta_id']}")
    all_pf, aux, family, old = (old_rows(RUN / f"{name}.tsv") for name in ("multi", "far", "family", "old_hmm"))
    sensitivity = old_rows(RUN / "pfam_sensitivity_ga.tsv")
    existing = {(r["protein_id"], r["model"], r["protein_from"], r["protein_to"]) for r in all_pf if r["passed"]}
    for r in sensitivity:
        if (r["protein_id"], r["model"], r["protein_from"], r["protein_to"]) not in existing:
            all_pf.append(r)
    pos = group(load_blast(RUN / "expanded_blast/blast.tsv"))
    neg = group(load_blast(RUN / "negative_blast/blast.tsv"))
    pf_meta = pfam()
    model_policy = read_tsv(OUT / "Ta_SDR_model_policy.tsv")
    family_ids = {r["model"]: r["family"] for r in model_policy}
    c_separated = {r["model"] for r in model_policy if r["phase02c_status"] == "separated_in_development"}
    discovery = defaultdict(set)
    for r in all_pf:
        if pf_meta[pfam_id(r)]["role"] != "confounder":
            discovery[r["protein_id"]].add("pfam_ga" if r["passed"] else "pfam_reported")
    for r in aux:
        discovery[r["protein_id"]].add("far_component_ga" if r["passed"] else "far_component_reported")
    for data, label in ((family, "family_hmm"), (old, "legacy_hmm")):
        for r in data:
            discovery[r["protein_id"]].add(label + ("_cutoff" if r["passed"] else "_reported"))
    for pid, hsps in pos.items():
        discovery[pid].add("expanded_blast_reported")
        if any(h["pident"] >= RULES["homology_identity"] and
               min(h["target_coverage"], h["query_coverage"]) >= RULES["homology_reciprocal_coverage"] for h in hsps):
            discovery[pid].add("expanded_blast_homology")
    candidates = {relations[pid]["gene_id"] for pid in discovery}
    relevant = {p: r for p, r in relations.items() if r["gene_id"] in candidates}
    panel = read_tsv(C / "benchmark/hard_negative_panel.tsv")
    sequence_by_control = dict(fasta(C / "runs/panel_sequences.fasta"))
    import hashlib
    queries = {}
    for r in panel:
        pid = r["panel_id"]
        seq = sequence_by_control[pid]
        if hashlib.sha256(seq.encode()).hexdigest() != r["sequence_hash"]:
            raise ValueError(f"困难阴性参考的序列校验不符：{pid}")
        if r["representative"] == "True":
            queries[pid] = seq
    support_dir = RUN / "hard_negative"
    support_dir.mkdir(exist_ok=True)
    extra_hits, commands = run_blast(ROOT, {p: seqs[p].rstrip("*") for p in relevant},
                                     queries, support_dir, RULES)
    (support_dir / "commands.json").write_text(json.dumps(commands, indent=2), encoding="utf-8")
    supplemental = group(extra_hits)
    refs, ref_sequences = reference()
    metadata = {r["reference_id"]: r for r in refs}
    pf_by, fam_by = group(all_pf + aux), group(family)
    wanted_cds = {r["cds_fasta_id"] for r in relevant.values()}
    cds = {header[0]: raw for header, raw in fasta_records(inputs["cds"]) if header[0] in wanted_cds}
    direct, rows = {}, {}
    for pid, r in relevant.items():
        seq = seqs[pid].removesuffix("*")
        row = classify_protein(seq, pf_by[pid], fam_by[pid], pos[pid] + neg[pid], pf_meta, family_ids, metadata, RULES)
        row.update(scope="Ta", protein_id=pid, gene_id=r["gene_id"], transcript_id=r["transcript_id"],
                   cds_fasta_id=r["cds_fasta_id"], translation_status=r["translation_status"],
                   translation_recomputed=compare_translation(cds[r["cds_fasta_id"]], seqs[pid].encode(),
                        partial=r["translation_status"] == "partial", seqid=r["seqid"]),
                   integrity=sequence_integrity(seq, r),
                   phylogeny_status="NA", phylogeny_family="NA", phylogeny_support="NA",
                   improved_combined=row["status"] in ADMITTED, improved_phylogeny=row["status"] in ADMITTED,
                   gff_transcript_id=r["gff_transcript_id"], gff_protein_id=r["gff_protein_id"],
                   **{k: transcripts[r["transcript_id"]][k] for k in ("seqid", "start", "end", "strand")})
        if row["translation_recomputed"] != row["translation_status"]:
            raise ValueError(f"重算翻译与 Phase 01 不符：{pid}")
        if row["far_architecture"]:
            discovery[pid].add("far_pair")
        row["c_separated_hmms"] = joined(h["model"] for h in fam_by[pid] if h["passed"] and h["model"] in c_separated)
        row["discovery_routes"] = joined(discovery.get(pid, ()))
        row["direct_candidate"] = pid in discovery
        row["observed_domains"] = ";".join(
            f"{h['model']}:{h['protein_from']}-{h['protein_to']}:{h['domain_bits']:.1f}:{'pass' if h['passed'] else 'report'}"
            for h in sorted(pf_by[pid], key=lambda h: (h["protein_from"], h["model"]))) or "NA"
        row.update(top_fields(pos[pid], "best_positive", metadata) | top_fields(neg[pid], "best_negative", metadata) |
                   top_fields(supplemental[pid], "best_hard_negative", {}))
        if pid in discovery:
            direct[pid] = row
        rows[pid] = row
    apply_phylogeny(ROOT, OUT, "Ta", direct, {p: seqs[p].removesuffix("*") for p in direct},
                    {p: pos[p] + neg[p] for p in direct}, refs, ref_sequences, RULES)
    loci = list(summarize(direct.values()))
    groups = group(rows.values(), "gene_id")
    ref_loci = defaultdict(set)
    for row in direct.values():
        if row["positive_query"] != "NA":
            ref_loci[row["positive_query"]].add(row["gene_id"])
    for row in rows.values():
        d = decision(row)
        row["identity_status"] = d["identity_status"] if row["direct_candidate"] else "not_candidate"
        row["family_call"] = d["family_call"] if row["direct_candidate"] else "NA"
        row["family_confidence"] = ("unassigned" if row["family_call"] == "NA" else
            "convergent" if (row["far_architecture"] and row["family_call"] == "SDR117E") or (
                row["c_separated_hmms"] != "NA" and row["positive_query"] != "NA" and
                metadata[row["positive_query"]]["family"] == row["family_call"] and
                any(family_ids[m] == row["family_call"] for m in row["c_separated_hmms"].split(";")))
            else "provisional")
        row["catalytic_evidence"] = "motifs_observed" if row["motif_cofactor"] is True and row["motif_catalytic"] is True else (
            "motifs_partly_observed" if True in (row["motif_cofactor"], row["motif_catalytic"]) else
            "classical_patterns_not_observed" if row["motif_cofactor"] is False else "not_assessed")
        row["experimental_activity"] = "not_verified_for_wheat_locus"
        row["positive_reference_locus_count"] = len(ref_loci.get(row["positive_query"], ()))
        row["internal_stop_count"] = seqs[row["protein_id"]].removesuffix("*").count("*")
        row["partial_domain_flag"] = any(h["passed"] and pf_meta.get(pfam_id(h), {}).get("role") == "core"
                    and h["hmm_coverage"] < RULES["core_hmm_coverage"] for h in pf_by[row["protein_id"]])
        # 截短标记要求同源 HSP 覆盖候选蛋白的大部分，并核对核心域。
        best = max(pos[row["protein_id"]], key=lambda h: h["bitscore"], default={})
        row["reference_truncation_flag"] = bool(best and
            best["pident"] >= RULES["homology_identity"] and best["target_coverage"] >= 0.75 and
            0.25 <= best["query_coverage"] < 0.60 and best["slen"] / best["qlen"] < 0.60 and
            row["core_pfam"] != "NA")
        structural = [h for h in pf_by[row["protein_id"]] if h["passed"]]
        sdr = [h for h in structural if pf_meta.get(pfam_id(h), {}).get("role") == "core"]
        competitors = [h for h in structural if pf_meta.get(pfam_id(h), {}).get("role") == "confounder"]
        row["possible_fusion_flag"] = any(a["protein_to"] < b["protein_from"] or b["protein_to"] < a["protein_from"]
                    for a in sdr for b in competitors)
        row["extra_region_flag"] = bool(best and best["pident"] >= RULES["homology_identity"] and
                    best["query_coverage"] >= 0.70 and best["target_coverage"] < 0.50 and
                    best["slen"] / best["qlen"] > 1.75 and sdr and not row["far_architecture"])
    for locus in loci:
        gid = locus["gene_id"]
        rs = groups[gid]
        accepted = [r for r in rs if r["identity_status"] in ADMITTED]
        representative = rows[locus["representative_protein"]]
        locus.update(genes[gid], candidate_discovery=True, protein_isoforms=len(rs),
                     hit_isoforms=sum(r["direct_candidate"] for r in rs), admitted_isoforms=len(accepted),
                     all_protein_ids=joined(r["protein_id"] for r in rs),
                     all_transcript_ids=joined(r["transcript_id"] for r in rs),
                     discovery_routes=joined(route for r in rs for route in r["discovery_routes"].split(";")),
                     family_confidence="unassigned" if locus["family_call"] == "NA" else (
                         "convergent" if any(r["family_call"] == locus["family_call"] and
                                             r["family_confidence"] == "convergent" for r in accepted) else "provisional"),
                     catalytic_evidence=representative["catalytic_evidence"],
                     experimental_activity=representative["experimental_activity"],
                     review_required=locus["identity_status"] == "ambiguous" or locus["review_required"] or
                     any(r["reference_truncation_flag"] or r["possible_fusion_flag"] or r["extra_region_flag"] for r in rs))
    write_tsv(RUN / "all_search_candidates.tsv", ["protein_id"], (dict(protein_id=p) for p in sorted(direct)))
    emit("Ta_SDR_member_evidence.tsv", rows.values())
    emit("Ta_SDR_candidate_union.tsv", loci, """gene_id seqid start end strand discovery_routes representative_protein
         hit_isoforms protein_isoforms protein_ids all_protein_ids identity_status""".split())
    emit("Ta_SDR_final_classification.tsv", loci)
    emit("Ta_SDR_isoform_summary.tsv", loci, """gene_id seqid protein_isoforms hit_isoforms admitted_isoforms all_protein_ids
         all_transcript_ids representative_protein identity_status family_call review_required""".split())
    ambig = {gid for gid, rs in groups.items() if any(r["identity_status"] == "ambiguous" for r in rs)}
    locus_by_gene = {r["gene_id"]: r for r in loci}
    ambiguous = [r | {"locus_status": locus_by_gene[r["gene_id"]]["identity_status"]} for r in rows.values()
                 if r["gene_id"] in ambig and r["identity_status"] == "ambiguous"]
    emit("Ta_SDR_ambiguous_members.tsv", ambiguous, [*next(iter(rows.values())), "locus_status"])
    rejected = [r for r in loci if r["identity_status"] == "rejected"]
    emit("Ta_SDR_rejected_members.tsv", rejected, list(loci[0]))
    write_fasta(OUT / "Ta_SDR_candidate_proteins.fasta", ((p, seqs[p]) for p in sorted(direct)))
    write_fasta(OUT / "Ta_SDR_ambiguous_proteins.fasta", ((r["protein_id"], seqs[r["protein_id"]]) for r in ambiguous))
    print("基因座暂定分类", Counter(r["identity_status"] for r in loci), "候选蛋白", len(direct), flush=True)


if __name__ == "__main__":
    evidence()
