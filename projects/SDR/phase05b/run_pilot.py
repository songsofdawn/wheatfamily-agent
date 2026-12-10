"""运行 Phase 05B-1 的四座先导及一个未定位技术对照。"""

from pathlib import Path
import json
import subprocess
import sys

import Bio
import yaml

from pilot_inputs import (
    B2, CONFIG, COORDS, EVIDENCE, GENOME_STATS, MANIFEST, MAPPING, OUT, ROOT, SDR, STRICT, TARGETS,
    TREE, main_chromosome, rows, sha_file, sha_text, validated_sources, write_rows,
)
from pilot_sequences import (
    ARCHIVED_SCREEN, SCORES, archive_lookup, audit_motifs, compare_isoforms, mapping_hash, reconcile, tree_assets,
)
from pilot_structure import compare_coordinates, denominators, inspect_species

DUPLICATION = SDR / "phase04d/03_duplication"
ARCHIVED_DISTANCE = DUPLICATION / "focal_protein_and_tree_distances.tsv"
ARCHIVED_SPLITS = DUPLICATION / "focal_tree_supported_splits.tsv"


def archive_inputs(receipt):
    run_assets = {}
    for folder in (B2, TREE.parent.parent):
        with (folder / "run_manifest.json").open(encoding="utf-8") as handle:
            run_assets.update({name: item["sha256"] for name, item in json.load(handle)["artifacts"].items()})
    with (B2 / "datasets/dataset_manifest.json").open(encoding="utf-8") as handle:
        run_assets.update({item["path"]: item["sha256"] for item in json.load(handle)["datasets"].values()})
    for phase in ("phase04d", "phase04e"):
        run_assets.update((row["path"], row["sha256"]) for row in rows(SDR / phase / "sha256_manifest.tsv"))
    paths = (MANIFEST, CONFIG, GENOME_STATS, STRICT, MAPPING, EVIDENCE, COORDS, ARCHIVED_DISTANCE, ARCHIVED_SPLITS, ARCHIVED_SCREEN,
             B2 / "run_manifest.json", B2 / "datasets/dataset_manifest.json", TREE.parent.parent / "run_manifest.json",
             SDR / "phase04d/sha256_manifest.tsv", SDR / "phase04e/sha256_manifest.tsv",
             SDR / "phase03c/analyze_trees.py", SDR / "phase04d/duplication.py",
             Path("scripts/validate_genomes.py"), Path("scripts/common.py"), Path("scripts/download_genomes.py"),
             *(TREE / name for name in ("members.tsv", "input.fasta", "alignment.fasta", "ml.treefile",
                                        "motif_occurrences.tsv", "branch_support.tsv")),
             *(Path(f"database/genomes/{name}/metadata/sequence_report.txt") for name in ("Ta", "Td")))
    reports = {row["local_path"]: row for row in rows("database/metadata/assembly_reports.tsv")}
    for path in (*paths, Path("database/metadata/assembly_reports.tsv")):
        digest = sha_file(path)
        report = reports.get(path.as_posix(), {})
        expected = run_assets.get(path.as_posix()) or report.get("local_sha256") or "NA"
        if expected not in {"NA", digest}:
            raise ValueError(f"历史结果哈希不一致 {path}")
        receipt.append(dict(path=path.as_posix(), role="archived_input", species=report.get("species_id", "NA"),
                            assembly=report.get("assembly_accession", "NA"), annotation="NA", release="NA",
                            source=report.get("download_url", "local_repository"), bytes=path.stat().st_size,
                            sha256=digest, archive_sha256=expected))
    write_rows("input_manifest.tsv", receipt)


def audit_locus(base, models, sequence_map, tree_row, model_length):
    by_tid = {model["structure"]["transcript_id"]: model for model in models}
    evidence = by_tid[base["evidence_transcript_id"]]
    representative = by_tid[base["representative_transcript_id"]]
    es, rs = evidence["structure"], representative["structure"]
    frozen_ids = (base["evidence_protein_id"], base["evidence_cds_id"], base["representative_protein_id"])
    observed = (es["protein_fasta_id"], es["cds_fasta_id"], rs["protein_fasta_id"])
    id_pass = frozen_ids == observed and all(model["structure"]["id_check"] for model in models)
    expected_count = int(base["isoform_count"])
    assembly = base["assembly_version"]
    e_hash = mapping_hash(sequence_map, evidence, required=True)
    cds_hash = mapping_hash(sequence_map, evidence, cds=True, required=True)
    r_hash = mapping_hash(sequence_map, representative, required=True)
    prior_coords = compare_coordinates(base, models)
    gff_chromosome = es["chromosome"]
    bounds = all(model["structure"]["coordinate_check"] for model in models)
    mapping_ok = (id_pass and bounds and e_hash and cds_hash and r_hash and gff_chromosome == base["chromosome"]
                  and (es["gene_start"], es["gene_end"], es["strand"]) == (int(base["start"]), int(base["end"]), base["strand"])
                  and len(models) == expected_count == len(by_tid)
                  and prior_coords is not False)
    tree_reconciled = tree_row is None or tree_row["status"] in {"MATCH", "historical_tree_isoform_differs"}
    mapping = dict(species_id=base["species_id"], stable_locus_key=base["stable_locus_key"], gene_id=base["gene_id"],
                   assembly_version=assembly, annotation_version=base["annotation_version"], family=base["SDR_family"],
                   role="focal" if tree_row else "unplaced_edge_control", gff_gene_id=es["gff_gene_id"],
                   chromosome=gff_chromosome, subgenome=base["subgenome"], seqid_span_bp=model_length,
                   gene_start=es["gene_start"], gene_end=es["gene_end"], strand=es["strand"],
                   expected_isoforms=expected_count, observed_isoforms=len(models),
                   evidence_transcript_id=base["evidence_transcript_id"], evidence_protein_id=base["evidence_protein_id"],
                   evidence_cds_id=base["evidence_cds_id"], evidence_gff_transcript_id=es["gff_transcript_id"],
                   evidence_sequence_sha256=sha_text(evidence["protein"]), evidence_protein_mapping_hash=e_hash,
                   evidence_cds_mapping_hash=cds_hash, representative_transcript_id=base["representative_transcript_id"],
                   representative_protein_id=base["representative_protein_id"],
                   representative_cds_id=rs["cds_fasta_id"], representative_gff_transcript_id=rs["gff_transcript_id"],
                   representative_sequence_sha256=sha_text(representative["protein"]), representative_protein_mapping_hash=r_hash,
                   tree_original_id=tree_row["original_id"] if tree_row else "NA",
                   tree_transcript_id=tree_row["tree_transcript_id"] if tree_row else "NA",
                   tree_tip_id=tree_row["tip_id"] if tree_row else "NA",
                   tree_gff_transcript_id=tree_row["gff_transcript_id"] if tree_row else "NA",
                   tree_sequence_sha256=tree_row["sequence_sha256"] if tree_row else "NA",
                   historical_04e_coordinates_match=prior_coords, mapping_pass=mapping_ok,
                   source_gff3=es["source_gff3"], source_frozen=STRICT.as_posix())
    counts = dict(phase_pass=sum(model["reconstruction"]["phase_continuous"] for model in models),
                  exact_cds=sum(model["reconstruction"]["exact_cds"] for model in models),
                  exact_protein=sum(model["translation"]["exact_protein"] for model in models),
                  exact_official_translation=sum(model["translation"]["official_cds_translation_match"] for model in models),
                  internal_stop_models=sum(bool(model["translation"]["internal_stop_count"] not in {0, "NA"}) for model in models),
                  complete_start_stop=sum(model["structure"]["completeness"] == "complete_start_stop" for model in models))
    check_fields = ("phase_pass", "exact_cds", "exact_protein", "exact_official_translation")
    primary_intact = all(model["structure"]["completeness"] == "complete_start_stop" for model in (evidence, representative))
    good = (mapping_ok and tree_reconciled and primary_intact and not counts["internal_stop_models"]
            and all(counts[key] == len(models) for key in check_fields))
    summary = dict(species_id=base["species_id"], stable_locus_key=base["stable_locus_key"],
                   gene_id=base["gene_id"], role=mapping["role"], chromosome=gff_chromosome, strand=es["strand"],
                   observed_isoforms=len(models), **counts,
                   coordinate_id_check=mapping_ok, tree_status=tree_row["status"] if tree_row else "not_in_focal_tree",
                   status="PASS" if good else "REVIEW")
    return mapping, summary


def main():
    if Path.cwd() != ROOT:
        raise SystemExit("请从仓库根目录运行先导。")
    wanted = {(name, gene) for name, genes in TARGETS.items() for gene in genes}
    targets = {(row["species_id"], row["gene_id"]): row for row in rows(STRICT)
               if (row["species_id"], row["gene_id"]) in wanted}
    if targets.keys() != wanted:
        raise ValueError("冻结目标座不完整")
    focus = {row["stable_locus_key"] for row in targets.values() if row["species_id"] != "Tu"}
    target_keys = {row["stable_locus_key"] for row in targets.values()}
    evidence = {row["transcript_id"]: row for row in rows(EVIDENCE) if row["stable_locus_key"] in target_keys}
    seq_map, archived_motifs = archive_lookup(target_keys, {row["protein_id"] for row in evidence.values()})
    prior_models = {(row["species"], row["gene_id"]): row for row in rows(ARCHIVED_SCREEN)
                    if (row["species"], row["gene_id"]) in wanted}
    members, raw, alignment, tips = tree_assets(focus)
    config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    sources, receipt = validated_sources()
    archive_inputs(receipt)
    all_models, mappings, summaries, tree_rows, domain_rows, denominator_rows = {}, [], [], [], [], []
    for species, source in sources.items():
        selected = [targets[(species, gene)] for gene in TARGETS[species]]
        models, lengths, coding, genes, included = inspect_species(species, source, selected, evidence)
        chroms = [main_chromosome(str(chrom)) for chrom in config[species]["main_chromosomes"]]
        all_models.update(models)
        if species != "Tu":
            denominator_rows.extend(denominators(species, source, lengths, coding, genes, included, chroms, selected))
        for row in selected:
            gene, key = row["gene_id"], row["stable_locus_key"]
            subset = models[gene]
            tree_row = None
            if key in members:
                by_tid = {model["structure"]["transcript_id"]: model for model in subset}
                tree_row = reconcile(row, members[key], raw, alignment, tips, by_tid, seq_map)
                tree_rows.append(tree_row)
                domain_rows.extend(audit_motifs(model, archived_motifs, prior_models) for model in subset)
            mapping, summary = audit_locus(row, subset, seq_map, tree_row, lengths[row["chromosome"]])
            if species == "Tu" and (mapping["chromosome"] in chroms or mapping["subgenome"] != "NA"):
                summary["status"] = "REVIEW"
            mappings.append(mapping)
            summaries.append(summary)
    for name, column in (("isoform_structure.tsv", "structure"), ("cds_reconstruction_audit.tsv", "reconstruction"),
                         ("protein_translation_audit.tsv", "translation")):
        write_rows(name, [model[column] for subset in all_models.values() for model in subset])
    for name, table in (("locus_mapping.tsv", mappings), ("pilot_summary.tsv", summaries),
                        ("tree_tip_reconciliation.tsv", tree_rows), ("motif_domain_evidence.tsv", domain_rows),
                        ("chromosome_denominators.tsv", denominator_rows),
                        ("isoform_pair_differences.tsv", compare_isoforms(all_models))):
        write_rows(name, table)
    status = "COMPLETE" if all(row["status"] == "PASS" for row in summaries) else "PARTIAL"
    info = dict(phase="05B-1", status="COMPUTATIONAL_CHECKS_PASS" if status == "COMPLETE" else status,
                head=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                command="python -B -X utf8 projects/SDR/phase05b/run_pilot.py",
                python=sys.version.split()[0], biopython=Bio.__version__, pyyaml=yaml.__version__,
                scope=TARGETS, coordinate_system="GFF3 1-based inclusive",
                phase_rule="(-cumulative_previous_CDS_length) % 3; keep all bases",
                translation_rule="standard code; strip one terminal star from both peptides for comparison",
                denominator_rule="GFF3 protein_coding gene with same-seqid/strand GFF3 transcript, valid CDS phases and official CDS/protein FASTA IDs",
                pairwise_score=SCORES, full_tree_rerun=False, expansion_executed=False)
    (OUT / "run_manifest.json").write_text(json.dumps(info, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"先导计算 {status}。单元测试与历史文件校验另行记录。", flush=True)


if __name__ == "__main__":
    main()
