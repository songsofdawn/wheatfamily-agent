"""参考序列恢复、来源标记，以及按同源组划分数据。"""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json
import re
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from common import read_tsv, write_tsv
from families.benchmark_identification import UNIQUE
from families.build_reference_catalog import write_fasta
from families.inputs import fasta
from families.run_blast_search import run_blast


PREVIOUS = Path("projects/SDR")
PROJECT = PREVIOUS / "phase02b"
FOCUS = {"historical:1582", "historical:1584", "historical:264", "historical:331",
         "historical:663", "historical:808", "Q9FX01", "A3C4S4", "Q9SN86"}
FIELDS = """reference_id species original_gene original_protein family label class_evidence
mapping_status source source_version source_sha256 source_protein length sequence_sha256
requested_cohort partition cluster publication pdb""".split()


def references(root, project, entries):
    phase = root / PREVIOUS
    metadata = phase / "reference/metadata"
    history = read_tsv(metadata / "sdr_historical_reference.tsv")
    legacy_mapping = {row["record_id"]: row for row in read_tsv(metadata / "sdr_reference_gene_mapping.tsv")}
    sources = [row for row in read_tsv(project / "reference/source_manifest.tsv")
               if row["status"] in {"local_verified", "official_verified"}]
    by_species = defaultdict(list)
    raw = project / "reference/raw"
    for row in sources:
        if row["kind"] in {"pep", "maize_pep"}:
            species = row["label"].removesuffix("5")
            rank = {"maize_pep": 0, "Vitis5": 1}.get(row["kind"], 2)
            if row["label"] == "Vitis5":
                rank = 1
            path = root / row["path"]
            index = defaultdict(list)
            for identifier, seq in fasta(path):
                index[identifier.removeprefix("EG:").casefold()].append((identifier, seq))
            by_species[species].append((rank, index, row))
    os_source = next(row for row in read_tsv(metadata / "reference_manifest.tsv") if row["asset"] == "MSU6.1.all.pep.gz")
    os_old = dict(fasta(root / os_source["path"]))
    at_source = next(row for row in read_tsv(root / "database/metadata/genome_manifest.tsv")
                     if row["species_id"] == "At" and row["file_type"] == "protein")
    at_now = dict(fasta(root / entries["At"]["files"]["protein"]))
    records = []
    sequences = {}
    for history_row in history:
        rid = history_row["record_id"]
        species = history_row["historical_species"]
        old_id = history_row["historical_protein"]
        gene = history_row["historical_gene"]
        family = history_row["family"]
        row = dict(reference_id=rid, species=species, original_gene=gene, original_protein=old_id,
                   family=family, label="historical_prediction", class_evidence="Moummou_2012_inventory",
                   publication="https://doi.org/10.1186/1471-2229-12-219", mapping_status="unresolved",
                   requested_cohort="development_case" if rid in FOCUS else "historical")
        legacy = legacy_mapping.get(rid, {})
        if row["requested_cohort"] != "development_case" and legacy.get("mapping_status", "NA") in {"one_to_many", "unmapped"}:
            row["requested_cohort"] = "development_case"
        matched = None
        if species == "Oryza" and old_id in os_old:
            matched = old_id, os_old[old_id], "MSU6.1_protein_id_exact", os_source["source"], "MSU6.1", os_source["local_sha256"]
        elif species == "Arabidopsis" and old_id in at_now:
            matched = old_id, at_now[old_id], "stable_protein_id_current_sequence", at_source["download_url"], "Ensembl Plants 63 TAIR10", at_source["local_sha256"]
        else:
            for _, index, source in sorted(by_species[species], key=lambda item: item[0]):
                key = old_id.split("|")[0]
                matches = index.get(key.casefold(), [])
                method = "archive_protein_id_exact"
                if not matches and species == "Sorghum" and re.fullmatch(r"Sb\d\dg\d{6}", old_id.split("|")[-1]):
                    matches = index.get((old_id.split("|")[-1] + ".1").casefold(), [])
                    method = "archived_gene_default_transcript"
                if len(matches) == 1:
                    identifier, sequence = matches[0]
                    matched = identifier, sequence, method, source["url"], source["version"], source["local_sha256"]
                    break
        if matched:
            protein, sequence, method, url, version, source_sha = matched
            sequences[rid] = sequence
            row.update(source_protein=protein, mapping_status=method, source=url, source_version=version,
                       source_sha256=source_sha)
        records.append(row)
    exp_old = {}
    for filename in ("sdr_reference_proteins.fasta", "sdr_negative_controls.fasta"):
        exp_old.update(fasta(phase / "reference/proteins" / filename))
    for old in read_tsv(metadata / "sdr_reference_metadata.tsv"):
        rid = old["accession"]
        if rid not in exp_old:
            continue
        raw_row = next(row for row in read_tsv(metadata / "reference_manifest.tsv")
                       if row["asset"] == f"UniProt_{rid}.json")
        records.append(dict(reference_id=rid, species=old["species"], original_gene=old["gene_id"],
                            family=old["family"], label=old["role"], class_evidence=old["evidence_type"],
                            mapping_status="UniProtKB_accession", source=old["source"], source_version=old["sequence_version"],
                            source_sha256=raw_row["local_sha256"], source_protein=rid,
                            requested_cohort="development_case" if rid in FOCUS else "development",
                            publication=old["publication"], pdb=old["pdb"]))
        sequences[rid] = exp_old[rid]
    source_by_label = {row["label"]: row for row in sources if row["kind"] == "uniprot"}
    for control in read_tsv(project / "config/controls.tsv"):
        rid = control["accession"]
        if rid not in source_by_label:
            continue
        source = source_by_label[rid]
        entry = json.loads((raw / f"{rid}.json").read_bytes())
        if rid == "P93799" and entry.get("entryType") == "Inactive":
            structure = raw / "2C29.cif"
            cif = MMCIF2Dict(str(structure))
            if rid not in cif["_struct_ref.pdbx_db_accession"]:
                raise ValueError("2C29 的 UniProt 交叉引用不符")
            sequence, = ("".join(value.split()) for value in cif["_entity_poly.pdbx_seq_one_letter_code_can"])
            pdb_source = next(row for row in sources if row["label"] == "2C29")
            records.append(dict(reference_id=rid, species="Vitis vinifera", family=control["family"],
                                label=control["label"], class_evidence=control["evidence"], mapping_status="PDB_canonical_chain",
                                source=pdb_source["url"], source_sha256=pdb_source["local_sha256"], source_version="2C29",
                                source_protein="2C29", requested_cohort=control["cohort"], publication=control["publication"],
                                pdb="2C29"))
            sequences[rid] = sequence
            continue
        sequence = entry["sequence"]["value"]
        if rid != entry["primaryAccession"] or len(sequence) != entry["sequence"]["length"]:
            raise ValueError(f"UniProt 对照身份校验失败 {rid}")
        gene = entry.get("genes", [{}])[0].get("geneName", {}).get("value", "NA")
        records.append(dict(reference_id=rid, species=entry["organism"]["scientificName"], original_gene=gene,
                            family=control["family"], label=control["label"], class_evidence=control["evidence"],
                            mapping_status="UniProtKB_accession", source=source["url"],
                            source_version=f"{source['version']}/SV{entry['entryAudit']['sequenceVersion']}",
                            source_sha256=source["local_sha256"], source_protein=rid,
                            requested_cohort=control["cohort"], publication=control["publication"],
                            pdb=",".join(ref["id"] for ref in entry.get("uniProtKBCrossReferences", [])
                                         if ref["database"] == "PDB") or "NA"))
        sequences[rid] = sequence
    for row in records:
        if row["reference_id"] in sequences:
            sequence = sequences[row["reference_id"]]
            row.update(length=len(sequence), sequence_sha256=sha256(sequence.encode()).hexdigest())
    return records, sequences


def assign_partitions(root, project, records, sequences, rules):
    path = project / "runs/reference_clusters"
    path.mkdir(parents=True, exist_ok=True)
    distinct = {}
    for name, sequence in sequences.items():
        distinct.setdefault(sequence, name)
    collapsed = {name: sequence for sequence, name in distinct.items()}
    root_id = {rid: rid for rid in collapsed}

    def parent(rid):
        while root_id[rid] != rid:
            root_id[rid] = root_id[root_id[rid]]
            rid = root_id[rid]
        return rid

    rows, _ = run_blast(root, collapsed, collapsed, path, rules)
    for row in rows:
        if row["pident"] < rules["cluster_identity"] or min(row["query_coverage"], row["target_coverage"]) < rules["cluster_reciprocal_coverage"]:
            continue
        a, b = sorted([parent(row["query_id"]), parent(row["protein_id"])])
        root_id[b] = a
    clusters = defaultdict(list)
    output = []
    for record in records:
        rid = record["reference_id"]
        if rid not in sequences:
            output.append(record | dict(partition="unresolved"))
        else:
            clusters[parent(distinct[sequences[rid]])].append(record)
    for members in clusters.values():
        key = min(row["sequence_sha256"] for row in members)
        cohort = {row["requested_cohort"] for row in members}
        if "independent" in cohort:
            partition = "independent"
        elif "development_case" in cohort:
            partition = "development"
        else:
            partition = "calibration" if int(key[:8], 16) % 4 == 0 else "training"
        for row in members:
            output.append(row | dict(partition=partition, cluster=key[:16]))
    write_tsv(project / "reference/sdr_reference_metadata.tsv", FIELDS,
              sorted(output, key=lambda row: row["reference_id"]))
    positive_sequences = [(row["reference_id"], sequences[row["reference_id"]]) for row in output
                          if row["reference_id"] in sequences and row["label"] != "negative"]
    write_fasta(project / "reference/sdr_reference_expanded.fasta", sorted(positive_sequences))
    return output
