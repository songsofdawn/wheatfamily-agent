"""保存公开实验结构、文献元数据及可复核的对照序列。"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from hashlib import sha256 as digest
import subprocess

from common_c import B, OUT, load, read_tsv, save, sha256
from families.build_reference_catalog import write_fasta


RAW = OUT / "runs/panel_sources"


def acquire(pdb, entity):
    endpoints = {
        "entry": f"https://data.rcsb.org/rest/v1/core/entry/{pdb}",
        "entity": f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity}",
    }
    results = {}
    for key, url in endpoints.items():
        path = RAW / f"{pdb}.{key}.json"
        receipt = RAW / f"{pdb}.{key}.retrieved"
        if not path.exists():
            temp = path.with_suffix(".part")
            subprocess.run(["curl.exe", "--fail", "--silent", "--show-error", "--location",
                            "--retry", "2", "--connect-timeout", "8", "--max-time", "30",
                            url, "--output", str(temp)], check=True, capture_output=True)
            load(temp)
            temp.replace(path)
            receipt.write_text(datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"), encoding="ascii")
        results[key] = (load(path), path, url, receipt.read_text(encoding="ascii"))
    return results


def pdb_record(row):
    pdb = row["pdb"]
    identifier = f"{pdb}_{row['entity']}"
    responses = acquire(pdb, row["entity"])
    entry = responses["entry"][0]
    entity = responses["entity"][0]
    sequences = entity["entity_poly"]
    seq = "".join(sequences["pdbx_seq_one_letter_code_can"].split())
    name = entity["rcsb_polymer_entity"]["pdbx_description"]
    if row["expected_name"].lower() not in name.lower():
        raise ValueError(f"实体名称待复核 {identifier} {name}")
    if entity["rcsb_polymer_entity"].get("rcsb_mutation_count", 0):
        raise ValueError(f"实体含突变 {identifier}")
    organisms = entity.get("rcsb_entity_source_organism", [])
    species = ";".join(x["ncbi_scientific_name"] for x in organisms)
    citation = entry.get("rcsb_primary_citation", {})
    doi = citation.get("pdbx_database_id_DOI")
    pmid = citation.get("pdbx_database_id_PubMed")
    if not (doi or pmid) or not species or not seq:
        raise ValueError(f"实验实体缺少文献、物种或序列 {identifier}")
    refs = entity["rcsb_polymer_entity_container_identifiers"].get("reference_sequence_identifiers", [])
    uniprot = ";".join(sorted({r["database_accession"] for r in refs if r["database_name"] == "UniProt"})) or "NA"
    version = entry["rcsb_accession_info"]["major_revision"], entry["rcsb_accession_info"]["minor_revision"]
    urls = [v[2] for v in responses.values()]
    accession = uniprot if uniprot != "NA" else identifier
    info = dict(panel_id=identifier, accession=accession, protein_name=name, species=species,
                SDR_family=row["family"], label=row["label"], experimental_evidence=row["evidence"],
                reference_paper=citation["title"], DOI=doi, PMID=pmid,
                publication=f"https://doi.org/{doi}" if doi else f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                sequence_length=len(seq), sequence_hash=digest(seq.encode()).hexdigest(),
                source_database="wwPDB / RCSB", sequence_representation="deposited_polymer_construct",
                source_asset=";".join(urls))
    manifest = [dict(path=str(path.relative_to(OUT).as_posix()), url=url,
                     version=".".join(map(str, version)), retrieved_at=date, local_sha256=sha256(path),
                     bytes=path.stat().st_size, verification="local_SHA256")
                for _, path, url, date in responses.values()]
    return info, seq, manifest


def main():
    RAW.mkdir(exist_ok=True)
    records, sequences, assets, excluded = [], {}, [], []
    config = read_tsv(OUT / "config/pdb_controls.tsv")
    with ThreadPoolExecutor(max_workers=8) as pool:
        for row, future in zip(config, [pool.submit(pdb_record, row) for row in config], strict=True):
            try:
                info, seq, manifest = future.result()
                records.append(info)
                sequences[info["panel_id"]] = seq
                assets.extend(manifest)
            except (OSError, KeyError, ValueError, subprocess.SubprocessError) as error:
                excluded.append(dict(pdb=row["pdb"], entity=row["entity"], reason=str(error)))
    # 原面板仅用作重演，分区后禁止进入新增的严格评估。
    for row in read_tsv(B / "config/controls.tsv"):
        if row["cohort"] != "independent":
            continue
        acc = row["accession"]
        path = B / f"reference/raw/{acc}.json"
        item = load(path)
        if "sequence" not in item:
            excluded.append(dict(pdb=acc, entity="NA", reason="旧 UniProt 条目失活，旧结果保留在原面板重演"))
            continue
        seq = item["sequence"]["value"]
        name = item["proteinDescription"]["recommendedName"]["fullName"]["value"]
        publication = row["publication"]
        papers = [r["citation"] for r in item.get("references", []) if r.get("citation")]
        citation = next((r for r in papers if any(str(value) in publication for value in
                       (r.get("doi"), r.get("pubmedId")) if value)), {})
        info = dict(panel_id=acc, accession=acc, protein_name=name, species=item["organism"]["scientificName"],
                    SDR_family=row["family"], label=row["label"], experimental_evidence=row["evidence"],
                    reference_paper=citation.get("title"), DOI=citation.get("doi"), PMID=citation.get("pubmedId"),
                    publication=publication, sequence_length=len(seq), sequence_hash=digest(seq.encode()).hexdigest(),
                    source_database=item["entryType"], sequence_representation="canonical_UniProt",
                    source_asset=path.relative_to(OUT.parents[2]).as_posix())
        sequences[acc] = seq
        records.append(info)
    save("runs/panel_source_records.tsv", list(records[0]), records)
    save("runs/panel_download_manifest.tsv", "path url version retrieved_at local_sha256 bytes verification", assets)
    save("runs/panel_source_exclusions.tsv", "pdb entity reason", excluded)
    write_fasta(OUT / "runs/panel_sequences.fasta", sequences.items())


if __name__ == "__main__":
    main()
