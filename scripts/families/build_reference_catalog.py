"""构建 SDR 历史、实验对照与 Pfam 模型清单。"""

from collections import Counter, defaultdict
from hashlib import sha256 as digest
import gzip
import io
import json
import re
from textwrap import fill
from xml.etree import ElementTree
import zipfile

from pyhmmer.plan7 import HMMFile
import xlrd

from common import atomic_bytes, read_tsv, write_tsv
from .fetch_references import config
from .inputs import BENCHMARK_SPECIES, annotation, fasta, mapping_path, sha256


DOI = "10.1186/1471-2229-12-219"
SPECIES_NAMES = {"Arabidopsis": "At", "Oryza": "Os"}
OLD_FIELDS = """reported_family historical_species historical_gene historical_protein family_hmm
family_from family_to family_score pfam pfam_from pfam_to pfam_score reported_type
type_from type_to type_score comments""".split()
MAP_FIELDS = """record_id cohort species historical_gene historical_protein family current_gene_ids
current_protein_ids mapping_status evidence exact_sequence_hash annotation_release""".split()
CONTROL_FIELDS = """accession species gene_id role family evidence_type publication notes
sequence_version sequence_sha256 reviewed protein_name catalytic_activity ec substrate cofactor
experimental_pubmed pfam pdb verified_pdb source""".split()
MODEL_FIELDS = """accession model_name model_version database_release interpro_release length ga_sequence ga_domain
tc_sequence tc_domain nc_sequence nc_domain integrated sdr_type sdr_family role source acquired_at
local_sha256 raw_sha256 path use_limit""".split()


def token(value):
    return str(value).strip() or "NA"


def family_token(value):
    return value.split()[0] if value != "NA" else value


def write_fasta(path, records):
    atomic_bytes(path, "".join(f">{name}\n{fill(sequence, 70)}\n" for name, sequence in records).encode())


def historical_tables(project):
    raw = project / "reference/raw"
    tables = {}
    with zipfile.ZipFile(raw / "moummou_supplement.zip") as archive:
        for name in archive.namelist():
            content = archive.read(name)
            if name.endswith(".ppt"):
                atomic_bytes(raw / name, content)
                continue
            if not name.endswith(".xls"):
                continue
            book = xlrd.open_workbook(file_contents=content)
            for sheet in book.sheets():
                if not sheet.nrows:
                    continue
                if sheet.row_values(0)[:5] != ["SDR family", "Species", "Locus", "Identifier", "SDR-initiative HMM"]:
                    raise ValueError(f"未知附件表头 {name} {sheet.name}")
                label = sheet.name.lower()
                cohort = "ambiguous" if "ambiguous" in label else "historical" if "main inventory" in label else None
                if cohort is None or cohort in tables:
                    raise ValueError(f"无法唯一识别附件 {name} {sheet.name}")
                atomic_bytes(raw / name, content)
                data = []
                for idx in range(1, sheet.nrows):
                    if not sheet.cell_value(idx, 1):
                        continue
                    row = dict(zip(OLD_FIELDS, map(token, sheet.row_values(idx)), strict=True))
                    data.append(row | dict(record_id=f"{cohort}:{idx + 1}", family=family_token(row["reported_family"]),
                                           cohort=cohort, source_doi=DOI, source_asset=name, source_sheet=sheet.name,
                                           source_row=idx + 1, source_sha256=sha256_bytes(content)))
                tables[cohort] = data
    if set(tables) != {"historical", "ambiguous"}:
        raise ValueError("历史主清单和不确定清单必须分别核查")
    return tables


def sha256_bytes(content):
    return digest(content).hexdigest()


def rice_crosswalk(path):
    mapping = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            rap, legacy = line.strip().split("\t")
            for identifier in legacy.split(","):
                if identifier.startswith("LOC_Os"):
                    mapping[identifier.split(".")[0]].add(rap)
    return mapping


def map_member(sequence, old_gene, old_protein, source_genes, current_ids, by_gene, exact_index):
    direct = {old_protein} & current_ids.keys()
    by_crosswalk = source_genes & by_gene.keys()
    exact = set(exact_index.get(sequence, ())) if sequence else set()
    exact_genes = {row["gene_id"] for p in exact for row in current_ids[p]}
    direct_genes = {row["gene_id"] for p in direct for row in current_ids[p]}
    evidence = []
    if direct:
        evidence.append("stable_protein_id")
    if by_crosswalk:
        evidence.append("stable_gene_id" if old_gene in source_genes else "RAP_DB_cross_reference")
    if exact:
        evidence.append("full_length_sequence_identity")
    elif sequence:
        evidence.append("source_sequence_has_no_exact_match")
    if exact_genes and by_crosswalk and not exact_genes & by_crosswalk:
        return exact_genes | by_crosswalk, exact | direct, "conflicting", ";".join(evidence)
    genes = exact_genes or direct_genes or by_crosswalk
    proteins = exact or direct
    if not proteins:
        proteins = {p for g in genes for p in by_gene[g]}
    if len(genes) > 1:
        status = "one_to_many"
    elif exact_genes:
        status = "sequence_exact"
    elif direct_genes:
        status = "protein_id_exact"
    else:
        status = "gene_cross_reference" if genes else "unmapped"
    return genes, proteins, status, ";".join(evidence) or "no_supported_match"


def mapping_rows(root, project, entries, tables, curated, control_sequences):
    raw = project / "reference/raw"
    rap = rice_crosswalk(raw / "RAP-MSU_2026-02-05.txt.gz") if (raw / "RAP-MSU_2026-02-05.txt.gz").exists() else {}
    legacy = raw / "MSU6.1.all.pep.gz"
    old_rice_ids = {r["historical_protein"].split("|")[0] for rows in tables.values() for r in rows
                    if r["historical_species"] == "Oryza"}
    rice_proteins = {i: s for i, s in fasta(legacy) if i.split("|")[0] in old_rice_ids} if legacy.is_file() else {}
    output = []
    for species in BENCHMARK_SPECIES:
        maps = annotation(mapping_path(root, species))
        seq_by_id = dict(fasta(root / entries[species]["files"]["protein"]))
        by_gene = defaultdict(set)
        exact_index = defaultdict(set)
        for protein, rows in maps.items():
            for row in rows:
                by_gene[row["gene_id"]].add(protein)
            exact_index[seq_by_id[protein]].add(protein)
        records = [r | {"species": species} for rows in tables.values() for r in rows
                   if SPECIES_NAMES.get(r["historical_species"]) == species]
        records.extend(dict(record_id=r["accession"], cohort=r["role"], species=species,
                            historical_gene=r["gene_id"], historical_protein=r["accession"], family=r["family"])
                       for r in curated if r["species"] == species)
        for row in records:
            gene = row["historical_gene"]
            protein = row["historical_protein"].split("|")[0]
            sequence = control_sequences.get(protein) or rice_proteins.get(row["historical_protein"])
            candidates = rap.get(gene, set()) if gene.startswith("LOC_Os") else {gene}
            genes, proteins, state, evidence = map_member(sequence, gene, protein, candidates, maps, by_gene, exact_index)
            output.append(row | dict(current_gene_ids=",".join(sorted(genes)) or "NA",
                                     current_protein_ids=",".join(sorted(proteins)) or "NA",
                                     mapping_status=state, evidence=evidence, annotation_release=63,
                                     exact_sequence_hash=sha256_bytes(sequence.encode()) if sequence else "NA"))
    return output


def controlled_references(project):
    raw = project / "reference/raw"
    results = []
    sequences = {}
    for row in read_tsv(project / "config/curated_references.tsv"):
        accession = row["accession"]
        path = raw / f"UniProt_{accession}.json"
        if not path.is_file():
            continue
        entry = json.loads(path.read_bytes())
        if entry["primaryAccession"] != accession:
            raise ValueError(f"UniProt 登录号与请求不一致：{accession}")
        reactions = [c["reaction"] for c in entry.get("comments", []) if c["commentType"] == "CATALYTIC ACTIVITY"]
        experiments = {e["id"] for c in entry.get("comments", [])
                       if c["commentType"] in {"FUNCTION", "CATALYTIC ACTIVITY"}
                       for part in [c, *c.get("texts", []), c.get("reaction", {})] for e in part.get("evidences", [])
                       if e.get("evidenceCode") == "ECO:0000269" and e.get("source") == "PubMed"}
        if row["evidence_type"] == "UniProt_experimental" and not experiments:
            row["role"] = "candidate_unverified"
        sequence = entry["sequence"]["value"]
        if len(sequence) != entry["sequence"]["length"]:
            raise ValueError(f"UniProt 序列长度不一致：{accession}")
        sequences[accession] = sequence
        refs = entry.get("uniProtKBCrossReferences", [])
        pfam = [ref["id"] for ref in refs if ref["database"] == "Pfam"]
        pdb = [ref["id"] for ref in refs if ref["database"] == "PDB"]
        verified = [key for key in pdb if (raw / f"{key}.cif").is_file() and
                    accession.encode() in (raw / f"{key}.cif").read_bytes()]
        curated_activity = row["evidence_type"] in {"enzyme_assay", "genetic_and_enzyme_evidence"}
        cofactors = [cofactor["name"] for comment in entry.get("comments", []) if comment["commentType"] == "COFACTOR"
                     for cofactor in comment.get("cofactors", [])]
        reviewed = entry["entryType"].startswith("UniProtKB reviewed")
        names = entry["proteinDescription"]
        description = names.get("recommendedName", names.get("submissionNames", [{}])[0])
        results.append(row | dict(
            sequence_version=entry["entryAudit"]["sequenceVersion"], sequence_sha256=sha256_bytes(sequence.encode()),
            reviewed=reviewed, protein_name=description.get("fullName", {}).get("value", "NA"),
            catalytic_activity=" | ".join(r["name"] for r in reactions) or "NA",
            ec=";".join(sorted({r["ecNumber"] for r in reactions if r.get("ecNumber")})) or "NA",
            substrate="xanthoxin" if accession in {"Q9C826", "Q7XZH5"} else "NA",
            cofactor="NAD+" if accession in {"Q9C826", "Q7XZH5"} else ";".join(cofactors) or "NA",
            reaction_evidence="curated_assay" if curated_activity else "UniProt_annotation_check_primary_source",
            experimental_pubmed=",".join(sorted(experiments)) or "NA", pfam=",".join(pfam) or "NA",
            pdb=",".join(pdb) or "NA", verified_pdb=",".join(verified) or "NA",
            source=f"https://www.uniprot.org/uniprotkb/{accession}/entry"))
    return results, sequences


def classifications(project, history):
    source = project / "reference/raw/moummou.xml"
    table = ElementTree.parse(source).find(".//table-wrap[@id='T3']")
    descriptions = {}
    for tr in table.findall(".//tbody/tr"):
        cols = [" ".join("".join(td.itertext()).split()) for td in tr.findall("td")]
        rep, code, function, occurrence, identity = cols
        key = code if re.fullmatch(r"SDR\d+[CEDUAIX]", code) else rep + ".1"
        descriptions[key] = dict(representative=rep, original_function=token(function.strip("-")),
                                 occurrence=occurrence, average_identity=identity, article_table="Table 3")
    counts = defaultdict(Counter)
    for row in history:
        counts[row["family"]][row["historical_species"]] += 1
    types = dict(C="classical", E="extended", D="divergent", A="atypical", U="unknown",
                 I="intermediate", X="complex")
    return [descriptions.get(key, {}) | dict(
        family=key, type=types.get(key[-1], "NA") if key.startswith("SDR") else "NA",
        history_kind="unclassified" if key == "Unclassified" else "initiative_code" if key.startswith("SDR")
        else "representative_locus_group", angiosperm_observed=any(c[s] for s in
            ("Arabidopsis", "Oryza", "Vitis", "Zea", "Glycine", "Populus", "Sorghum")),
        historical_records=c.total(), At_records=c["Arabidopsis"], Os_records=c["Oryza"], source_doi=DOI)
            for key, c in sorted(counts.items())]


def models(root, project, available):
    cfg = config(project, "sdr_reference.yaml")
    raw = project / "reference/raw"
    releases = json.loads((raw / "interpro_api.json").read_bytes())["databases"]
    if (releases["pfam"]["version"], releases["interpro"]["version"]) != (
            cfg["pfam_release"], cfg["interpro_release"]):
        raise ValueError("Pfam 或 InterPro 发布版本与配置不符")
    rows, blobs = [], []
    for key, settings in cfg["models"].items():
        name = f"{key}.hmm.gz"
        if name not in available or f"{key}.json" not in available:
            continue
        content = gzip.decompress((raw / name).read_bytes())
        meta = json.loads((raw / f"{key}.json").read_bytes())["metadata"]
        with HMMFile(io.BytesIO(content)) as handle:
            model, = list(handle)
        accession, version = model.accession.split(".")
        if accession != key or meta["accession"] != key:
            raise ValueError(f"HMM 登录号与记录不符：{key}")
        path = project / "reference/hmm" / f"{key}.hmm"
        atomic_bytes(path, content)
        receipt = available[name]
        row = dict(accession=key, model_name=model.name, model_version=version, length=model.M,
                   database_release=cfg["pfam_release"], interpro_release=cfg["interpro_release"],
                   integrated=meta["integrated"] or "NA", role=settings["role"], source=receipt["source"],
                   acquired_at=receipt["acquired_at"], raw_sha256=receipt["local_sha256"],
                   local_sha256=sha256_bytes(content), path=path.relative_to(root).as_posix(), use_limit=settings["note"])
        for abbreviation, pair in zip(("ga", "tc", "nc"),
                                      (model.cutoffs.gathering, model.cutoffs.trusted, model.cutoffs.noise), strict=True):
            if pair is not None:
                row[f"{abbreviation}_sequence"], row[f"{abbreviation}_domain"] = pair
        rows.append(row)
        if row["role"] in {"core", "broad"}:
            blobs.append(content)
    if not blobs:
        raise ValueError("没有通过验收的 SDR Pfam 模型")
    output = project / "reference/hmm/sdr_profiles.hmm"
    atomic_bytes(output, b"".join(blob.rstrip() + b"\n" for blob in blobs))
    write_tsv(project / "reference/metadata/sdr_model_registry.tsv", MODEL_FIELDS, rows)
    write_tsv(project / "reference/metadata/hmm_manifest.tsv", MODEL_FIELDS, rows + [
        dict(accession="combined_pfam", role="derived", local_sha256=sha256(output),
             path=output.relative_to(root).as_posix(), use_limit="官方模型逐个原样解压后合并"),
        dict(accession="historical_initiative", role="unavailable", source="https://sdr-enzymes.org/",
             use_limit="历史家族和类型原始 HMM 未取得，跨物种重建另行登记")])


def build_reference(root, project, entries, available):
    tables = historical_tables(project)
    metadata = project / "reference/metadata"
    proteins = project / "reference/proteins"
    fields = "record_id cohort family".split() + OLD_FIELDS + "source_doi source_asset source_sheet source_row source_sha256".split()
    write_tsv(metadata / "sdr_historical_reference.tsv", fields, tables["historical"])
    write_tsv(metadata / "sdr_ambiguous_reference.tsv", fields, tables["ambiguous"])
    curated, sequences = controlled_references(project)
    write_tsv(metadata / "sdr_reference_metadata.tsv", CONTROL_FIELDS + ["reaction_evidence"], curated)
    for role, output in (("positive", "sdr_reference_proteins"), ("negative", "sdr_negative_controls")):
        rows = [row for row in curated if row["role"] == role]
        write_fasta(proteins / f"{output}.fasta", [(row["accession"], sequences[row["accession"]]) for row in rows])
        if role == "negative":
            write_tsv(metadata / f"{output}.tsv", CONTROL_FIELDS, rows)
    write_tsv(metadata / "sdr_reference_gene_mapping.tsv", MAP_FIELDS,
              mapping_rows(root, project, entries, tables, curated, sequences))
    write_tsv(metadata / "sdr_family_classification.tsv",
              """family type history_kind angiosperm_observed representative original_function occurrence
              average_identity historical_records At_records Os_records article_table source_doi""".split(),
              classifications(project, tables["historical"]))
    models(root, project, available)
