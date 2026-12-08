from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, field
from itertools import product
import logging
import re
from urllib.parse import unquote
import zlib

from common import CORE, FIELDS, MANIFEST, compression_open, configure, parser, read_tsv, write_tsv
from download_genomes import VALIDATED, verify_file


GENOME_FIELDS = "species_id sequence_count total_bases main_chromosomes missing_main_chromosomes longest_sequence gc_fraction n_fraction nonstandard_bases duplicate_ids ena_main_chromosomes ena_lengths_matched ena_chromosomes_missing ena_chromosome_length_differences".split()
ANNOTATION_FIELDS = "species_id file_type sequence_count total_length mean_length minimum_length maximum_length duplicate_ids nonstandard_characters internal_stops cds_non_triplet gene_features mrna_features exon_features cds_features feature_counts".split()
CROSS_FIELDS = "species_id status unknown_seqids features_on_unknown_seqids coordinates_out_of_bounds malformed_features conflicting_gff_ids unresolved_parent_ids gff3_assembly genome_gff_accession genome_gff_status transcripts_gff transcripts_with_cdna cdna_without_gff gff_coding_transcripts_without_cdna gff_non_coding_outside_cdna cds_without_gff proteins_without_gff cds_without_protein gff_coding_transcripts_without_cds gff_proteins_without_fasta translation_exact translation_terminal_stop_only translation_alternative_start translation_terminal_incomplete_codon translation_alternative_start_and_terminal_incomplete_codon translation_partial translation_ambiguous translation_mismatch notes".split()
MAP_FIELDS = "gene_id transcript_id protein_id gff_gene_id gff_transcript_id gff_protein_id cdna_fasta_id cds_fasta_id protein_fasta_id seqid biotype translation_status".split()
BASES = b"ACGTNRYKMSWBDHV"
RESIDUES = b"ACDEFGHIKLMNPQRSTVWY"
AMBIGUOUS_RESIDUES = b"XBZJUO-?."
DNA_INVALID = bytes(c for c in range(256) if c in BASES)
PROTEIN_INVALID = RESIDUES + b"*"
GENOME_WS = b" \t\r\n"
STANDARD_AA = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
IUPAC = dict(zip(b"ACGTRYSWKMBDHVN", (b"A", b"C", b"G", b"T", b"AG", b"CT", b"CG", b"AT", b"GT", b"AC",
                                      b"CGT", b"AGT", b"ACT", b"ACG", b"ACGT"), strict=True))
FASTA_ATTRIBUTES = re.compile(r"(?:^|\s)(transcript|gene|protein|gene_biotype|transcript_biotype):([^\s]+)")


def codon_table():
    standard = dict(zip((bytes(codon) for codon in product(b"TCAG", repeat=3)), STANDARD_AA, strict=True))
    table = standard.copy()
    for letters in product(IUPAC, repeat=3):
        spellings = product(*(IUPAC[letter] for letter in letters))
        residues = {standard[bytes(spelling)] for spelling in spellings}
        if len(residues) == 1:
            table[bytes(letters)] = residues.pop()
    return table


CODONS = codon_table()


def without_namespace(value):
    namespace, separator, identifier = value.partition(":")
    return identifier if separator and namespace in {"gene", "transcript", "protein", "CDS"} else value


def main_chromosome(seqid):
    return re.sub(r"^CHR(?:OMOSOME)?[_-]?", "", seqid.upper())


def check_reference_chromosomes(report, observed, expected):
    if not report.is_file():
        return {}
    expected = {main_chromosome(chromosome) for chromosome in expected}
    observed = {main_chromosome(chromosome): length for chromosome, length in observed.items()
                if main_chromosome(chromosome) in expected}
    official = {}
    with report.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["sequence-role"] == "assembled-molecule" and row["replicon-type"] == "Chromosome":
                chromosome = main_chromosome(row["sequence-name"])
                if chromosome in expected:
                    official[chromosome] = int(row["sequence-length"])
    missing = expected - (official.keys() & observed.keys())
    differences = [f"{chromosome}={observed[chromosome]}/{official[chromosome]}" for chromosome in sorted(official.keys() & observed.keys())
                   if observed[chromosome] != official[chromosome]]
    return {"ena_main_chromosomes": len(official), "ena_lengths_matched": len(expected) - len(missing) - len(differences),
            "ena_chromosomes_missing": ",".join(sorted(missing)) or "NA",
            "ena_chromosome_length_differences": ",".join(differences) or "NA"}


def scan_genome(path, expected_chromosomes):
    lengths = {}
    duplicates = set()
    size = gc = missing = invalid = total = count = longest = 0
    seqid = None

    def record():
        if not size or seqid is None:
            raise ValueError("基因组 FASTA 中有空序列")
        if seqid in lengths:
            duplicates.add(seqid)
        else:
            lengths[seqid] = size

    with compression_open(path) as handle:
        header = handle.readline()
        if not header.startswith(b">"):
            raise ValueError("基因组 FASTA 缺少起始标题")
        seqid = header[1:].split()[0].decode()
        while chunk := handle.read(4 * 1024 * 1024):
            for index, section in enumerate(chunk.split(b">")):
                if index:
                    record()
                    count += 1
                    longest = max(longest, size)
                    header, separator, section = section.partition(b"\n")
                    if not separator:
                        header += handle.readline()
                    seqid = header.split()[0].decode()
                    size = 0
                bases = section.upper().translate(None, GENOME_WS)
                size += len(bases)
                total += len(bases)
                gc += bases.count(b"G") + bases.count(b"C")
                missing += bases.count(b"N")
                invalid += len(bases.translate(None, DNA_INVALID))
        record()
        count += 1
        longest = max(longest, size)
    expected = {main_chromosome(chromosome) for chromosome in expected_chromosomes}
    matched = {main_chromosome(chromosome) for chromosome in lengths} & expected
    return lengths, {"sequence_count": count, "total_bases": total,
                     "main_chromosomes": len(matched), "missing_main_chromosomes": ",".join(sorted(expected - matched)) or "NA",
                     "longest_sequence": longest, "gc_fraction": gc / total, "n_fraction": missing / total,
                     "nonstandard_bases": invalid, "duplicate_ids": len(duplicates)}


def fasta_records(path):
    with compression_open(path) as handle:
        header = None
        parts = []
        for line in handle:
            if line.startswith(b">"):
                if header is not None:
                    yield header, b"".join(parts)
                header = line[1:].strip().decode().split(maxsplit=1)
                if not header:
                    raise ValueError("FASTA 标题缺少 ID")
                parts = []
            elif line.strip():
                if header is None:
                    raise ValueError("FASTA 序列出现在标题之前")
                parts.append(line.strip().upper())
        if header is not None:
            yield header, b"".join(parts)


@dataclass
class Sequence:
    data: bytes
    attributes: dict


def scan_fasta(path, kind):
    records = {}
    counts = Counter()
    minimum = None
    maximum = 0
    for header, sequence in fasta_records(path):
        if not sequence:
            raise ValueError(f"FASTA 空序列：{header[0]}")
        length = len(sequence)
        minimum = length if minimum is None else min(minimum, length)
        maximum = max(maximum, length)
        counts["total_length"] += length
        counts["sequence_count"] += 1
        counts["duplicate_ids"] += header[0] in records
        exclusions = PROTEIN_INVALID if kind == "protein" else DNA_INVALID
        counts["nonstandard_characters"] += len(sequence.translate(None, exclusions))
        if kind == "protein":
            counts["internal_stops"] += sequence[:-1].count(b"*")
        if kind == "cds":
            counts["cds_non_triplet"] += bool(length % 3)
        attrs = dict(FASTA_ATTRIBUTES.findall(header[1])) if len(header) > 1 else {}
        records.setdefault(header[0], Sequence(sequence if kind in {"cds", "protein"} else b"", attrs))
    if not records:
        raise ValueError("FASTA 缺少记录")
    counts.setdefault("duplicate_ids", 0)
    return records, dict(counts) | dict(file_type=kind, minimum_length=minimum, maximum_length=maximum,
                                       mean_length=counts["total_length"] / counts["sequence_count"])


def attributes(value):
    return {key: vals for item in value.split(";") if "=" in item for key, vals in [item.split("=", 1)]}


def relation_values(attrs, name):
    return [unquote(value) for value in attrs.get(name, "").split(",") if value]


def attribute(attrs, name, default=""):
    return unquote(attrs.get(name, default))


@dataclass
class Annotation:
    features: Counter = field(default_factory=Counter)
    issues: Counter = field(default_factory=Counter)
    seqids: set = field(default_factory=set)
    unknown: set = field(default_factory=set)
    headers: dict = field(default_factory=dict)
    genes: dict = field(default_factory=dict)
    transcripts: dict = field(default_factory=dict)
    cds_proteins: dict = field(default_factory=lambda: defaultdict(set))
    cds_transcripts: set = field(default_factory=set)
    partial_transcripts: set = field(default_factory=set)
    protein_feature_ids: dict = field(default_factory=dict)


def scan_gff(path, lengths=None):
    table = Annotation()
    ids = {}
    parents = set()
    with compression_open(path) as handle:
        if handle.readline().strip() != b"##gff-version 3":
            raise ValueError("GFF3 版本行无效")
        for raw in handle:
            if raw.startswith(b"##FASTA"):
                break
            if raw.startswith(b"#!genome-"):
                key, _, value = raw.decode().strip()[2:].partition(" ")
                table.headers[key] = value.strip()
            if raw.startswith(b"#") or not raw.strip():
                continue
            fields = raw.decode().rstrip("\r\n").split("\t")
            if len(fields) != 9:
                table.issues["malformed_features"] += 1
                continue
            seqid, _, feature, start, stop, score, strand, phase, raw_attrs = fields
            seqid = unquote(seqid)
            try:
                low, high = int(start), int(stop)
                if score != ".":
                    float(score)
            except ValueError:
                table.issues["malformed_features"] += 1
                continue
            if low < 1 or high < low or strand not in {"+", "-", ".", "?"} or phase not in {".", "0", "1", "2"}:
                table.issues["malformed_features"] += 1
                continue
            table.features[feature] += 1
            table.seqids.add(seqid)
            if lengths is not None and seqid not in lengths:
                table.unknown.add(seqid)
                table.issues["features_on_unknown_seqids"] += 1
            elif lengths is not None and high > lengths[seqid]:
                table.issues["coordinates_out_of_bounds"] += 1
            attrs = attributes(raw_attrs)
            feature_id = attribute(attrs, "ID")
            raw_parents = relation_values(attrs, "Parent")
            parents.update(raw_parents)
            if feature_id:
                signature = (seqid, strand, feature, tuple(sorted(raw_parents)))
                previous = ids.setdefault(feature_id, signature)
                if previous != signature:
                    table.issues["conflicting_gff_ids"] += 1
            if feature_id.startswith("gene:") or (feature in {"gene", "pseudogene"} and feature_id):
                gene_id = attribute(attrs, "gene_id", without_namespace(feature_id))
                table.genes[feature_id] = gene_id
            if feature_id.startswith("transcript:") or (feature in {"mRNA", "transcript", "ncRNA", "tRNA", "rRNA"} and feature_id):
                canonical = attribute(attrs, "transcript_id", without_namespace(feature_id))
                table.transcripts[feature_id] = (canonical, raw_parents, seqid, attribute(attrs, "biotype", feature))
            if feature == "CDS":
                table.cds_transcripts.update(raw_parents)
                for parent in raw_parents:
                    protein = attribute(attrs, "protein_id") or (without_namespace(feature_id) if feature_id.startswith("CDS:") else "")
                    if protein:
                        table.cds_proteins[parent].add(protein)
                        table.protein_feature_ids.setdefault((parent, protein), feature_id)
                    if "start_range" in attrs or "end_range" in attrs or attribute(attrs, "partial").lower() == "true":
                        table.partial_transcripts.add(parent)
    if not table.features:
        raise ValueError("GFF3 缺少注释记录")
    table.issues["unresolved_parent_ids"] = len(parents - ids.keys())
    return table


def compare_translation(cds, protein, partial=False, seqid=""):
    if cds is None or protein is None:
        return "NA"
    remainder = len(cds) % 3
    translated = bytes(CODONS.get(cds[pos:pos + 3], ord("X")) for pos in range(0, len(cds) - remainder, 3))
    compared = translated.removesuffix(b"*")
    expected = protein.removesuffix(b"*")
    starts = {b"GTG", b"TTG", b"CTG", b"ACG"}
    if seqid.lower() in {"pt", "chloroplast", "plastid", "chrc"}:
        starts.update({b"ATT", b"ATC", b"ATA"})
    alternative_start = cds[:3] in starts and b"M" + compared[1:] == expected
    if remainder:
        if compared == expected:
            return "terminal_incomplete_codon"
        if alternative_start:
            return "alternative_start_and_terminal_incomplete_codon"
        return "partial" if partial else "mismatch"
    if translated == protein:
        return "exact"
    if compared == expected:
        return "terminal_stop_only"
    if alternative_start:
        return "alternative_start"
    if partial and (compared in expected or expected in compared):
        return "partial"
    if len(compared) == len(expected) and all(a == b or a in AMBIGUOUS_RESIDUES or b in AMBIGUOUS_RESIDUES for a, b in zip(compared, expected, strict=True)):
        return "ambiguous"
    return "mismatch"


def compare_files(gff, cdna, cds, proteins, official_name, accession):
    output = dict(gff.issues)
    observed_assembly = gff.headers.get("genome-version", "NA")
    observed_accession = gff.headers.get("genome-build-accession", "NA").split(":")[-1]
    assembly_ok = observed_assembly == official_name or observed_accession == accession
    if observed_accession != "NA" and observed_accession != accession:
        assembly_ok = False
    output.update(unknown_seqids=",".join(sorted(gff.unknown)) or "NA", gff3_assembly=observed_assembly,
                  genome_gff_accession=observed_accession, genome_gff_status="matched" if assembly_ok else "review")
    translations = Counter()
    rows = []
    matched_cdna, matched_cds, matched_proteins, gff_proteins = set(), set(), set(), set()
    by_transcript = defaultdict(set)
    for protein_id, record in proteins.items():
        if record.attributes.get("transcript"):
            by_transcript[record.attributes["transcript"]].add(protein_id)
    coding_missing_cds = 0
    coding_missing_cdna = 0
    non_coding_outside_cdna = 0
    for parent, (tid, raw_genes, seqid, biotype) in gff.transcripts.items():
        gprotein = gff.cds_proteins[parent]
        gff_proteins.update(gprotein)
        cdna_id = tid if tid in cdna else "NA"
        cds_id = tid if tid in cds else "NA"
        if cdna_id != "NA":
            matched_cdna.add(cdna_id)
        elif biotype == "protein_coding" or parent in gff.cds_transcripts:
            coding_missing_cdna += 1
        else:
            non_coding_outside_cdna += 1
        if cds_id != "NA":
            matched_cds.add(cds_id)
        elif parent in gff.cds_transcripts:
            coding_missing_cds += 1
        protein_ids = gprotein | by_transcript[tid]
        for pid in sorted(protein_ids or {"NA"}):
            protein_id = pid if pid in proteins else "NA"
            if protein_id != "NA":
                matched_proteins.add(protein_id)
            comparison = compare_translation(cds[cds_id].data if cds_id in cds else None,
                                             proteins[protein_id].data if protein_id in proteins else None,
                                             parent in gff.partial_transcripts, seqid)
            translations[comparison] += 1
            for gene in raw_genes or ["NA"]:
                rows.append(dict(gene_id=gff.genes.get(gene, "NA"), transcript_id=tid, protein_id=pid,
                                 gff_gene_id=gene, gff_transcript_id=parent,
                                 gff_protein_id=gff.protein_feature_ids.get((parent, pid), "NA"),
                                 cdna_fasta_id=cdna_id, cds_fasta_id=cds_id, protein_fasta_id=protein_id,
                                 seqid=seqid, biotype=biotype, translation_status=comparison))
    output.update(transcripts_gff=len(gff.transcripts), transcripts_with_cdna=len(matched_cdna),
                  cdna_without_gff=len(cdna.keys() - matched_cdna), cds_without_gff=len(cds.keys() - matched_cds),
                  gff_coding_transcripts_without_cdna=coding_missing_cdna, gff_non_coding_outside_cdna=non_coding_outside_cdna,
                  proteins_without_gff=len(proteins.keys() - matched_proteins),
                  cds_without_protein=sum(not (by_transcript[tid] & proteins.keys() or gff.cds_proteins[parent] & proteins.keys())
                                          for parent, (tid, *_rest) in gff.transcripts.items() if tid in cds),
                  gff_coding_transcripts_without_cds=coding_missing_cds,
                  gff_proteins_without_fasta=len(gff_proteins - proteins.keys()))
    for category in ("exact", "terminal_stop_only", "alternative_start", "terminal_incomplete_codon",
                     "alternative_start_and_terminal_incomplete_codon", "partial", "ambiguous", "mismatch"):
        output[f"translation_{category}"] = translations[category]
    for field_name in ("features_on_unknown_seqids", "coordinates_out_of_bounds", "malformed_features", "conflicting_gff_ids"):
        output.setdefault(field_name, 0)
    return output, rows


def validate_species(root, sid, config, files):
    paths = {kind: root / files[kind]["local_path"] for kind in CORE}
    lengths, genome = scan_genome(paths["genome"], config["main_chromosomes"])
    report = root / f"database/genomes/{sid}/metadata/sequence_report.txt"
    genome.update(check_reference_chromosomes(report, lengths, config["main_chromosomes"]))
    gff = scan_gff(paths["gff3"], lengths)
    protein, protein_stats = scan_fasta(paths["protein"], "protein")
    cds, cds_stats = scan_fasta(paths["cds"], "cds")
    cdna, cdna_stats = scan_fasta(paths["cdna"], "cdna")
    origin = files["gff3"]
    cross, mapping = compare_files(gff, cdna, cds, protein, origin["assembly_name"], origin["assembly_accession"])
    gff_stats = dict(file_type="gff3", feature_counts=";".join(f"{key}={val}" for key, val in sorted(gff.features.items())),
                     gene_features=gff.features["gene"], mrna_features=gff.features["mRNA"], exon_features=gff.features["exon"],
                     cds_features=gff.features["CDS"])
    issues = []
    notes = []
    if genome["duplicate_ids"] or any(row["duplicate_ids"] for row in (protein_stats, cds_stats, cdna_stats)):
        issues.append("发现重复 FASTA ID")
    if genome["missing_main_chromosomes"] != "NA":
        issues.append("需复核主要染色体命名")
    if genome.get("ena_chromosomes_missing", "NA") != "NA" or genome.get("ena_chromosome_length_differences", "NA") != "NA":
        issues.append("主要染色体名称或长度与 ENA 序列报告有差异")
    review = ("features_on_unknown_seqids", "coordinates_out_of_bounds", "malformed_features", "conflicting_gff_ids",
              "unresolved_parent_ids", "cdna_without_gff", "cds_without_gff", "proteins_without_gff", "cds_without_protein",
              "gff_coding_transcripts_without_cds", "gff_coding_transcripts_without_cdna", "gff_proteins_without_fasta", "translation_mismatch")
    if any(cross[field] for field in review) or cross["genome_gff_status"] != "matched":
        issues.append("跨文件存在待核对的差异，见各统计列")
    if cross["gff_non_coding_outside_cdna"]:
        notes.append(f"GFF3 中有 {cross['gff_non_coding_outside_cdna']} 条非编码转录本不在 cDNA 集中，Ensembl 将 ncRNA 单独发布")
    if cross["translation_alternative_start"]:
        notes.append(f"{cross['translation_alternative_start']} 条非 AUG 起始密码子仅首位为甲硫氨酸差异")
    if cross["translation_terminal_incomplete_codon"]:
        notes.append(f"{cross['translation_terminal_incomplete_codon']} 条 CDS 的末尾有 1 或 2 个剩余碱基，完整密码子的翻译与蛋白一致")
    if cross["translation_alternative_start_and_terminal_incomplete_codon"]:
        notes.append(f"{cross['translation_alternative_start_and_terminal_incomplete_codon']} 条 CDS 同时有非 AUG 起始和末尾不完整密码子")
    cross.update(species_id=sid, status="review" if issues else "passed", notes="；".join(issues + notes) or "NA")
    write_tsv(root / f"database/genomes/{sid}/processed/gene_transcript_protein.tsv", MAP_FIELDS, mapping)
    return {"species_id": sid} | genome, [{"species_id": sid} | stat for stat in (protein_stats, cds_stats, cdna_stats, gff_stats)], cross


def refresh_table(path, fields, species, entries):
    kept = [row for row in read_tsv(path) if row["species_id"] not in species]
    write_tsv(path, fields, kept + entries)


def main():
    command = parser("流式验证基因组、注释及跨文件关系")
    command.add_argument("--recheck-files", action="store_true", help="重新读取原始文件并计算校验值")
    command.add_argument("--annotation-only", action="store_true", help="仅试验四类注释的 ID 映射")
    args = command.parse_args()
    root, settings, species = configure(args)
    rows = read_tsv(root / MANIFEST)
    genomes, annotations, relationships = [], [], []
    for sid, config in species.items():
        files = {row["file_type"]: row for row in rows if row["species_id"] == sid and row["file_type"] in CORE}
        modified = False
        try:
            for kind, row in files.items():
                if row["local_path"] != "NA" and (root / row["local_path"]).is_file():
                    if args.recheck_files or row["validation_status"] not in VALIDATED:
                        modified = True
                        try:
                            row.update(verify_file(root / row["local_path"], row, settings))
                            row["download_status"] = "downloaded"
                        except (ValueError, OSError, EOFError, zlib.error) as error:
                            row.update(validation_status="failed", notes=f"重新校验失败：{error}")
                            raise
            if args.annotation_only:
                report = validate_annotation(root, sid, files)
                refresh_table(root / "database/metadata/annotation_pilot.tsv", CROSS_FIELDS, [sid], [report])
                logging.info("%s 注释映射试运行：%s", sid, report["notes"])
                relationships.append(report)
                if modified:
                    write_tsv(root / MANIFEST, FIELDS, rows)
                continue
            if any(kind not in files or files[kind]["validation_status"] not in VALIDATED or
                   not (root / files[kind]["local_path"]).is_file() for kind in CORE):
                raise ValueError("尚缺五类经校验的核心文件")
            logging.info("%s 开始流式统计及跨文件验证", sid)
            genome, annotation, cross = validate_species(root, sid, config, files)
            genomes.append(genome)
            annotations.extend(annotation)
        except (ValueError, OSError, EOFError, IndexError, zlib.error) as error:
            logging.warning("%s 未完成跨文件验证：%s", sid, error)
            cross = {"species_id": sid, "status": "incomplete", "notes": str(error)}
        relationships.append(cross)
        logging.info("%s 质量控制状态：%s", sid, cross["status"])
        if modified:
            write_tsv(root / MANIFEST, FIELDS, rows)
        if args.annotation_only:
            refresh_table(root / "database/metadata/annotation_pilot.tsv", CROSS_FIELDS, [sid], [cross])
            continue
        processed = [row["species_id"] for row in relationships]
        for name, fields, entries in (("genome_statistics", GENOME_FIELDS, genomes),
                                      ("annotation_statistics", ANNOTATION_FIELDS, annotations),
                                      ("cross_file_consistency", CROSS_FIELDS, relationships)):
            refresh_table(root / f"database/metadata/{name}.tsv", fields, processed, entries)
    expected_status = "annotation_checked" if args.annotation_only else "passed"
    return int(any(row["status"] != expected_status for row in relationships))


def validate_annotation(root, sid, files):
    kinds = {"protein", "cds", "cdna", "gff3"}
    if any(kind not in files or files[kind]["validation_status"] not in VALIDATED for kind in kinds):
        raise ValueError("尚缺四类经校验的注释文件")
    paths = {kind: root / files[kind]["local_path"] for kind in kinds}
    gff = scan_gff(paths["gff3"])
    protein, _ = scan_fasta(paths["protein"], "protein")
    cds, _ = scan_fasta(paths["cds"], "cds")
    cdna, _ = scan_fasta(paths["cdna"], "cdna")
    origin = files["gff3"]
    cross, mapping = compare_files(gff, cdna, cds, protein, origin["assembly_name"], origin["assembly_accession"])
    cross.update(species_id=sid, status="annotation_checked", unknown_seqids="NA", features_on_unknown_seqids="NA",
                 coordinates_out_of_bounds="NA", genome_gff_status="pending_genome",
                 notes="已计算四类注释映射和翻译统计，基因组坐标待验证")
    write_tsv(root / f"database/genomes/{sid}/processed/gene_transcript_protein.tsv", MAP_FIELDS, mapping)
    return cross


if __name__ == "__main__":
    raise SystemExit(main())
