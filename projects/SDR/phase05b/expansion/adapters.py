"""逐材料读取 GFF3、官方序列和染色体背景。"""

from collections import Counter, defaultdict
import gzip

from shared import (BACKGROUND, GENOME_STATS, ROOT, NA, Feature, fasta_records, main_chromosome,
                    rel, rows, scan_genome, without_namespace)
from validate_genomes import attributes, relation_values

ORGANELLES = {"mt","pt","chrm","chrc","chrmtdna","chloroplast","mitochondrion","mitochondrial","plastid"}
PARTS = {"exon","CDS","five_prime_UTR","three_prime_UTR","five_prime_utr","three_prime_utr","UTR"}
TX_TYPES = {"mRNA","transcript","ncRNA","lnc_RNA","tRNA","rRNA","pseudogenic_transcript"}


def tx_id(feature):
    return feature.attrs.get("transcript_id", without_namespace(feature.key))


def protein_id(feature):
    return feature.attrs.get("protein_id", without_namespace(feature.key))


def read_annotation(path, frozen):
    regions = defaultdict(list)
    for row in frozen:
        regions[row["chromosome"]].append((int(row["start"]),int(row["end"])))
    genes, transcripts, local, cds_links = {}, {}, [], defaultdict(set)
    duplicate_gene, duplicate_tx, maximum = set(), set(), Counter()
    sequence_regions = {}
    with gzip.open(path,"rt",encoding="utf8") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("##sequence-region"):
                _, name, start, end = line.split()
                sequence_regions[name] = (int(start),int(end))
            if line.startswith("#") or not line.strip():
                continue
            name, _, kind, lo, hi, _, strand, phase, attrs = line.rstrip("\r\n").split("\t")
            lo, hi = int(lo), int(hi)
            maximum[name] = max(hi,maximum[name])
            near = any(lo <= right and hi >= left for left,right in regions.get(name, ()))
            if not near and kind not in {"gene","mRNA","transcript","CDS"}:
                continue
            feature = Feature(name,kind,lo,hi,strand,phase,attributes(attrs))
            parents = relation_values(feature.attrs,"Parent")
            if near:
                local.append(feature)
            if kind == "gene" and feature.attrs.get("biotype") == "protein_coding":
                if feature.key in genes:
                    duplicate_gene.add(feature.key)
                genes[feature.key] = (name,strand)
            elif kind in ("mRNA","transcript"):
                if feature.key in transcripts:
                    duplicate_tx.add(feature.key)
                transcripts[feature.key] = (tx_id(feature),parents,name,strand)
            elif kind == "CDS":
                for parent in parents:
                    cds_links[parent].add((name,strand,protein_id(feature),phase in {"0","1","2"},lo >= 1 and hi >= lo))
    return local, genes, transcripts, cds_links, maximum, sequence_regions, duplicate_gene, duplicate_tx


def collect_fasta(path, candidates):
    headers, data, duplicates = set(), {}, set()
    for header, seq in fasta_records(path):
        name = header[0]
        if name in headers:
            duplicates.add(name)
        headers.add(name)
        if name in candidates:
            data.setdefault(name,seq)
    return headers - duplicates, data, duplicates


def linked_targets(features, frozen):
    wanted = {r["gene_id"]:r["stable_locus_key"] for r in frozen}
    genes, children = defaultdict(list), defaultdict(list)
    for feature in features:
        gene_name = feature.attrs.get("gene_id",without_namespace(feature.key))
        if feature.kind == "gene" and gene_name in wanted:
            genes[wanted[gene_name]].append(feature)
        for parent in relation_values(feature.attrs,"Parent"):
            children[parent].append(feature)
    return genes,children


def coding_background(genes, transcripts, cds_links, cds_ids, peptide_ids, duplicate_gene, duplicate_tx):
    supported = set()
    for raw, (tid, parents, seqid, strand) in transcripts.items():
        links = cds_links.get(raw)
        if raw in duplicate_tx or not links or tid not in cds_ids or strand not in {"+","-"}:
            continue
        proteins = {link[2] for link in links}
        if len(proteins) != 1:
            continue
        if all((chrom,direction) == (seqid,strand) and pid in peptide_ids and phase and valid
               for chrom,direction,pid,phase,valid in links):
            supported.update(parent for parent in parents
                             if parent not in duplicate_gene and genes.get(parent) == (seqid,strand))
    return Counter(genes[key][0] for key in supported), supported


def denominators(species, cfg, source, lengths, background, genes, regions):
    expected = next(r for r in rows(GENOME_STATS) if r["species_id"] == species)
    assembly = ROOT / f"database/genomes/{species}/metadata/sequence_report.txt"
    report = {r["sequence-name"]:r for r in rows(assembly)}
    ena = {main_chromosome(name):int(r["sequence-length"]) for name,r in report.items()
           if r["sequence-role"] == "assembled-molecule" and r["replicon-type"] == "Chromosome"}
    required = {main_chromosome(str(n)) for n in cfg["main_chromosomes"]}
    major = {n:main_chromosome(n) for n in lengths if main_chromosome(n) in required}
    assert set(major.values()) == required and len(major) == len(required)
    assert len(lengths)==int(expected["sequence_count"]) and sum(lengths.values())==int(expected["total_bases"])
    claimed = Counter(seqid for seqid,strand in genes.values())
    historic = next(r for r in rows(BACKGROUND) if r.get("species_id",r.get("species"))==species)
    component, by_group = {}, defaultdict(set)
    chromosome_rows = []
    composition = cfg["genome_composition"]
    for seqid in lengths:
        role = report.get(seqid,{}).get("sequence-role",NA)
        if seqid in major:
            norm = major[seqid]
            category = "chromosome"
            sub = composition[0] if composition == "AA" else norm[-1]
            by_group["subgenome",sub].add(seqid)
            check = "FASTA_and_ENA" if ena.get(norm)==lengths[seqid] else "ENA_mismatch_or_missing"
            chromosome_rows.append((category,seqid,{seqid},sub,check))
        elif seqid.lower() in ORGANELLES or report.get(seqid,{}).get("replicon-type","").lower() in ORGANELLES:
            category,sub = "organelle",NA
        elif role in {"alternate-scaffold","patch","fix-patch","novel-patch"}:
            category,sub = "other",NA
        else:
            category,sub = "unplaced",NA
        if category != "chromosome":
            by_group[category,category].add(seqid)
        component[seqid] = (category, sub)
    for kind in ("unplaced","other","organelle"):
        by_group.setdefault((kind,kind),set())
    by_group["total","all_sequences"] = set(lengths)
    groups = chromosome_rows + [(kind,name,ids,name if kind=="subgenome" else NA,"FASTA")
                                for (kind,name),ids in sorted(by_group.items())]
    result = []
    for category,name,ids,sub,check in groups:
        total = sum(background[k] for k in ids)
        result.append(dict(species_id=species,assembly=source["genome"]["assembly_accession"],
                           annotation=source["gff3"]["annotation_version"],group_type=category,group_id=name,subgenome=sub,
                           sequence_count=len(ids),span_bp=sum(lengths[k] for k in ids),coding_loci=total,
                           gff_coding_loci=sum(claimed[k] for k in ids),
                           historic_03b2_coding=int(historic["coding_genes"]) if category=="total" else NA,
                           difference_03b2=total-int(historic["coding_genes"]) if category=="total" else NA,
                           length_check=check, source_ena=rel(assembly),source_genome=source["genome"]["local_path"],
                           source_gff3=source["gff3"]["local_path"],
                           gff_lengths_agree=all(regions[k]==(1,lengths[k]) for k in ids if k in regions),
                           gff_regions_declared=sum(k in regions for k in ids)))
    return result,component


def ingest(species,cfg,sources,frozen,evidence):
    paths = {kind:ROOT/r["local_path"] for kind,r in sources.items()}
    annotation = read_annotation(paths["gff3"],frozen)
    features, genes, transcripts, cds_links, bounds, regions, dup_genes, dup_tx = annotation
    loci, children = linked_targets(features,frozen)
    spans = defaultdict(list)
    for key, matches in loci.items():
        if len(matches)==1:
            gene, = matches
            spans[gene.seqid].append((gene.start,gene.end,key))
    lengths,windows = scan_genome(paths["genome"],spans)
    bad_bounds = sorted(k for k,v in bounds.items() if v>lengths.get(k,0))
    if bad_bounds:
        raise ValueError(f"GFF3/FASTA 范围冲突 {species} {bad_bounds[:10]}")
    cds_requests = {tx_id(f) for f in features if f.kind in TX_TYPES}
    pep_requests = {protein_id(f) for f in features if f.kind=="CDS"}
    cds_requests.update(r["cds_fasta_id"] for r in evidence)
    pep_requests.update(r["protein_id"] for r in evidence)
    cds_ids,cds,cds_dupes = collect_fasta(paths["cds"],cds_requests)
    pep_ids,pep,pep_dupes = collect_fasta(paths["protein"],pep_requests)
    counts,included = coding_background(genes,transcripts,cds_links,cds_ids,pep_ids,dup_genes,dup_tx)
    den,component = denominators(species,cfg,sources,lengths,counts,genes,regions)
    diagnostics = dict(gff_duplicate_gene_ids=len(dup_genes),gff_duplicate_transcript_ids=len(dup_tx),
                       cds_duplicate_ids=len(cds_dupes),protein_duplicate_ids=len(pep_dupes),
                       gff3_seqids=len(bounds),genome_seqids=len(lengths),matched_gene_ids=sum(len(v)==1 for v in loci.values()),
                       coding_loci=len(included),main_ena_matches=sum(r["length_check"]=="FASTA_and_ENA" for r in den),
                       main_chromosomes=sum(r["group_type"]=="chromosome" for r in den))
    return loci,children,windows,lengths,cds,pep,cds_dupes,pep_dupes,den,component,diagnostics
