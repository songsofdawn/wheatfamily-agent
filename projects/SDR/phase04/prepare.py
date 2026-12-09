"""用官方坐标和蛋白创建局部锚点搜索空间。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote

from common import A, AUDIT, B, C, CORE, DIAMOND, FIELDS, OUT, RUN, SDR, SPECIES, WINDOW, emit, fasta, key, manifest, members, put_fasta, sha, tsv


def lineage(species, chrom):
    if species in ("Ta", "Td", "Tdic"):
        match = re.fullmatch(r"(?:chr)?[1-7]([ABD])", chrom, re.I)
        return species + match[1].upper() if match else species + "_unplaced"
    return species


def placed(species, chrom):
    return bool(re.fullmatch(r"(?:chr)?[1-7](?:[ABDRH])?", chrom, re.I))


def positions(path, gene_ids):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, _, attr = line.rstrip("\r\n").split("\t")
            if feature not in ("gene", "pseudogene"):
                continue
            gff_id = unquote(attr.partition("ID=")[2].split(";", 1)[0])
            if gff_id in gene_ids:
                yield gene_ids[gff_id], (chrom, int(start), int(end), strand)


def prepare():
    source = manifest()
    focals = defaultdict(set)
    focal_proteins = {}
    for family in (*CORE, AUDIT):
        for cohort in (("provisional", "strict") if family in CORE else ("provisional",)):
            for r in members(family, cohort):
                focals[r["species"]].add(r["gene_id"])
                focal_proteins[r["species"], r["original_id"]] = key(r)
    maps = defaultdict(list)
    for phase, species in ((B, ("Ta", "Td", "Tu", "Sc")), (SDR / "phase03bt", ("Aet", "Tdic", "Hv"))):
        for r in tsv(phase / "inventory/gene_transcript_mapping.tsv"):
            if r["species"] in species:
                maps[r["species"]].append(r)
    coordinates, isoforms, focal_sequences = [], [], {}
    query_sequences = []
    db_paths = {}
    for species in SPECIES:
        isoforms.extend(r for r in maps[species] if r["gene_id"] in focals[species])
        proteins = {r["protein_id"]: r["gene_id"] for r in maps[species] if r["mapping_status"] == "mapped"}
        genes = set(proteins.values())
        gene_ids = {r["gff_gene_id"]: r["gene_id"] for r in maps[species] if r["gene_id"] in genes}
        coords = dict(positions(Path(source[species, "gff3"]["local_path"]), gene_ids))
        if genes - coords.keys():
            raise RuntimeError((species, "GFF", list(genes - coords.keys())[:10]))
        reps = {}
        for protein, seq in fasta(Path(source[species, "protein"]["local_path"])):
            gene = proteins[protein]
            normalized = seq.rstrip(b"*").upper().replace(b"*", b"X")
            if (species, protein) in focal_proteins:
                focal_sequences[f"{species}|{protein}"] = normalized
            if gene not in reps or (len(normalized), protein) > (len(reps[gene][1]), reps[gene][0]):
                reps[gene] = (protein, normalized)
        if genes != reps.keys() or not focals[species] <= genes:
            raise RuntimeError((species, "FASTA", list(genes - reps.keys())[:10]))
        by_chrom = defaultdict(list)
        for gene, coord in coords.items():
            by_chrom[coord[0]].append(gene)
        query = set()
        for chrom, order in sorted(by_chrom.items()):
            order.sort(key=lambda gene: (*coords[gene][1:3], gene))
            for rank, gene in enumerate(order):
                if gene in focals[species]:
                    query.update(order[max(0, rank-WINDOW):rank+WINDOW+1] if placed(species, chrom) else (gene,))
                _, start, end, strand = coords[gene]
                coordinates.append(dict(species=species, gene_id=gene, chromosome=chrom, start=start, end=end,
                                        strand=strand, rank=rank, lineage=lineage(species, chrom),
                                        placed=placed(species, chrom), representative_protein=reps[gene][0]))
        query_sequences.extend((f"{species}|{gene}", reps[gene][1]) for gene in sorted(query))
        db_paths[species] = RUN / f"{species}.faa"
        put_fasta(db_paths[species], ((f"{species}|{gene}", reps[gene][1]) for gene in sorted(reps)))
        print(f"{species}：{len(reps)} 座，{len(query)} 座纳入邻域查询", flush=True)
    if len(focal_proteins) != len(focal_sequences):
        raise RuntimeError("目标异构体序列缺失")
    emit(RUN / "coordinates.tsv", coordinates)
    emit(OUT / "target_isoform_mapping.tsv", isoforms)
    put_fasta(RUN / "neighbors.faa", query_sequences)
    put_fasta(RUN / "focal.faa", sorted(focal_sequences.items()))
    return db_paths


def search(db_paths, threads=3):
    commands = {}
    for name, source in {**db_paths, "focal": RUN / "focal.faa"}.items():
        options = [
            ["makedb", "--in", source.name, "--db", name, "--threads", str(threads)],
            ["blastp", "--query", ("focal.faa" if name == "focal" else "neighbors.faa"),
             "--db", name, "--out", f"{name}.hits.tmp", "--threads", str(threads),
             "--sensitive", "--evalue", "1e-8", "--max-target-seqs", "100" if name == "focal" else "40",
             "--max-hsps", "1", "--outfmt", "6", *FIELDS]]
        commands[name] = options
    (RUN / "diamond_commands.json").write_text(json.dumps(commands, indent=2), encoding="utf-8")
    (RUN / "diamond_version.txt").write_bytes(subprocess.check_output([DIAMOND, "version"]))

    def run(name):
        with (RUN / f"{name}.log").open("wb") as handle:
            for cmd in commands[name]:
                subprocess.run([DIAMOND, *cmd], cwd=RUN, stdout=handle, stderr=subprocess.STDOUT, check=True)
        (RUN / f"{name}.hits.tmp").replace(RUN / f"{name}.hits.tsv")
        print(f"{name}：蛋白邻域搜索完成", flush=True)

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(run, commands))


if __name__ == "__main__":
    RUN.mkdir(exist_ok=True)
    search(prepare())
