"""逐段从官方基因组重建争议座转录本与 CDS。"""
from collections import defaultdict
import gzip
from hashlib import sha256 as digest
from itertools import combinations

from Bio.Seq import Seq

from phase23_shared import AUDIT, MANUAL, ROOT, TARGETS, emit, fasta, fasta_records, read_json, relative, require, sha256, tsv
from validate_genomes import attributes, compare_translation, relation_values


def region(path, chrom, left, right):
    """按坐标在压缩 FASTA 内流式读取目标区间。"""
    parts = []
    offset = 0
    current = False
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if current:
                    break
                current = line[1:].split()[0].decode() == chrom
                continue
            if current:
                seq = line.strip()
                end = offset + len(seq)
                if end >= left and offset < right:
                    parts.append(seq[max(0, left - 1 - offset):right - offset])
                offset = end
                if offset >= right:
                    break
    result = b"".join(parts).upper().decode()
    require(len(result) == right - left + 1, f"无法提取 {chrom}:{left}-{right}")
    return result


def extract(path, ids):
    found = {h[0]: seq.decode() for h, seq in fasta_records(path) if h[0] in ids}
    require(found.keys() == ids, f"未匹配 {relative(path)} 的官方 ID：{ids - found.keys()}")
    return found


def match_span(features, piece):
    return "".join(piece(a, b) for a, b, _ in features)


def main():
    out = AUDIT / "splice"
    out.mkdir(exist_ok=True)
    records, junctions, pairs, inputs = [], [], [], []
    meta = read_json(ROOT / "database/metadata/genome_catalog.json")["species"]
    for sid, gene in zip(("Aet", "Tu"), TARGETS):
        members = [r for r in tsv(MANUAL / "isoform_inventory.tsv") if r["gene_id"] == gene]
        ids = {r["gff_transcript_id"] for r in members}
        files = {k: ROOT / v for k, v in meta[sid]["files"].items()}
        mapping = ROOT / f"database/genomes/{sid}/processed/gene_transcript_protein.tsv"
        maps = {r["gff_transcript_id"]: r for r in tsv(mapping) if r["gff_transcript_id"] in ids}
        require(set(maps) == ids, f"{gene} 映射不完整")
        source_gff, grouped = [], defaultdict(list)
        gene_id = "gene:" + gene
        with gzip.open(files["gff3"], "rt", encoding="utf-8") as handle:
            for line in handle:
                if gene not in line or line.startswith("#"):
                    continue
                cols = line.rstrip("\r\n").split("\t")
                attrs = attributes(cols[8])
                parents = set(relation_values(attrs, "Parent"))
                feature = attrs.get("ID", "")
                if feature in ids or feature == gene_id or parents & (ids | {gene_id}):
                    source_gff.append(line.rstrip("\r\n"))
                    for tid in (parents & ids) | ({feature} & ids):
                        grouped[tid].append(cols)
        require(set(grouped) == ids, f"{gene} GFF 转录本不完整")
        (out / f"{sid}_official_features.gff3").write_text(
            "##gff-version 3\n" + "\n".join(source_gff) + "\n", encoding="utf-8")
        cdnas = extract(files["cdna"], {r["cdna_fasta_id"] for r in maps.values()})
        cdss = extract(files["cds"], {r["cds_fasta_id"] for r in maps.values()})
        proteins = extract(files["protein"], {r["protein_fasta_id"] for r in maps.values()})
        coords = [row for vals in grouped.values() for row in vals]
        chroms, strands = {r[0] for r in coords}, {r[6] for r in coords}
        require(len(chroms) == len(strands) == 1, f"{gene} GFF 分段参考或链不一致")
        chrom, strand = next(iter(chroms)), next(iter(strands))
        left, right = min(int(r[3]) for r in coords), max(int(r[4]) for r in coords)
        genomic = region(files["genome"], chrom, left, right)

        def piece(a, b):
            seq = genomic[a-left:b-left+1]
            return str(Seq(seq).reverse_complement()) if strand == "-" else seq

        structures = {}
        for member in sorted(members, key=lambda r: r["protein_id"]):
            tid = member["gff_transcript_id"]
            mapped = maps[tid]
            parts = {kind: sorted({(int(r[3]), int(r[4]), r[7]) for r in grouped[tid] if r[2] == kind},
                                  reverse=strand == "-") for kind in ("exon","CDS")}
            exons, coding = parts["exon"], parts["CDS"]
            require(exons and coding, f"{tid} 缺少 exon 或 CDS")
            raw_cdna, raw_cds = cdnas[mapped["cdna_fasta_id"]], cdss[mapped["cds_fasta_id"]]
            pep = proteins[member["protein_id"]]
            require(digest(pep.encode()).hexdigest() == member["sequence_sha256"], f"{tid} 官方蛋白摘要不同")
            rebuilt_cdna, rebuilt_cds = match_span(exons,piece), match_span(coding,piece)
            phase = int(coding[0][2])
            expected_phases = []
            bases = -phase
            for a,b,p in coding:
                expected_phases.append(str((-bases) % 3))
                bases += b-a+1
            translated = str(Seq(raw_cds[:len(raw_cds)//3*3]).translate())
            reconstructed = str(Seq(rebuilt_cds[phase:phase+(len(rebuilt_cds)-phase)//3*3]).translate())
            peptide_match = translated.removesuffix("*") == pep.removesuffix("*")
            genome_translation_match = reconstructed.removesuffix("*") == pep.removesuffix("*")
            translation_review=compare_translation(rebuilt_cds[phase:].encode(),pep.encode(),seqid=chrom)
            compatible=genome_translation_match or translation_review in {
                "alternative_start","alternative_start_and_terminal_incomplete_codon"}
            introns = set()
            for (a,b,_),(c,d,_) in zip(exons,exons[1:]):
                lo,hi = (d+1,a-1) if strand == "-" else (b+1,c-1)
                intron = piece(lo,hi)
                motif = intron[:2] + "-" + intron[-2:] if len(intron)>=4 else "NA"
                introns.add((lo,hi))
                junctions.append(dict(species=sid,gene_id=gene,protein_id=member["protein_id"],chromosome=chrom,
                                      strand=strand,intron_start=lo,intron_end=hi,splice_dinucleotides=motif,
                                      canonical=motif in {"GT-AG","GC-AG","AT-AC"}))
            same_cds = rebuilt_cds == raw_cds
            trimmed_cds = rebuilt_cds[phase:] == raw_cds
            cdna_match = rebuilt_cdna == raw_cdna
            cds_phase_ok = expected_phases == [row[2] for row in coding]
            tier = ("consistent_model_read_support_unknown" if cdna_match and (same_cds or trimmed_cds) and
                    cds_phase_ok and compatible else "model_discrepancy_requires_review")
            records.append(dict(species=sid,gene_id=gene,protein_id=member["protein_id"],transcript_id=member["transcript_id"],
                gff_transcript_id=tid,cdna_fasta_id=mapped["cdna_fasta_id"],cds_fasta_id=mapped["cds_fasta_id"],
                strand=strand,exon_count=len(exons),coding_exon_count=len(coding),exons="|".join(f"{a}-{b}" for a,b,_ in exons),
                coding_features="|".join(f"{a}-{b}:{p}" for a,b,p in coding),
                cdna_nt=len(raw_cdna),cds_nt=len(raw_cds),protein_aa=len(pep.rstrip("*")),phase_continuity=cds_phase_ok,
                genome_exons_match_cdna=cdna_match,genome_cds_exact=same_cds,genome_cds_after_initial_phase_matches=trimmed_cds,
                cds_is_contiguous_substring_of_cdna=raw_cds in raw_cdna,official_cds_translation_matches=peptide_match,
                genome_cds_translation_matches=genome_translation_match,
                reconstruction_translation_status=translation_review,
                starting_codon=raw_cds[:3],last_codons=raw_cds[-6:],internal_stops=translated.removesuffix("*").count("*"),
                archived_translation_status=member["translation_status"],cds_integrity=member["cds_integrity"],
                archived_protein_model=member["model_integrity"],model_consistency=tier,
                experimental_transcript_support="not_assessed"))
            structures[member["protein_id"]] = (exons, coding, introns, pep.rstrip("*"))
        for (p1,(e1,c1,j1,s1)),(p2,(e2,c2,j2,s2)) in combinations(structures.items(),2):
            pairs.append(dict(species=sid,gene_id=gene,protein_1=p1,protein_2=p2,
                identical_exon_intervals=e1==e2,identical_cds_intervals_and_phase=c1==c2,identical_protein=s1==s2,
                shared_junctions=len(j1 & j2),only_1="|".join(f"{a}-{b}" for a,b in sorted(j1-j2)) or "NA",
                only_2="|".join(f"{a}-{b}" for a,b in sorted(j2-j1)) or "NA",
                shorter_is_substring=min((s1,s2),key=len) in max((s1,s2),key=len)))
        fasta(out / f"{sid}_official_cdna.fasta",cdnas.items())
        fasta(out / f"{sid}_official_cds.fasta",cdss.items())
        fasta(out / f"{sid}_official_protein.fasta",proteins.items())
        fasta(out / f"{sid}_genomic_interval.fasta",[(f"{chrom}:{left}-{right}", genomic)])
        for kind, path in (*files.items(),("id_map",mapping)):
            inputs.append(dict(species=sid,role=kind,path=relative(path),bytes=path.stat().st_size,sha256=sha256(path)))
        print(f"{sid}/{gene} 已重建 {len(members)} 条注释转录本", flush=True)
    emit(out / "transcript_reconstruction.tsv", records)
    emit(out / "junctions.tsv", junctions)
    emit(out / "isoform_pair_structures.tsv", pairs)
    emit(out / "input_manifest.tsv", inputs)


if __name__ == "__main__":
    main()
