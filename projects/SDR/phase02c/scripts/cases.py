"""复查历史病例的蛋白比对、MSU/RAP 坐标及当前 CDS 证据。"""
from collections import defaultdict
import gzip

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

from common_c import B, OUT, ROOT, SDR, flag, load, present, read_tsv, report, save
from families.build_reference_catalog import rice_crosswalk
from families.inputs import annotation, fasta, mapping_path
from methods import joined
from phase02b_audit import coordinates, covered_fraction, local_tblastn
from vitis import mapping as vitis_mapping


def feature_index(path, gene_ids):
    child = defaultdict(list)
    with gzip.open(path,"rt",encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            chrom, _, kind, start, end, _, strand, phase, info = line.rstrip().split("\t")
            if kind not in {"CDS","exon"}:
                continue
            fields = dict(item.split("=",1) for item in info.split(";") if "=" in item)
            for raw in fields.get("Parent","").split(","):
                tx = raw.removeprefix("transcript:")
                if tx in gene_ids:
                    child[kind,tx].append((chrom,int(start),int(end),strand,phase))
    return child


def overlap(start,end,features):
    covered = set()
    for _,a,b,_,_ in features:
        covered.update(range(max(start,a),min(end,b)+1))
    return len(covered)


def trim_translation(genome,features):
    if not features:
        return ""
    strand = features[0][3]
    parts = sorted(features,key=lambda f:f[1],reverse=strand=="-")
    dna = []
    for chrom,lo,hi,sign,_ in parts:
        seq = Seq(genome[chrom][lo-1:hi])
        dna.append(str(seq.reverse_complement() if sign == "-" else seq))
    phase = int(parts[0][4]) if parts[0][4] != "." else 0
    seq = "".join(dna)[phase:]
    return str(Seq(seq[:len(seq)//3*3]).translate()).rstrip("*")


def local(old,new):
    if not old or not new:
        return {}
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-11,extend_gap_score=-1)
    alignments = aligner.align(old.replace("*","X"),new.replace("*","X"))
    if not len(alignments):
        return {}
    best = alignments[0]
    a,b = best.coordinates
    counts = best.counts()
    return dict(local_identity=counts.identities/(counts.identities+counts.mismatches+counts.gaps),
                old_aligned_fraction=(a[-1]-a[0])/len(old),current_aligned_fraction=(b[-1]-b[0])/len(new),
                old_aligned_aa=f"{a[0]+1}-{a[-1]}",current_aligned_aa=f"{b[0]+1}-{b[-1]}",local_score=best.score)


def main():
    entries = load(ROOT / "database/metadata/genome_catalog.json")["species"]
    source = read_tsv(B / "benchmark/Phase02B_Missed_Member_Audit.tsv")
    historical = read_tsv(B / "benchmark/phase02b_history_outcomes.tsv")
    relations = {sid:annotation(mapping_path(ROOT,sid)) for sid in ("At","Os")}
    by_id = {(r["species"],r["historical_gene"],r["historical_protein"]):r["record_id"] for r in historical}
    by_protein = {(r["scope"],r["protein_id"]):r for r in read_tsv(B / "benchmark/sdr_member_evidence.tsv")}
    by_locus = {(r["species"],r["gene_id"]):r for r in read_tsv(OUT / "benchmark/method_member_matrix.tsv")}
    legacy = B / "reference/raw/MSU61.gff3.gz"
    old_genes = coordinates(legacy,True)
    files = entries["Os"]["files"]
    coords = coordinates(ROOT / files["gff3"],False)
    crosswalk = rice_crosswalk(SDR / "reference/raw/RAP-MSU_2026-02-05.txt.gz")
    old = dict(fasta(SDR / "reference/raw/MSU6.1.all.pep.gz"))
    old.update(fasta(SDR / "reference/proteins/sdr_reference_proteins.fasta"))
    old.update(fasta(SDR / "reference/proteins/sdr_negative_controls.fasta"))
    ids = {r["historical_gene"]:by_id.get((r["species"],r["historical_gene"],r["historical_protein"]),
               r["historical_protein"]) for r in source}
    queries = {ids[r["historical_gene"]]:r | {"sequence":old[r["historical_protein"]]} for r in source
               if r["historical_gene"].startswith("LOC_") and r["historical_protein"] in old}
    path = OUT / "runs/case_annotation"
    path.mkdir(exist_ok=True)
    obs, windows = local_tblastn(ROOT,path,queries,old_genes,coords,crosswalk,ROOT / files["genome"])
    candidate_genes = {}
    for r in source:
        rid = ids[r["historical_gene"]]
        g = set()
        for field in ("current_gene_ids","proposed_current_locus"):
            g.update(r[field].split(","))
        g.update(gene for h in obs.get(rid,[]) for gene in h["overlap_genes"].split(","))
        candidate_genes[r["historical_gene"]] = g - {"NA"}
    selected = set().union(*candidate_genes.values())
    transcripts = {ann["transcript_id"]:ann["gene_id"] for linked in relations["Os"].values() for ann in linked
                   if ann["gene_id"] in selected}
    features = feature_index(ROOT / files["gff3"],transcripts)
    chroms = {coords[gid][0] for gid in selected if gid in coords}
    genome = {chrom:seq for chrom,seq in fasta(ROOT / files["genome"]) if chrom in chroms}
    proteome = {sid:dict(fasta(ROOT / entries[sid]["files"]["protein"])) for sid in ("At","Os")}
    cds = dict(fasta(ROOT / files["cds"]))
    isoform_rows, genomic_rows, output = [],[],[]
    for r in source:
        sid,gene,prot = r["species"],r["historical_gene"],r["historical_protein"]
        rid = ids[gene]
        target_genes = candidate_genes[gene]
        mapped = set(r["current_gene_ids"].split(","))-{"NA"}
        hsps = obs.get(rid,[])
        old_seq = old.get(prot,"")
        isoforms = []
        for pid, ann_rows in relations[sid].items():
            for ann in ann_rows:
                gid,tx = ann["gene_id"],ann["transcript_id"]
                if gid not in target_genes:
                    continue
                seq = proteome[sid][pid]
                exons,blocks = features["exon",tx],features["CDS",tx]
                raw_cds = cds.get(ann["cds_fasta_id"],"") if sid == "Os" else ""
                translated = str(Seq(raw_cds[:len(raw_cds)//3*3]).translate()).rstrip("*") if raw_cds else ""
                genomic = trim_translation(genome,blocks)
                ev = by_protein.get((sid,pid),{})
                isoforms.append(dict(case_id=rid,species=sid,gene_id=gid,transcript_id=tx,protein_id=pid,
                     is_current_mapping=gid in mapped,protein_length=len(seq),official_translation=ann["translation_status"],
                     chromosome=ann["seqid"],strand=coords.get(gid,("NA",)*4)[3],
                     exon_coordinates=";".join(f"{a}-{b}" for _,a,b,_,_ in sorted(exons)) or "NA",
                     cds_coordinates_and_phase=";".join(f"{a}-{b}:{ph}" for _,a,b,_,ph in sorted(blocks)) or "NA",
                     cds_translation_match=(translated == seq) if translated else "NA",
                     genome_cds_translation_match=(genomic == seq) if genomic else "NA",
                     identity=ev.get("status","unreported"),family=ev.get("family","NA"),core_pfam=ev.get("core_pfam","NA"),
                     broad_pfam=ev.get("broad_pfam","NA"),competitor=ev.get("competing_pfam","NA"),
                     far_pair=ev.get("far_architecture","NA"), **local(old_seq,seq)))
        isoform_rows.extend(isoforms)
        off_cds = []
        for h in hsps:
            lo,hi = sorted((int(h["genome_start"]),int(h["genome_end"])))
            same = {tx for tx,gid in transcripts.items() if gid in target_genes and gid in coords and
                    coords[gid][0] == h["chromosome"] and coords[gid][3] == h["strand"]}
            eligible_exons = [f for tx in same for f in features["exon",tx]]
            eligible_cds = [f for tx in same for f in features["CDS",tx]]
            in_exon,in_cds = overlap(lo,hi,eligible_exons),overlap(lo,hi,eligible_cds)
            if not in_cds and float(h["pident"]) >= 80:
                off_cds.append(f"{h['chromosome']}:{lo}-{hi}({h['strand']})")
            genomic_rows.append(h | dict(case_id=rid,exon_overlap_nt=in_exon,cds_overlap_nt=in_cds,
                                         outside_matched_cds_nt=hi-lo+1-in_cds))
        hits = [by_locus[sid,g] for g in mapped if (sid,g) in by_locus]
        status = "review"
        reason = "历史映射或基因模型仍需依据转录证据复核"
        if gene in {"AT3G44540","AT5G22420"} and any(flag(x["far_pair"]) for x in isoforms):
            status,reason = "recovered_architecture","至少一个当前异构体具有 FAR 成对架构"
        elif prot in {"Q9FX01","A3C4S4"}:
            status,reason = "experimental_development_positive","实验阳性且现行蛋白有完全一致映射，家族分数单独核对"
        elif prot == "Q9SN86":
            status,reason = "experimental_development_negative","精确映射的苹果酸脱氢酶负例，宽 Pfam 需审查，分类器仍有歧义"
        elif r["disposition"] == "same_chromosome_exact_candidate":
            status,reason = "same_chromosome_mapping_supported","同染色体与基因组比对支持主映射，异位相同蛋白保留"
        elif any(flag(h["method_D"]) for h in hits) and len(mapped)==1:
            status,reason = "current_SDR_supported_model_review","当前位点有 SDR 证据，历史蛋白边界和外显子差异待核实"
        elif off_cds:
            reason = "同源片段可落在当前 CDS 之外，编码能力和剪接缺少独立转录证据"
        old_coord = old_genes.get(gene,("NA",)*4)
        window = windows.get(rid,{})
        output.append(dict(case_id=rid,species=sid,historical_gene=gene,historical_protein=prot,
             historical_family=r["family"],previous_disposition=r["disposition"],previous_explanation=r["explanation"],
             old_coordinates=":".join(map(str,old_coord)),old_length=len(old_seq) if old_seq else r["old_length"],
             gff_window=":".join(str(window.get(k,"NA")) for k in ("chromosome","start","end")),
             current_gene_ids=r["current_gene_ids"],candidate_genes=joined(target_genes),candidate_isoforms=len(isoforms),
             current_coordinates=joined(g+":"+":".join(map(str,coords[g])) for g in target_genes if g in coords),
             current_lengths=r["current_lengths"], new_hsp_count=len(hsps),
             new_hsp_query_coverage=covered_fraction([(int(h["qstart"]),int(h["qend"])) for h in hsps],len(old_seq)) if hsps else "NA",
             same_historical_strand_hits=sum(h["strand"] == old_coord[3] for h in hsps),
             outside_CDS_homology=joined(off_cds), method_A=any(x["method_A"]=="True" for x in hits) if hits else "NA",
             method_B=any(x["method_B"]=="True" for x in hits) if hits else "NA",
             method_C=any(x["method_C"]=="True" for x in hits) if hits else "NA",
             method_D=any(x["method_D"]=="True" for x in hits) if hits else "NA",
             status=status,interpretation=reason))
    save("benchmark/member_case_resolution.tsv",list(output[0]),output)
    save("benchmark/member_case_isoforms.tsv",list(dict.fromkeys(k for r in isoform_rows for k in r)),isoform_rows)
    save("benchmark/member_case_genomic_hsps.tsv",list(genomic_rows[0]),genomic_rows)
    vitis = [r for r in read_tsv(B / "reference/sdr_reference_metadata.tsv") if r["species"] == "Vitis"]
    vitis_counts = vitis_mapping(vitis)
    focal = {"LOC_Os03g30870","LOC_Os04g22380","LOC_Os02g38440","LOC_Os11g25220"}
    focus_ids = {ids[gene]:gene for gene in focal}
    focus_notes = "\n".join(
        f"- {focus_ids[r['case_id']]} · {r['protein_id']} 当前 {r['protein_length']} aa。"
        f"局部比对一致性 {r['local_identity']:.1%}，旧序列覆盖 {r['old_aligned_fraction']:.1%}，"
        f"当前序列覆盖 {r['current_aligned_fraction']:.1%}。GFF3 同链 CDS 拼接翻译与当前蛋白一致为 "
        f"{r['genome_cds_translation_match']}。"
        for r in isoform_rows if r["case_id"] in focus_ids and r["is_current_mapping"] and "local_identity" in r)
    table = "\n".join(f"| {r['historical_gene']} | {r['old_length']} | {r['current_lengths']} | "
                      f"{r['same_historical_strand_hits']}/{r['new_hsp_count']} | {r['status']} |" for r in output)
    report("Historical_Member_Audit.md",f"""
# 历史成员与注释异常

逐一核查 {len(output)} 个既有案例。复用本地 Release 63 蛋白、CDS、GFF3、基因组及历史 MSU 6.1 注释和 RAP–MSU 对照表。根据附近映射锚点取窗口重跑 TBLASTN（E ≤ 1e-5），保留正反链、外显子和 CDS 的重叠核算。当前 CDS 独立从同链基因组坐标拼接翻译，比对正式 CDS 及蛋白。历史蛋白和当前异构体的本地比对使用 BLOSUM62，开缺口 -11、延伸 -1。HSP 覆盖为历史查询坐标并集；窗口内近缘基因和反链 HSP 均保留。

| 历史座 | 旧蛋白长度 | 原映射记录的当前长度 | 同历史链 HSP / 总 HSP | 结论 |
|---|---:|---|---:|---|
{table}

短模型按当前 CDS/翻译与历史序列局部对应进行判断。CDS 外同源片段支持进一步检查缺失外显子、邻座或历史注释来源。它们不足以确定具有真实剪接的转录本。

{focus_notes}

葡萄使用同一 PN40024 12X.2 组装上的两套 Grapedia 坐标转移。将旧 GSVIVT 转录本与 v1 用同链、双向 CDS 重叠 ≥80% 连接，核对本地 Ensembl v1 蛋白 ID。状态为 {dict(vitis_counts)}。坐标候选保留为后续验证入口，当前没有把替代蛋白当作恢复的历史原序列或新增 HMM 种子。[Grapedia 原始档案](https://grapedia.org/files-download/)

[逐例结论](../benchmark/member_case_resolution.tsv) · [异构体、外显子和翻译](../benchmark/member_case_isoforms.tsv) · [逐 HSP 重叠](../benchmark/member_case_genomic_hsps.tsv) · [葡萄映射](../benchmark/vitis_historical_mapping.tsv) · [葡萄逐转录本重叠](../benchmark/vitis_mapping_links.tsv)
""")


if __name__ == "__main__":
    main()
