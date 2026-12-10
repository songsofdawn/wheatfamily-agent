"""用 Biopython PSSM 对两个可用上游窗口做双链扫描。"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import shutil
import sqlite3

import numpy as np
from Bio import SeqIO, __version__, motifs
from Bio.Seq import Seq
from Bio.motifs.matrix import PositionSpecificScoringMatrix

from phase_common import OUT, PUBLIC, KEY, NA, load, pack, sha_file, table, unique

PFM = PUBLIC/"JASPAR2024_CORE_plants_non-redundant_pfms_jaspar.txt"
SQL = PUBLIC/"JASPAR2024.sql.gz"
WIDTHS = (2000,1000)
P_LIMIT = 1e-4
Q_LIMIT = .05
BG = dict.fromkeys("ACGT",.25)
SCORE_SCALE = 100


def metadata():
    db = sqlite3.connect(":memory:")
    db.executescript("CREATE TABLE MATRIX (id integer, collection text, base_id text, version integer, name text);"
                     "CREATE TABLE MATRIX_ANNOTATION (id integer, matrix_id integer, tag text, value text);")
    with gzip.open(SQL,"rt",encoding="utf8") as source:
        db.executescript("".join(line for line in source if line.startswith(
            ("INSERT INTO MATRIX VALUES(","INSERT INTO MATRIX_ANNOTATION VALUES("))))
    out = {}
    for mid,model,tag,value in db.execute("SELECT m.id,m.base_id||'.'||m.version,a.tag,a.value FROM MATRIX m "
                                         "JOIN MATRIX_ANNOTATION a ON a.matrix_id=m.id WHERE m.collection='CORE' "
                                         "AND a.tag IN ('family','class','tax_group','type','medline')"):
        out.setdefault(model,defaultdict(list))[tag].append(value)
    return out


def adjust_histogram(p,counts):
    # 同分数位置一并排序。BH 的累计最小值使用全部实际位置。
    ranks = np.cumsum(counts[::-1])[::-1]
    total = int(ranks[0])
    ratios = np.ones(len(counts))
    observed = counts>0
    ratios[observed] = np.minimum(1,p[observed]*total/ranks[observed])
    return np.minimum.accumulate(ratios),total


def discrete_background(pssm):
    # 用同一整数 PSSM 做点位扫描与零假设分布计算。
    weights = np.rint(np.asarray([pssm[b] for b in "ACGT"])*SCORE_SCALE).astype(int)
    weights -= weights.min(axis=0)
    density = np.array([1.])
    for col in weights.T:
        previous = density
        density = np.zeros(len(previous)+int(max(col)))
        for shift in col:
            density[shift:shift+len(previous)] += previous*.25
    assert np.isclose(density.sum(),1,atol=1e-10) and density[-1]>0
    discrete = PositionSpecificScoringMatrix("ACGT",dict(zip("ACGT",weights.tolist(),strict=True)))
    return discrete,np.clip(np.cumsum(density[::-1])[::-1],0,1)


def scan_model(model,sequences,meta):
    model.pseudocounts = .5
    pssm = model.pssm
    length = len(model)
    discrete,p = discrete_background(pssm)
    pssms = {"+":(pssm,discrete),"-":(pssm.reverse_complement(),discrete.reverse_complement())}
    hits, tests = [],[]
    for window,sequence_rows in sequences.items():
        hist = np.zeros(len(p),dtype=np.int64)
        partial = []
        for interval,seq in sequence_rows:
            if len(seq)<length:
                continue
            for strand,(raw_scorer,scorer) in pssms.items():
                score = np.atleast_1d(scorer.calculate(seq))
                valid = np.flatnonzero(np.isfinite(score))
                bins = score[valid].astype(int)
                hist += np.bincount(bins,minlength=len(p))
                raw_score = np.atleast_1d(raw_scorer.calculate(seq))
                for ix in np.flatnonzero(p[bins]<=P_LIMIT):
                    start = int(valid[ix])
                    match = seq[start:start+length]
                    low,high = int(interval["usable_start"]),int(interval["usable_end"])
                    if interval["strand"]=="+":
                        genomic_start = low+start
                    else:
                        genomic_start = high-start-length+1
                    genomic_end = genomic_start+length-1
                    tss = int(interval["annotation_5prime"])
                    distal = genomic_start-tss if interval["strand"]=="+" else tss-genomic_end
                    partial.append((int(bins[ix]),{
                        KEY:interval[KEY],"species_id":interval["species_id"],"gene_id":interval["gene_id"],
                        "family":interval["SDR_family"],"chromosome":interval["chromosome"],"window_bp":window,
                        "window_effective_bp":len(seq),"window_acgt_bp":interval["acgt_bp"],"model_id":model.matrix_id,
                        "model_name":model.name,"tf_class":pack(meta["class"]),"tf_family":pack(meta["family"]),
                        "source":"JASPAR CORE 2024 Plants nonredundant","genomic_start_1based":genomic_start,
                        "genomic_end_1based":genomic_end,"genomic_strand":"+" if strand==interval["strand"] else "-",
                        "relative_strand":strand,"oriented_start_0based":start,"distal_offset_bp":distal,
                        "proximal_offset_bp":distal+length-1,"match":match if strand=="+" else str(Seq(match).reverse_complement()),
                        "pssm_bits":float(raw_score[start]),"discrete_score":int(bins[ix]),"tail_p":float(p[bins[ix]])}))
        q,total = adjust_histogram(p,hist)
        for index,hit in partial:
            hit.update(model_window_valid_tests=total,bh_q=float(q[index]),q_le_0_05=bool(q[index]<=Q_LIMIT))
            hits.append(hit)
        tests.append(dict(window_bp=window,model_id=model.matrix_id,valid_tests=total,p_le_0_0001=len(partial),
                          q_le_005_retained=sum(q[i]<=Q_LIMIT for i,_ in partial)))
    return hits,tests


def scan_batch(args):
    batch,sequences,model_meta = args
    hits,stats = [],[]
    for model in batch:
        h,s = scan_model(model,sequences,model_meta[model.matrix_id])
        hits.extend(h)
        stats.extend(s)
    return hits,stats


def main():
    with PFM.open() as f:
        models = motifs.parse(f,"jaspar")
    model_meta = metadata()
    assert len(models)==len(set(m.matrix_id for m in models))
    library = []
    pfm_sha,sql_sha = sha_file(PFM),sha_file(SQL)
    for m in models:
        meta = model_meta[m.matrix_id]
        assert "plants" in meta["tax_group"]
        library.append(dict(model_id=m.matrix_id,model_name=m.name,tf_class=pack(meta["class"]),
                 tf_family=pack(meta["family"]),assay_type=pack(meta["type"]),pubmed=pack(meta["medline"]),
                 width=len(m),version="2024",collection="CORE Plants non-redundant",library_sha256=pfm_sha,
                 metadata_sha256=sql_sha,scanner=f"Biopython {__version__} PSSM",
                 p_value="exact_tail_of_PSSM_with_weights_rounded_to_0.01_bit_under_uniform_iid_ACGT",
                 license="CC BY 4.0",
                 terms="https://jaspar2024.elixir.no/docs/",source="https://jaspar2024.elixir.no/download/"))
    table("motif_database_manifest",library)
    intervals = load("promoter_intervals")
    by_interval = unique(intervals,lambda r:(r[KEY],int(r["window_bp"])))
    sequences = {}
    for w in WIDTHS:
        path = OUT/f"promoter_sequences_{w}bp.fasta"
        sequences[w] = [(by_interval[r.id,w],str(r.seq).upper()) for r in SeqIO.parse(path,"fasta")]
        assert all(len(seq)==int(r["clipped_bp"]) for r,seq in sequences[w])
    hits,tests = [],[]
    batches = [models[i:i+32] for i in range(0,len(models),32)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i,(h,t) in enumerate(pool.map(scan_batch,[(b,sequences,model_meta) for b in batches]),1):
            hits.extend(h)
            tests.extend(t)
            print(f"完成基序批次 {i}/{len(batches)}。",flush=True)
    table("cis_element_occurrences",hits)
    uncompressed = OUT/"cis_element_occurrences.tsv"
    with uncompressed.open("rb") as source, (OUT/"cis_element_occurrences.tsv.gz").open("wb") as sink:
        with gzip.GzipFile(fileobj=sink,filename="",mode="wb",mtime=0) as compressed:
            shutil.copyfileobj(source,compressed)
    uncompressed.unlink()
    table("cis_element_multiplicity",tests)
    accepted = [r for r in hits if r["q_le_0_05"]]
    by_gene = defaultdict(list)
    for r in accepted:
        by_gene[r[KEY],r["window_bp"]].append(r)
    genes = []
    for (key,w),interval in by_interval.items():
        hits_here = by_gene[key,w]
        acgt = int(interval["acgt_bp"])
        genes.append({KEY:key,"window_bp":w,"species_id":interval["species_id"],"gene_id":interval["gene_id"],
            "family":interval["SDR_family"],"acgt_bp":acgt,"effective_bp":interval["clipped_bp"],
            "gc_fraction":interval["gc_fraction"],"q_hit_count":len(hits_here),
            "q_models_n":len({h["model_id"] for h in hits_here}),
            "motifs_per_acgt_kb":1000*len(hits_here)/acgt if acgt else NA,
            "model_presence":pack(h["model_id"] for h in hits_here) if acgt else NA,
            "tf_class_presence":pack(h["tf_class"] for h in hits_here) if acgt else NA,
            "presence_state":"present" if hits_here else "scanned_no_retained_hit" if acgt else "no_usable_acgt"})
    table("cis_element_gene_presence",genes)
    summary = []
    for w in WIDTHS:
        labels = sorted({(r["species_id"],r["family"]) for r in genes}|
                        {("all",r["family"]) for r in genes})
        for s,f in labels:
            group = [r for r in genes if r["window_bp"]==w and r["family"]==f and s in ("all",r["species_id"])]
            pool = [h for h in accepted if h["window_bp"]==w and h["family"]==f and s in ("all",h["species_id"])]
            acgt = sum(r["acgt_bp"] for r in group)
            base = dict(window_bp=w,species_id=s,family=f,loci=len(group),sequence_loci=sum(r["acgt_bp"]>0 for r in group),
                        acgt_bp=acgt)
            for tf_class in ("ALL",*sorted({h["tf_class"] for h in pool})):
                subset = [h for h in pool if tf_class in ("ALL",h["tf_class"])]
                summary.append(dict(base,tf_class=tf_class,hit_n=len(subset),
                    loci_with_hit=len({h[KEY] for h in subset}),models=len({h["model_id"] for h in subset}),
                    hits_per_acgt_kb=1000*len(subset)/acgt if acgt else NA))
    table("cis_element_summary",summary)
    print(f"扫描 {len(models)} 个植物模型。点位 p 阈值命中 {len(hits)}，同时满足 BH q 阈值 {len(accepted)}。",flush=True)


if __name__=="__main__":
    main()
