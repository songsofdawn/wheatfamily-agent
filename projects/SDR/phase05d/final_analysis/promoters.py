"""提取 E 异构体转录本 5′ 端上游区间，保留邻基因裁剪前后序列。"""

from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from textwrap import wrap

from phase_common import *

WINDOWS = (2000,1000)


def coordinates(tss,strand,limit,width):
    return (max(1,tss-width),tss-1) if strand=="+" else (tss+1,min(limit,tss+width))


def trim(upstream,tss,strand,neighbors):
    lo,hi = upstream
    collided = [(a,b,k) for a,b,k in neighbors if a<=hi and b>=lo]
    if not collided:
        return lo,hi,[]
    if strand=="+":
        lo = max(lo,max(b for _,b,_ in collided)+1)
    else:
        hi = min(hi,min(a for a,_,_ in collided)-1)
    return lo,hi,[x[2] for x in collided]


def process(species,loci,models):
    expected = source_metadata()
    gff,genome = (expected[species,k] for k in ("gff3","genome"))
    for receipt in (gff,genome):
        p = ROOT/receipt["local_path"]
        assert sha_file(p)==receipt["local_sha256"],p
    chroms = {r["chromosome"] for r in loci}
    target = {m["raw_gff_transcript_id"] for m in models.values()}
    txs,genes,descriptions = {},defaultdict(list),[]
    wanted_genes = {r["raw_gff_gene_id"]:r for r in loci}
    with gzip.open(ROOT/gff["local_path"],"rt",encoding="utf8") as handle:
        for ln in handle:
            if ln.startswith("##FASTA"):
                break
            if ln.startswith("#") or not ln.strip():
                continue
            ch,_,kind,a,b,_,strand,_,attrs = ln.rstrip("\r\n").split("\t")
            if ch not in chroms:
                continue
            if kind=="gene":
                at = attributes(attrs)
                if at.get("biotype")=="protein_coding":
                    genes[ch].append((int(a),int(b),at["ID"]))
                if at.get("ID") in wanted_genes:
                    r = wanted_genes[at["ID"]]
                    descriptions.append(dict(stable_locus_key=r[KEY],source_gff=gff["local_path"],
                        description=at.get("description",NA),gff_ontology=at.get("Ontology_term",NA),gff_xrefs=at.get("Dbxref",NA)))
            elif "ID=" in attrs and (kind.endswith("RNA") or kind in ("transcript","pseudogenic_transcript")):
                at = attributes(attrs)
                ident = at.get("ID")
                if ident in target:
                    assert ident not in txs,ident
                    txs[ident] = (ch,int(a),int(b),strand,relation_values(at,"Parent"))
    records,need = [],defaultdict(list)
    for locus in loci:
        key = locus[KEY]
        model = models[key,locus["evidence_transcript_id"]]
        rep = models[key,locus["representative_transcript_id"]]
        ident = model["raw_gff_transcript_id"]
        ch,lo,hi,strand,parents = txs[ident]
        assert (ch,lo,hi,strand)==(locus["chromosome"],int(model["tx_start"]),int(model["tx_end"]),locus["strand"])
        assert locus["raw_gff_gene_id"] in parents
        tss = lo if strand=="+" else hi
        end = int(locus["seqid_span_bp"])
        rep_tss = int(rep["tx_start"] if strand=="+" else rep["tx_end"])
        neighbors = [g for g in genes[ch] if g[-1]!=locus["raw_gff_gene_id"] and g[0]<=tss+2000 and g[1]>=tss-2000]
        for width in WINDOWS:
            a,b = coordinates(tss,strand,end,width)
            x,y,near = trim((a,b),tss,strand,neighbors)
            core = {k:locus[k] for k in (KEY,"species_id","gene_id","SDR_family","assembly_version","annotation_version")}
            records.append(core|dict(chromosome=ch,strand=strand,window_bp=width,evidence_tx=model["transcript_id"],
                representative_tx=rep["transcript_id"],annotation_5prime=tss,representative_5prime=rep_tss,
                representative_minus_evidence_5prime_oriented=(rep_tss-tss)*(1 if strand=="+" else -1),
                tss_evidence="annotation_only",sequence_type=locus["sequence_type"],raw_start=a,raw_end=b,
                usable_start=x if x<=y else NA,usable_end=y if x<=y else NA,neighbor_coding_genes=pack(near),
                reference_seqid_bp=end,source_genome=genome["local_path"],source_gff=gff["local_path"]))
            if a<=b:
                need[ch].append((a,b,(key,width)))
    lengths,seq = scan_genome(ROOT/genome["local_path"],need)
    out,seqout = [],[]
    for r in records:
        key,width = r[KEY],r["window_bp"]
        assert lengths[r["chromosome"]]==r["reference_seqid_bp"]
        raw = seq.get((key,width),b"").upper()
        assert len(raw)==max(0,r["raw_end"]-r["raw_start"]+1),(key,width)
        usable = (raw[r["usable_start"]-r["raw_start"]:r["usable_end"]-r["raw_start"]+1] if r["usable_start"]!=NA else b"")
        if r["strand"]=="-":
            raw,usable = (v.translate(COMPLEMENT)[::-1] for v in (raw,usable))
        n = len(usable)
        acgt = sum(usable.count(bytes([base])) for base in b"ACGT")
        out.append(r|dict(raw_bp=len(raw),clipped_bp=n,boundary_clipped=len(raw)<width,neighbor_clipped=n<len(raw),
            ambiguous_bp=n-acgt,acgt_bp=acgt,gc_fraction=(usable.count(b"G")+usable.count(b"C"))/acgt if acgt else NA,
            overlaps_own_gene_bp=max(0,min(r["usable_end"],int(next(x["locus_end"] for x in loci if x[KEY]==key)))-
                                        max(r["usable_start"],int(next(x["locus_start"] for x in loci if x[KEY]==key)))+1)
                                       if n else 0,
            clipped_sha256=sha_text(usable) if n else NA,raw_sha256=sha_text(raw) if raw else NA,
            qc="usable" if acgt else "no_usable_bases"))
        seqout.append((key,width,raw.decode(),usable.decode()))
    return out,seqout,descriptions


def main():
    loci = strict_loci()
    by_model = unique((r for r in rows(SENS/"isoform_features.tsv") if r[KEY] in loci and
                       (r["is_evidence"]=="True" or r["is_representative"]=="True")),
                      lambda r:(r[KEY],r["transcript_id"]))
    result,all_seq,desc = [],[],[]
    with ProcessPoolExecutor(max_workers=2) as pool:
        work = [(s,pool.submit(process,s,[r for r in loci.values() if r["species_id"]==s],
                              {k:r for k,r in by_model.items() if r["species_id"]==s})) for s in SPECIES]
        for s,job in work:
            q,f,d = job.result()
            result.extend(q); all_seq.extend(f); desc.extend(d)
            print(f"{s} 完成 {len(q)} 条窗口回执。",flush=True)
    assert len(result)==2*len(loci)
    table("promoter_intervals",result)
    table("promoter_qc",[{k:r[k] for k in (KEY,"species_id","gene_id","SDR_family","window_bp","raw_bp","clipped_bp","acgt_bp",
              "boundary_clipped","neighbor_clipped","ambiguous_bp","gc_fraction","qc","sequence_type")} for r in result])
    table("official_gff_function_notes",desc)
    for width in WINDOWS:
        for field,suffix in ((2,"_raw"),(3,"")):
            path = OUT/f"promoter_sequences_{width}bp{suffix}.fasta"
            with path.open("w",encoding="ascii",newline="\n") as out:
                for row in all_seq:
                    if row[1]==width and row[field]:
                        out.write(">"+row[0]+"\n"+"\n".join(wrap(row[field],78))+"\n")


if __name__=="__main__":
    main()
