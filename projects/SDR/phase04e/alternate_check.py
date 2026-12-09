"""以独立 Svevo Rel.2.0 染色体序列定位相同品系的区段与候选 CDS。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from pathlib import Path
import re
import subprocess

from genome_evidence import OUT, cds_splices, emit, extract, fasta, model_exons, put_fasta, reverse, tsv

ALT = OUT / "runs/alternate"
CAT = OUT / "runs/catalog"
WORK = OUT / "runs/alternate_alignment"
SVEVO_GFF = CAT / "SvevoV2_all_GFF.gz"
SOURCE = "https://graingenes.org/ggds/whe-svevo2/seq/dna.fa.gz"
DNA = "ACGTN"


def run_minimap(query, reference, preset, target):
    exe = next((OUT/"runs/bin/minimap2").rglob("minimap2.exe"))
    with target.open("wb") as out, target.with_suffix(".log").open("wb") as log:
        subprocess.run([str(exe),"-x",preset,"-t","4","-c","--cs=short","-N","8",str(reference),str(query)],
                       stdout=out,stderr=log,check=True)


def parse_paf(path):
    rows = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            f=line.rstrip("\n").split("\t")
            if len(f)<12:
                continue
            q, ql, qs, qe, sign, target, tl, ts, te, matches, span, mapq=f[:12]
            tname, a = target.split(":")
            offset=int(a.split("-")[0])-1
            rows.append(dict(query=q,qlen=int(ql),qstart=int(qs),qend=int(qe),strand=sign,chrom=tname,
                             target_start=int(ts)+offset+1,target_end=int(te)+offset, matches=int(matches),
                             alignment_length=int(span),MAPQ=int(mapq),
                             identity=round(int(matches)/int(span),6),query_coverage=round((int(qe)-int(qs))/int(ql),6),
                             tags=dict((tag[:2],tag[5:]) for tag in f[12:])))
    return rows


def atlas_queries():
    loci = {}
    for row in tsv(OUT/"SDR117E_Locus_Coordinates.tsv"):
        if row["species"] not in ("Td","Ta","Tdic"):
            continue
        loci[row["locus"]] = row
    official = {(r["species_id"],r["file_type"]):r for r in tsv("database/metadata/genome_manifest.tsv")}
    model_rows = list(tsv(OUT/"candidate_transcript_evidence.tsv"))
    windows = defaultdict(list)
    coord_rows = []
    for key, r in loci.items():
        lo, hi = int(r["gene_start_1based"]), int(r["gene_end_1based"])
        name = key.replace("|","_")
        coord_rows.append(dict(query=name,species=r["species"],chromosome=r["chromosome"],start=lo,end=hi,kind="focal_gene_span"))
        windows[r["species"]].append((name,r["chromosome"],lo,hi))
        for side, a, b in (("left",lo-1_000_000,lo-1),("right",hi+1,hi+1_000_000)):
            label = name+"_"+side
            windows[r["species"]].append((label,r["chromosome"],a,b))
            coord_rows.append(dict(query=label,species=r["species"],chromosome=r["chromosome"],start=a,end=b,kind=side))
    for r in model_rows:
        if r["species"] != "Td":
            continue
        lo, hi = int(r["start_1based"])-1200, int(r["end_1based"])+1200
        windows["Td"].append((r["model_id"],r["chromosome"],lo,hi))
        coord_rows.append(dict(query=r["model_id"],species="Td",chromosome=r["chromosome"],start=lo,end=hi,kind="missing_annotation_candidate"))
    switches = [
        ("Td_4A_group_boundary","Td",643_300_000,644_550_000),
        ("Tdic_4A_group_boundary","Tdic",640_480_000,641_350_000),
        ("Ta_4A_group_boundary_right","Ta",678_420_000,680_000_000),
        ("Ta_4A_group_boundary_left","Ta",640_950_000,641_900_000),
    ]
    for name,sp,lo,hi in switches:
        windows[sp].append((name,"4A",lo,hi))
        coord_rows.append(dict(query=name,species=sp,chromosome="4A",start=lo,end=hi,kind="anchor_switch_search_window"))
    def load(sp):
        return extract(Path(official[sp,"genome"]["local_path"]),windows[sp])
    with ThreadPoolExecutor(max_workers=2) as threads:
        return {k:s for res in threads.map(load,windows) for k,s in res.items()},coord_rows


def source_pos(row, query_offset):
    commands = re.findall(r"(\d+)([MIDNS=X])",row["tags"].get("cg",""))
    qpos = row["qstart"] if row["strand"]=="+" else row["qlen"]-row["qend"]
    wanted = query_offset if row["strand"]=="+" else row["qlen"]-query_offset-1
    refpos = row["target_start"]
    for n, op in commands:
        size=int(n)
        if op in "M=X":
            if qpos<=wanted<qpos+size:
                return refpos+wanted-qpos
            qpos+=size
            refpos+=size
        elif op=="I":
            qpos+=size
        elif op in "DN":
            refpos+=size
    return None


def lift_models(rows, catalog, query_meta):
    models={r["model_id"]:r for r in tsv(OUT/"candidate_transcript_evidence.tsv") if r["species"]=="Td"}
    summaries, intervals = [], {}
    for name, m in models.items():
        chrom="Chr"+m["chromosome"]
        candidates=[r for r in rows if r["query"]==name and r["chrom"]==chrom and
                    r["query_coverage"]>=.90 and r["identity"]>=.95]
        if not candidates:
            summaries.append(dict(model_id=name,alt_chromosome=chrom,status="candidate_window_unresolved",evidence_level="计算预测"))
            continue
        best=max(candidates,key=lambda r:(r["matches"],r["MAPQ"]))
        old_offset=int(query_meta[name]["start"])
        lifted=[]
        for a,b,phase in model_exons(dict(cds_features=m["CDS_exon_coordinates_and_phase"])):
            x,y=(source_pos(best,p-old_offset) for p in (a,b))
            if x is None or y is None:
                break
            lifted.append((min(x,y),max(x,y),phase))
        if len(lifted)!=m["CDS_exon_coordinates_and_phase"].count(";")+1:
            summaries.append(dict(model_id=name,alt_chromosome=chrom,status="exon_boundary_in_alignment_gap",evidence_level="计算预测"))
            continue
        strand=m["strand"] if best["strand"]=="+" else ("-" if m["strand"]=="+" else "+")
        lo=min(x for x,_,_ in lifted)
        hi=max(y for _,y,_ in lifted)
        interval_key="lifted_"+name
        intervals[interval_key]=[chrom,lo-3,hi+3]
        if interval_key not in catalog:
            summaries.append(dict(model_id=name,status="pending_sequence",alt_chromosome=chrom,
                                  alt_start=lo,alt_end=hi,alt_strand=strand,evidence_level="基因组支持",
                                  alt_exons=";".join(f"{a}-{b}:{p}" for a,b,p in lifted),alignment_MAPQ=best["MAPQ"]))
            continue
        lift=dict(region=m["region"], model_id=name, strand=strand, species="Td", chromosome=chrom,
                  cds_features=";".join(f"{a}-{b}:{p}" for a,b,p in lifted))
        cds, phase, junctions, extension=cds_splices(lift,catalog[interval_key],lo-3)
        check=sha256(cds).hexdigest()
        summaries.append(dict(model_id=name,status="mapped_in_independent_assembly",alt_chromosome=chrom,
                              alt_start=lo,alt_end=hi,alt_strand=strand,evidence_level="基因组支持",
                              alt_exons=lift["cds_features"],alt_CDS_sha256=check,alt_CDS_exact=(check==m["CDS_sha256"]),
                              phase_consistent=all(phase),splice_motifs=";".join(j["donor_acceptor"] for j in junctions),
                              alignment_MAPQ=best["MAPQ"],source=SOURCE))
    return summaries,intervals


def intersect_annotation(models):
    result=defaultdict(list)
    if not SVEVO_GFF.exists():
        return result
    with gzip.open(SVEVO_GFF,"rt",encoding="utf-8") as handle:
        for raw in handle:
            if raw.startswith("#"):
                continue
            fields=raw.rstrip("\n").split("\t")
            if len(fields)!=9 or fields[2] in ("chromosome","region"):
                continue
            a,b=int(fields[3]),int(fields[4])
            for r in models:
                if not all(k in r for k in ("alt_start","alt_end")) or r["alt_chromosome"]!=fields[0]:
                    continue
                if a<=r["alt_end"] and b>=r["alt_start"]:
                    result[r["model_id"]].append((fields[2],a,b,fields[6],fields[8]))
    return result


def full_annotation(models, overlap):
    genes={mid:{re.search(r"(?:^|;)ID=([^;]+)", x[4])[1] for x in features if x[0]=="gene"}
           for mid,features in overlap.items()}
    by_model=defaultdict(list)
    wanted=set().union(*genes.values()) if genes else set()
    if not wanted:
        return by_model
    with gzip.open(SVEVO_GFF,"rt",encoding="utf-8") as handle:
        for raw in handle:
            if not any(g in raw for g in wanted):
                continue
            fields=raw.rstrip("\n").split("\t")
            if len(fields)!=9:
                continue
            attrs=dict(pair.split("=",1) for pair in fields[8].split(";") if "=" in pair)
            for mid, ids in genes.items():
                if any((attrs.get("ID","")==g or attrs.get("Parent","")==g or
                        attrs.get("Parent","").startswith(g+".")) for g in ids):
                    by_model[mid].append((fields[2],int(fields[3]),int(fields[4]),fields[6],fields[7],fields[8]))
    return by_model


def main():
    WORK.mkdir(exist_ok=True,parents=True)
    queries=WORK/"official_reference_queries.fa"
    positions=OUT/"SDR117E_Independent_Query_Intervals.tsv"
    if not queries.exists() or not positions.exists() or not any(
            r["kind"]=="anchor_switch_search_window" for r in tsv(positions)):
        data,coord_rows=atlas_queries()
        put_fasta(queries,sorted(data.items()))
        emit(positions,[r|dict(sha256=sha256(data[r["query"]]).hexdigest()) for r in coord_rows])
    meta={r["query"]:r for r in tsv(positions)}
    token=sha256(queries.read_bytes()).hexdigest()[:12]
    hits=[]
    for label in ("Chr4A","Chr7A","Chr6B_tip"):
        target=WORK/(label+"_"+token+".paf")
        if not target.is_file() or target.stat().st_size==0:
            run_minimap(queries, ALT / (label+".fa"),"asm10",target)
        hits.extend(parse_paf(target))
    summary=[]
    for r in hits:
        if r["query_coverage"]<.05:
            continue
        summary.append({k:v for k,v in r.items() if k!="tags"} | dict(source=SOURCE,kind=meta[r["query"]]["kind"],
                            primary=r["tags"].get("tp")=="P",evidence_level="基因组支持",
                            scope="alternate_4A_7A_whole_chromosomes_and_6B_first_5Mb"))
    emit(OUT/"SDR117E_Independent_Assembly_Alignments.tsv",summary)
    _,intervals=lift_models(hits,{},meta)
    catalog={}
    for label in ("Chr4A","Chr6B_tip"):
        stored=ALT/(label+".fa")
        chrom=label.split("_")[0]
        with stored.open("rb") as handle:
            header=handle.readline()[1:].strip().decode()
        vv=[(name,header,a,b) for name,(ch,a,b) in intervals.items() if ch==chrom]
        if vv:
            catalog.update(extract(stored,vv))
    updated,_=lift_models(hits,catalog,meta)
    annotation=full_annotation(updated,intersect_annotation(updated))
    annotation_rows=[]
    for r in updated:
        overlaps=annotation.get(r["model_id"],[])
        r["Svevo2_GFF_feature_count"]=len(overlaps)
        r["Svevo2_gene_spans"]=";".join(f"{a}-{b}:{strand}:{attr}" for typ,a,b,strand,phase,attr in overlaps if "gene" in typ) or "NA"
        for typ,a,b,strand,phase,attr in overlaps:
            annotation_rows.append(dict(model_id=r["model_id"],chromosome=r["alt_chromosome"],feature=typ,
                                        start=a,end=b,strand=strand,phase=phase,attributes=attr,source=SVEVO_GFF.name))
    emit(OUT/"candidate_independent_assembly_evidence.tsv",updated)
    emit(OUT/"candidate_independent_assembly_GFF.tsv",annotation_rows,fields=[
         "model_id","chromosome","feature","start","end","strand","phase","attributes","source"])
    print(f"独立 Svevo Rel.2.0 序列比较：{len(summary)} 个可报告核苷酸匹配片段，{len(updated)} 个候选模型")


if __name__ == "__main__":
    main()
