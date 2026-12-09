"""仅搜索历史普通小麦候选异构体，并用历史结果校验全库统计量。"""
from collections import Counter
from pathlib import Path
import shutil
import subprocess
import time

from audit_inputs import A, OUT, PANEL, PREVIOUS, ROOT, RULES, dump, emit, executable, indexed, log_db, read_json, relative, require, sha256, tsv
from benchmark_dedup import compare_hits, partition_hits
from classify import load_blast
from families.build_reference_catalog import write_fasta
from families.run_blast_search import FIELDS, RAW_COLUMNS
from audit_inputs import sequences


RUN=OUT/"runs/blast"


def invoke(engine, args, output=None):
    command=[str(executable(ROOT,engine)),*map(str,args)]
    log=RUN/f"{output or engine}.log"
    with log.open("wb") as handle:
        subprocess.run(command,cwd=RUN,stdout=handle,stderr=subprocess.STDOUT,check=True)
    return [Path(command[0]).name,*command[1:]]


def parse_format(path):
    rows=[]
    for line in path.read_text(encoding="ascii").splitlines():
        q,p,identity,n,qlen,slen,qs,qe,ss,se,e,bits=line.split("\t")
        row=dict(query_id=q,protein_id=p,pident=float(identity),length=int(n),qlen=int(qlen),slen=int(slen),
                 qstart=int(qs),qend=int(qe),sstart=int(ss),send=int(se),evalue=float(e),bitscore=float(bits))
        row.update(query_coverage=(row["qend"]-row["qstart"]+1)/row["qlen"],
                   target_coverage=(row["send"]-row["sstart"]+1)/row["slen"],
                   passed=row["length"]>=RULES["blast_min_length"] and row["pident"]>RULES["blast_min_identity_exclusive"])
        rows.append(row)
    return rows


def run_queries(name, queries, targets, stats):
    """用底层候选数据库及其 alias，限制物理检索范围与报告空间。"""
    n,residues=stats
    db="candidate" if name=="supplemental_native_control" else "full_stat_candidate"
    path=RUN/f"{name}.fasta"
    write_fasta(path,((p,s.decode()) for p,s in queries.items()))
    asn=f"{name}.asnb"
    raw=f"{name}.raw.tsv"
    json_path=f"{name}.json"
    clock=time.perf_counter()
    command=invoke("blastp",["-task","blastp","-query",path.name,"-db",db,"-evalue",RULES["blast_reporting_evalue"],
                   "-num_threads",RULES["threads"],"-max_target_seqs",n,"-outfmt",11,"-out",asn],name)
    formats=[invoke("blast_formatter",["-archive",asn,"-outfmt",fmt,"-out",destination],destination) for fmt,destination in
              (("6 "+" ".join(RAW_COLUMNS),raw),("15",json_path))]
    hits=parse_format(RUN/raw)
    emit(RUN/f"{name}.tsv",hits,FIELDS)
    require({r["protein_id"] for r in hits}<=targets.keys(),f"{name} 命中发现未授权目标 ID")
    stats_rows=[]
    for block in read_json(RUN/json_path)["BlastOutput2"]:
        search=block["report"]["results"]["search"]
        stat=search["stat"]
        expected=(stat["db_num"],stat["db_len"])==(n,residues)
        require(expected,f"{name} 输出的有效数据库序列数或残基数不符")
        pid=search["query_title"].split()[0]
        stats_rows.append(dict(run=name,query_id=pid,db_num=stat["db_num"],db_len=stat["db_len"],
                               hsp_len=stat["hsp_len"],eff_space=stat["eff_space"],physical_target_count=len(targets)))
    require({r["query_id"] for r in stats_rows}==queries.keys(),f"{name} 缺少查询统计")
    return hits, stats_rows,dict(command=command,format_commands=formats,query_count=len(queries),hit_count=len(hits),
                                 query_fasta=relative(path),query_fasta_sha256=sha256(path),
                                 physical_targets=len(targets),physical_residues=sum(map(len,targets.values())),
                                 statistical_sequences=n,statistical_residues=residues,elapsed_seconds=round(time.perf_counter()-clock,3))


def order_by_queries(rows, query_ids):
    order={q:i for i,q in enumerate(query_ids)}
    return sorted((r for r in rows if r["query_id"] in order),key=lambda r:order[r["query_id"]])


def check_hits(label,a,b):
    # 已有函数按 HSP 逐记录等价比较。归档读取保留原有字符串字段。
    convert=lambda rows: [{k:str(v) for k,v in row.items()} for row in rows]
    aa=partition_hits(convert(a),True)
    bb=partition_hits(convert(b),True)
    counts,diffs=compare_hits("Ta",label,aa,bb,True)
    metrics=dict(comparison=label,**{k:counts[k] for k in ("a_hits","b_hits","aligned_hits","missing_hits","new_hits",
                          "evalue_different","score_or_threshold_different")},exact=not diffs)
    return metrics,diffs


def run():
    RUN.mkdir(parents=True,exist_ok=True)
    prior=A/"runs"
    source_targets=prior/"hard_negative/proteome.fasta"
    targets=sequences(source_targets)
    base=[r for r in tsv(PREVIOUS/"integration/Triticeae_SDR_isoform_evidence.tsv") if r["species_id"]=="Ta"]
    relations={r["protein_id"]:r for r in base}
    require(relations.keys()==targets.keys(),"历史困难阴性数据库没有覆盖全部历史候选异构体")
    emit(OUT/"targeted_candidate_scope.tsv",[
        dict(species="Ta",gene_id=r["gene_id"],protein_id=p,transcript_id=r["transcript_id"],
             stable_locus_key=r["stable_locus_key"],selection_reason="positive_reference_exchange_and_supplemental_target_scope")
        for p,r in relations.items()])
    audit={(r["species"],r["cohort"]):r for r in tsv(OUT/"reference_scope_audit.tsv")}
    full_stats=tuple(int(audit["Ta","expanded_positive"][k]) for k in ("target_sequences","target_residues"))
    native_stats=tuple(int(audit["Ta","supplemental_negative"][k]) for k in ("target_sequences","target_residues"))
    require(len(targets)==native_stats[0] and sum(map(len,targets.values()))==native_stats[1],"候选库原序列数或残基数不符")
    require(native_stats[0] < full_stats[0],"预期的候选范围小于原全蛋白组")
    shutil.copyfile(source_targets,RUN/"candidate_targets.fasta")
    build=invoke("makeblastdb",["-in","candidate_targets.fasta","-dbtype","prot","-out","candidate"])
    alias=RUN/"full_stat_candidate.pal"
    alias.write_text(f"TITLE Ta candidate targets with archived whole-proteome statistical totals\n"
                     f"DBLIST candidate\nNSEQ {full_stats[0]}\nLENGTH {full_stats[1]}\n",encoding="ascii",newline="\n")
    require(log_db(RUN/"candidate")==native_stats and log_db(RUN/"full_stat_candidate")==full_stats,
            "别名库实测统计不符")
    historical=sequences(prior/"expanded_blast/blast_queries.fasta")
    unified=sequences(PANEL/"expanded_positive.fasta")
    combined=historical|unified
    control=sequences(PANEL/"v03_negative.fasta")
    supplemental=sequences(PANEL/"supplemental_negative.fasta")
    hits={}; stats=[]; receipts={}
    for name,queries,basis in (("positive_candidate_full_stats",combined,full_stats),
                               ("v03_negative_full_stats_control",control,full_stats),
                               ("supplemental_native_control",supplemental,native_stats),
                               ("supplemental_candidate_full_stats",supplemental,full_stats)):
        hits[name],r,receipts[name]=run_queries(name,queries,targets,basis)
        stats.extend(r)
    old_pos=[r for r in tsv(prior/"expanded_blast/blast.tsv") if r["protein_id"] in targets]
    old_v03=[r for r in tsv(prior/"negative_blast/blast.tsv") if r["protein_id"] in targets]
    old_supp=list(tsv(prior/"hard_negative/blast.tsv"))
    shared={k for k in historical.keys()&unified.keys() if historical[k]==unified[k]}
    unified_hit=hits["positive_candidate_full_stats"]
    old_control=order_by_queries(unified_hit,historical)
    checks=[]; deviations=[]
    for label,a,b in (("old_positive_archived_vs_full_stats",old_pos,old_control),
                      ("old_v03_negative_archived_vs_full_stats",old_v03,hits["v03_negative_full_stats_control"]),
                      ("old_supplemental_archived_vs_native_control",old_supp,hits["supplemental_native_control"]),
                      ("supplemental_old_native_vs_full_stats",old_supp,hits["supplemental_candidate_full_stats"])):
        x,y=check_hits(label,a,b)
        checks.append(x); deviations.extend(y)
    emit(OUT/"search_statistical_scope_comparison.tsv",checks)
    emit(OUT/"search_hit_discrepancies.tsv",deviations,
         ["species","module","protein_id","reference","coordinates","difference","a","b"])
    emit(OUT/"effective_search_space.tsv",stats)
    # 保留未改变的历史 HSP，仅替换新增查询和确实改变搜索范围的补充阴性。
    # 共享查询的原始行顺序在每个查询内照旧，查询间按统一面板顺序排列。
    updated_positive=order_by_queries([r for r in old_pos if r["query_id"] in shared]+
                                     [r for r in unified_hit if r["query_id"] in unified.keys()-shared],unified)
    encoded=RUN/"replay_inputs"
    for label,rows in (("historical_positive",old_pos),("unified_positive",updated_positive),
                       ("archived_v03_negative",old_v03),("historical_supplemental",old_supp),
                       ("unified_supplemental",hits["supplemental_candidate_full_stats"])):
        emit(encoded/f"{label}.tsv",rows,FIELDS)
    require(all(float(r["evalue"])<=RULES["blast_reporting_evalue"] for r in updated_positive+
            hits["supplemental_candidate_full_stats"]),"命中超过原生物学报告阈值")
    dump(OUT/"targeted_blast_receipt.json",dict(target_scope="Ta_historical_candidate_isoforms_only",
         target_species=["Ta"],target_loci=len({r["gene_id"] for r in base}),physical_targets=len(targets),
         candidate_fasta_sha256=sha256(RUN/"candidate_targets.fasta"),full_stat_alias_sha256=sha256(alias),
         candidate_build=build,statistical_alias=alias.read_text(encoding="ascii"),runs=receipts,controls=checks,
         controls_all_exact=all(r["exact"] for r in checks[:3]),shared_positive_ids_reused=len(shared),
         replay_input_sha256={p.name:sha256(p) for p in sorted(encoded.glob("*.tsv"))}))
    print(f"只搜索 Ta 的 {len(targets)} 条候选异构体；三项历史对照一致性 {[r['exact'] for r in checks[:3]]}",flush=True)


if __name__=="__main__":
    run()
