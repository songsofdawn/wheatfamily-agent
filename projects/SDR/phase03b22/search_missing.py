"""复用归档全蛋白组目标库，补齐两套面板缺失的单参考搜索。"""
from collections import Counter
import csv
from hashlib import sha256 as digest
import gzip
from itertools import zip_longest
from pathlib import Path
import subprocess
import sys
import time


OUT = Path(__file__).resolve().parent
PRIOR = OUT.parent / "phase03b21"
sys.path.insert(0, str(PRIOR))
from audit_inputs import (PREVIOUS, ROOT, SDR, RULES, SPECIES, command_log, executable, log_db, sequences,
                          dump, emit, fasta_records, indexed, read_json, relative, require, sha256, tsv, version)
from families.build_reference_catalog import write_fasta
from families.run_blast_search import FIELDS, RAW_COLUMNS
from targeted_blast import parse_format
from inputs import catalog


MAIN = "Q42850"
CONTROL = "historical:783"
EXACT_HV = "HORVU.MOREX.r3.1HG0047060.1"
QUERY_IDS = (MAIN, CONTROL)
PANELS = OUT / "reference_panel"
OUTPUTS = OUT / "runs"
INTEGRATION = PREVIOUS / "integration"
POS = "expanded_positive"


def locked_inputs():
    frozen = indexed(tsv(PRIOR / "historical_input_manifest.tsv"), "path")
    parent = indexed(tsv(PREVIOUS / "input_manifest.tsv"), "path")
    artifacts = read_json(PREVIOUS / "run_manifest.json")["artifacts"]
    current = {}

    def lock(path, role):
        name = relative(path)
        if name in current:
            return
        actual = sha256(path)
        previous = frozen.get(name) or parent.get(name) or artifacts.get(name)
        require(not previous or actual == previous["sha256"], f"历史文件摘要变化：{name}")
        current[name] = dict(path=name, role=role, bytes=path.stat().st_size, sha256=actual)

    for path in (PRIOR/"reference_scope_audit.tsv", PRIOR/"reference_sequence_differences.tsv",
                 PRIOR/"comparison/changed_loci.tsv", PRIOR/"reference_panel/expanded_positive.fasta",
                 PRIOR/"reference_panel/reference_metadata.tsv", PRIOR/"reference_panel/sha256_manifest.tsv",
                 PRIOR/"run_manifest.json", PRIOR/"execution_snapshot.json", PREVIOUS/"run_manifest.json",
                 PREVIOUS/"config/v03_execution_snapshot.yaml", INTEGRATION/"Triticeae_SDR_gene_catalog.tsv",
                 INTEGRATION/"Triticeae_SDR_isoform_evidence.tsv",
                 SDR/"phase02b/reference/sdr_reference_metadata.tsv", SDR/"phase02b/reference/source_manifest.tsv",
                 SDR/"phase02b/reference/raw/Glycine_max.V1.0.15.pep.all.fa.gz",
                 SDR/"reference/raw/UniProt_Q42850.json", SDR/"reference/raw/UniProt_Q42850.json.receipt.json"):
        lock(path, "historical_reference_protocol_or_catalog")
    scope = indexed((r for r in tsv(PRIOR/"reference_scope_audit.tsv") if r["cohort"] == POS), "species")
    db_paths = {}
    for sid in SPECIES:
        row = scope[sid]
        folder = (ROOT / row["original_query_fasta"]).parent
        db_paths[sid] = folder
        for path in (ROOT / row["original_target_fasta"], ROOT / row["original_query_fasta"],
                     ROOT / row["original_command_file"], folder/"blast.tsv", folder/"blast.raw.tsv",
                     *sorted(folder.glob("protein_db.*")), ROOT/catalog()[sid]["files"]["protein"],
                     ROOT/f"database/genomes/{sid}/processed/gene_transcript_protein.tsv"):
            require(relative(path) in frozen or relative(path) in parent, f"缺少历史输入凭证：{relative(path)}")
            lock(path, "historical_full_proteome_search")
    return scope, db_paths, current


def prepare_panels(folders):
    queries = {sid: sequences(path/"blast_queries.fasta") for sid, path in folders.items()}
    common = {k:s for k,s in queries["Ta"].items() if all(k in q and q[k] == s for q in queries.values())}
    require(len(common)==291 and not (set(common)&set(QUERY_IDS)), "实际共享参考面板与已确认口径不符")
    extra = {MAIN:queries["Ta"][MAIN], CONTROL:queries["Hv"][CONTROL]}
    require(all(q == common | {k:extra[k]} for sid,q in queries.items() for k in
                [MAIN if sid=="Ta" else CONTROL]), "历史阳性队列出现未批准的序列差异")
    meta = indexed((r for r in tsv(SDR/"phase02b/reference/sdr_reference_metadata.tsv") if
                    r["reference_id"] in set(common)|set(extra)), "reference_id")
    qraw = SDR/"reference/raw/UniProt_Q42850.json"
    uniprot = read_json(qraw)
    require(sha256(qraw)==read_json(qraw.with_name(qraw.name+".receipt.json"))["local_sha256"] and
            uniprot["primaryAccession"]==MAIN and uniprot["sequence"]["value"].encode()==extra[MAIN],
            "UniProt 原始序列或来源摘要不一致")
    soy = SDR/"phase02b/reference/raw/Glycine_max.V1.0.15.pep.all.fa.gz"
    soy_hits = [s for h,s in fasta_records(soy) if h[0]=="GLYMA06G38160.1"]
    require(sha256(soy)==meta[CONTROL]["source_sha256"] and soy_hits==[extra[CONTROL]], "大豆原始序列不一致")
    require(all(digest(s).hexdigest()==meta[k]["sequence_sha256"] for k,s in extra.items()), "两条参考的摘要变化")
    PANELS.mkdir(parents=True,exist_ok=True)
    # 保留两套已经验证过的历史查询顺序。基准保留普通小麦归档中共享查询的顺序。
    panels = {"baseline_291": common, "main_Q42850_292": queries["Ta"], "control_historical783_292": queries["Hv"],
              "query_Q42850": {MAIN:extra[MAIN]}, "query_historical783": {CONTROL:extra[CONTROL]}}
    manifest = []
    for name, rows in panels.items():
        path = PANELS/f"{name}.fasta"
        write_fasta(path, ((k,v.decode("ascii")) for k,v in rows.items()))
        manifest.append(dict(file=relative(path), sequence_count=len(rows), sha256=sha256(path)))
    for row in meta.values():
        k=row["reference_id"]
        row.update(in_baseline=k in common, in_main=k in common or k==MAIN, in_control=k in common or k==CONTROL)
    emit(PANELS/"reference_metadata.tsv",meta.values())
    manifest.append(dict(file=relative(PANELS/"reference_metadata.tsv"),sequence_count=len(meta),
                         sha256=sha256(PANELS/"reference_metadata.tsv")))
    emit(PANELS/"sha256_manifest.tsv",manifest)
    return common, extra


def precheck_targets(scope, folders, rules):
    data={}
    cfg=catalog()
    for sid in SPECIES:
        r=scope[sid]
        folder=folders[sid]
        n=int(r["target_sequences"])
        residues=int(r["target_residues"])
        require(log_db(folder/"protein_db")== (n,residues) and r["target_scope"]=="full_proteome",
                f"{sid} 的原 BLAST 库范围不符")
        old_command,_=command_log(sid,folder.parent,folder.name,POS)
        args=old_command[-1][1:]
        original=dict(zip(args[::2],args[1::2],strict=True))
        expected={"-task":"blastp","-query":"blast_queries.fasta","-db":"protein_db",
                  "-evalue":str(rules["blast_reporting_evalue"]),"-num_threads":str(rules["threads"]),
                  "-max_target_seqs":str(n),"-outfmt":"6 "+" ".join(RAW_COLUMNS),"-out":"blast.raw.tsv"}
        require(original==expected, f"{sid} 搜索参数有差异：{original}")
        official=ROOT/cfg[sid]["files"]["protein"]
        target=ROOT/r["original_target_fasta"]
        counter=count_residues=0
        for a,b in zip_longest(fasta_records(official),fasta_records(target)):
            require(a is not None and b is not None and a[0][0]==b[0][0] and a[1].rstrip(b"*")==b[1],
                    f"{sid} 归档库未逐条复现官方蛋白")
            counter+=1
            count_residues+=len(b[1])
        require((counter,count_residues)==(n,residues),f"{sid} 官方蛋白组规模不符")
        data[sid]=dict(official_records=counter, target_residues=count_residues, targets_verified_against_official=True,
                       official_protein=relative(official), archived_target=relative(target),
                       original_db=relative(folder/"protein_db"), original_commands=r["original_command_file"])
        print(f"{sid} 已逐条核对 {counter:,} 条目标蛋白",flush=True)
    return data


def search_one(sid, query, folder, target, rules):
    out=OUTPUTS/sid
    out.mkdir(parents=True,exist_ok=True)
    query_path=PANELS/f"{'query_Q42850' if query==MAIN else 'query_historical783'}.fasta"
    n=target["official_records"]
    config=dict(species=sid,query_id=query,query_sha256=sha256(query_path),database=relative(folder/"protein_db"),
                target_proteins=n,target_residues=target["target_residues"],rules=rules)
    seen=out/"receipt.json"
    if seen.is_file():
        receipt=read_json(seen)
        if receipt["inputs"]==config and all((out/name).is_file() and sha256(out/name)==dig
                                            for name,dig in receipt["sha256"].items()):
            return receipt
    clock=time.perf_counter()
    cmd=[str(executable(ROOT,"blastp")),"-task","blastp","-query",str(query_path),"-db",str(folder/"protein_db"),
         "-evalue",str(rules["blast_reporting_evalue"]),"-num_threads",str(rules["threads"]),
         "-max_target_seqs",str(n),"-outfmt","11","-out","alignment.asnb"]
    with (out/"blastp.log").open("wb") as log:
        subprocess.run(cmd,cwd=out,check=True,stdout=log,stderr=subprocess.STDOUT)
    formatter=str(executable(ROOT,"blast_formatter"))
    for name,fmt in (("blast.raw.tsv","6 "+" ".join(RAW_COLUMNS)),("statistics.json","15")):
        subprocess.run([formatter,"-archive","alignment.asnb","-outfmt",fmt,"-out",name],cwd=out,check=True)
    sections=read_json(out/"statistics.json")["BlastOutput2"]
    require(len(sections)==1,f"{sid} 补跑规模不是单参考")
    stats=sections[0]["report"]["results"]["search"]
    require(stats["query_title"].split()[0]==query and stats["stat"]["db_num"]==n and
            stats["stat"]["db_len"]==target["target_residues"],f"{sid} BLAST 报告统计和全库规模不符")
    hits=parse_format(out/"blast.raw.tsv")
    require(all(r["query_id"]==query and r["evalue"]<=rules["blast_reporting_evalue"] for r in hits),
            f"{sid} 原始命中不能按原报告阈值解释")
    emit(out/"blast.tsv",hits,FIELDS)
    receipt=dict(inputs=config, stats=stats["stat"],hsp_rows=len(hits),proteins=len({r["protein_id"] for r in hits}),
                 elapsed_seconds=round(time.perf_counter()-clock,3),
                 command=[Path(cmd[0]).name,*[relative(Path(a)) if a.startswith(str(ROOT)) else a for a in cmd[1:]]],
                 sha256={f:sha256(out/f) for f in ("alignment.asnb","blast.tsv","blast.raw.tsv","statistics.json")})
    dump(seen,receipt)
    print(f"{sid} × {query} 完成，{len(hits)} 条 HSP",flush=True)
    return receipt


def baseline_hits(sid, folder, common):
    target=OUT/"baseline"/f"{sid}_shared_291.tsv.gz"
    target.parent.mkdir(parents=True,exist_ok=True)
    baseline_counts=Counter()
    previous=[]
    proteins=set()
    with gzip.open(target,"wt",encoding="utf-8",newline="") as handle:
        writer=csv.DictWriter(handle,FIELDS,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        for row in tsv(folder/"blast.tsv"):
            if row["query_id"] in common:
                writer.writerow(row)
                baseline_counts[row["query_id"]]+=1
                proteins.add(row["protein_id"])
            else:
                previous.append(row)
    return proteins, previous, dict(species=sid, baseline_queries=len(common), shared_query_ids_with_reported_hits=len(baseline_counts),
                                    hsp_rows=sum(baseline_counts.values()), proteins=len(proteins), file=relative(target),sha256=sha256(target),
                                    archived_source=relative(folder/"blast.tsv"))


def summarize(folders, checks, common, extra, rules):
    coverage=[]; enriched=[]; summaries=[]; baseline=[]; paired=[]
    existing={(r["species_id"],r["gene_id"]):r for r in tsv(INTEGRATION/"Triticeae_SDR_gene_catalog.tsv")}
    for sid in SPECIES:
        base_proteins,historical,meta=baseline_hits(sid,folders[sid],common)
        baseline.append(meta)
        archived=MAIN if sid=="Ta" else CONTROL
        missing=CONTROL if sid=="Ta" else MAIN
        new=list(tsv(OUTPUTS/sid/"blast.tsv"))
        ids={r["protein_id"] for r in new}
        links=indexed((r for r in tsv(ROOT/f"database/genomes/{sid}/processed/gene_transcript_protein.tsv") if
                       r["protein_fasta_id"] in ids),"protein_fasta_id")
        require(links.keys()==ids and all(r["gene_id"] not in {"","NA"} for r in links.values()),f"{sid} 新命中映射不全")
        hits=len(new)
        new_subjects={h[0]:s.rstrip(b"*") for h,s in fasta_records(ROOT/checks[sid]["official_protein"]) if h[0] in ids}
        require(new_subjects.keys()==ids,f"{sid} 命中未能回到官方蛋白组")
        groups=Counter()
        by_scope={"existing_candidate":set(),"outside_catalog":set()}
        outside_proteins=set()
        within_proteins=set()
        outside_qualified=set()
        exact_proteins=set()
        require(all(len(new_subjects[r["protein_id"]])==int(r["slen"]) for r in new),f"{sid} 命中长度与官方目标不符")
        for row in new:
            pid=row["protein_id"]
            mapping=links[pid]
            gid=mapping["gene_id"]
            current=existing.get((sid,gid))
            exact_sequence=new_subjects[pid]==extra[missing]
            exact_self=sid=="Hv" and pid==EXACT_HV and missing==MAIN and exact_sequence
            classification="existing_candidate" if current else "outside_catalog"
            by_scope[classification].add(gid)
            groups[classification]+=1
            if current:
                within_proteins.add(pid)
            else:
                outside_proteins.add(pid)
            qualified=(float(row["pident"])>=rules["homology_identity"] and
                       min(float(row["query_coverage"]),float(row["target_coverage"]))>=rules["homology_reciprocal_coverage"])
            if qualified and not current:
                outside_qualified.add(gid)
            if exact_self and float(row["pident"])==100 and float(row["query_coverage"])==float(row["target_coverage"])==1:
                exact_proteins.add(pid)
            enriched.append(dict(species=sid, gene_id=gid,transcript_id=mapping["transcript_id"],
                 gff_transcript_id=mapping["gff_transcript_id"],**row, catalog_scope=classification,
                 historical_identity_status=current["audited_identity_status"] if current else "NA",
                 historical_family=current["SDR_family"] if current else "NA",
                 shared_291_hit=pid in base_proteins, v03_homology_gate=qualified,
                 exact_reference_sequence=exact_sequence, known_Hv_self_exact_match=exact_self))
        if sid=="Hv":
            require(exact_proteins=={EXACT_HV} and links[EXACT_HV]["gene_id"] in by_scope["existing_candidate"],
                    "大麦已知精确匹配没有得到完整可核查的 HSP")
        for query,hit_rows,source,origin in ((archived,historical,folders[sid]/"blast.tsv","historical_full_proteome"),
                                     (missing,new,OUTPUTS/sid/"blast.tsv","new_single_query_full_proteome")):
            require(all(r["query_id"]==query for r in hit_rows),f"{sid} 参考覆盖归档串库")
            coverage.append(dict(species=sid,query_id=query,source_scope=origin,
                                 official_proteins=checks[sid]["official_records"],searched_proteins=checks[sid]["official_records"],
                                 target_residues=checks[sid]["target_residues"], hsp_rows=len(hit_rows),
                                 hit_proteins=len({r["protein_id"] for r in hit_rows}),sha256=sha256(source),source=relative(source)))
            paired.extend(dict(species=sid,source_scope=origin,**row) for row in hit_rows)
        summaries.append(dict(species=sid,new_query=missing,searched_proteins=checks[sid]["official_records"],
            new_hsp=hits,hit_proteins=len(ids),hit_loci=len(by_scope["existing_candidate"]|by_scope["outside_catalog"]),
            existing_candidate_hsp=groups["existing_candidate"],existing_candidate_proteins=len(within_proteins),
            existing_candidate_loci=len(by_scope["existing_candidate"]),
            existing_proteins_without_shared_291_hit=len(within_proteins-base_proteins),
            outside_catalog_hsp=groups["outside_catalog"],outside_catalog_proteins=len(outside_proteins),
            outside_catalog_loci=len(by_scope["outside_catalog"]),outside_catalog_v03_homology_gate_loci=len(outside_qualified),
            known_Hv_self_exact_proteins=len(exact_proteins)))
        require(hits==groups["existing_candidate"]+groups["outside_catalog"], f"{sid} HSP 对账不符")
    emit(OUT/"seven_species_reference_coverage.tsv",coverage)
    emit(OUT/"paired_reference_hits.tsv",paired)
    emit(OUT/"baseline_291_receipts.tsv",baseline)
    emit(OUT/"new_single_query_hits.tsv",enriched)
    emit(OUT/"outside_catalog_hits.tsv",[r for r in enriched if r["catalog_scope"]=="outside_catalog"],list(enriched[0]))
    emit(OUT/"hv_exact_match.tsv",[r for r in enriched if r["known_Hv_self_exact_match"]],list(enriched[0]))
    emit(OUT/"search_summary.tsv",summaries)
    return summaries


def main():
    scope,folders,inputs=locked_inputs()
    emit(OUT/"historical_input_manifest.tsv",(inputs[k] for k in sorted(inputs)))
    prior=read_json(PRIOR/"execution_snapshot.json")
    engine=version("blastp","-version","blastp:")
    require(engine==prior["versions"]["blastp"] and RULES==prior["rules"],"BLASTP 或 v0.3 规则与历史不兼容")
    common,extra=prepare_panels(folders)
    checks=precheck_targets(scope,folders,RULES)
    receipts={sid:search_one(sid,CONTROL if sid=="Ta" else MAIN,folders[sid],checks[sid],RULES) for sid in SPECIES}
    summaries=summarize(folders,checks,common,extra,RULES)
    for name,r in inputs.items():
        require((ROOT/name).stat().st_size==r["bytes"] and sha256(ROOT/name)==r["sha256"],f"历史输入产生变化：{name}")
    dump(OUT/"search_manifest.json",dict(search_status="COMPLETE",next_action="awaiting_user_review",
        identity_and_family_replay="pending_user_approval", source_snapshot=prior, archive_verified=len(inputs),
        blastp=engine, rules=RULES, panels_sha256=sha256(PANELS/"sha256_manifest.tsv"),targets=checks,runs=receipts,summary=summaries))
    print(f"七次补跑完成，复验 {len(inputs)} 个历史输入文件",flush=True)


if __name__=="__main__":
    main()
