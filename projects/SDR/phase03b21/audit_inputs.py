"""核对七物种的实际查询、目标库和运行凭证，归档统一面板。"""
from argparse import ArgumentParser
from hashlib import sha256 as hash_bytes
from pathlib import Path
import re
import shutil
import subprocess
import sys

import yaml

OUT = Path(__file__).resolve().parent
PREVIOUS = OUT.parent/"phase03b2"
sys.path.insert(0,str(PREVIOUS))
from stage import (A, B1, NEW, ROOT, SDR, SPECIES, COHORTS, RULES, dump, emit, fasta_records, git, indexed,
                   read_json, relative, require, sha256, tsv, version)
from families.run_blast_search import executable


PANEL = OUT/"reference_panel"
TA_COHORTS = ("expanded_blast","negative_blast","hard_negative")
V03 = SDR/"phase02c/reports/SDR_Identification_Protocol_v0.3.md"
HARD = SDR/"phase02c/benchmark/hard_negative_panel.tsv"
EXPANDED = SDR/"phase02b/reference/sdr_reference_metadata.tsv"


def log_db(db):
    proc = subprocess.run([str(executable(ROOT,"blastdbcmd")),"-db",str(db),"-info"],
                          check=True,capture_output=True,encoding="utf-8",errors="replace")
    match = re.search(r"([\d,]+) sequences;\s+([\d,]+) total residues",proc.stdout)
    require(match is not None,"BLAST 目标库统计无法识别")
    return tuple(int(x.replace(",","")) for x in match.groups())


def src_dir(sid):
    return (A if sid=="Ta" else PREVIOUS if sid in NEW else B1)/"runs"/(sid if sid!="Ta" else "")


def actual_names(sid):
    return TA_COHORTS if sid=="Ta" else COHORTS


def sequences(path):
    rows={}
    for header,sequence in fasta_records(path):
        require(header[0] not in rows and bool(sequence),f"FASTA ID 重复或序列为空：{relative(path)} / {header[0]}")
        rows[header[0]]=sequence
    require(bool(rows),f"FASTA 为空：{relative(path)}")
    return rows


def signature(rows):
    return {pid:hash_bytes(s).hexdigest() for pid,s in rows.items()}


def command_log(sid, root, name, cohort):
    if sid=="Ta" and name=="hard_negative":
        path=root/name/"commands.json"
        return read_json(path),path
    path=root/"blast_commands.json"
    data=read_json(path)
    return data[name if sid=="Ta" else cohort], path


def write_report(name, body):
    path=OUT/"reports"/f"{name}.md"
    path.parent.mkdir(exist_ok=True)
    path.write_text(body.strip()+"\n",encoding="utf-8")


def prepare():
    parent=read_json(PREVIOUS/"run_manifest.json")
    archives={phase.name:read_json(phase/"run_manifest.json") for phase in (A,B1,PREVIOUS)}
    snapshot=PREVIOUS/"config/v03_execution_snapshot.yaml"
    config=yaml.safe_load(snapshot.read_bytes())
    require(RULES==config["rule_values"],"v0.3 规则与冻结记录不同")
    versions={"blastp":version("blastp","-version","blastp:"),"mafft":version("mafft","--version","v")}
    require(all(versions[k]==config["versions"][k] for k in versions),"已装搜索软件与冻结记录不同")
    baseline = {r["path"]:r["sha256"] for r in tsv(PREVIOUS/"input_manifest.tsv")}
    baseline.update({p:v["sha256"] for archive in archives.values() for p,v in archive["artifacts"].items()})
    locked={}

    def lock(path,role,digest=""):
        key=relative(path)
        if key in locked:
            return locked[key]["sha256"]
        actual=sha256(path)
        expected=digest or baseline.get(key,"")
        require(not expected or actual==expected,f"历史 SHA-256 与清单不符：{key}")
        locked[key]=dict(path=key,role=role,bytes=path.stat().st_size,sha256=actual,
                         previous_manifest_sha256=expected or "NA")
        return actual

    for path in (snapshot, V03, HARD, EXPANDED, PREVIOUS/"run_manifest.json", PREVIOUS/"input_manifest.tsv",
                 PREVIOUS/"integration/Triticeae_SDR_gene_catalog.tsv", PREVIOUS/"integration/Triticeae_SDR_isoform_evidence.tsv",
                 PREVIOUS/"audit/hard_negative_audit.tsv", PREVIOUS/"comparison/species_SDR_summary.tsv",
                 A/"run_manifest.json",B1/"run_manifest.json",
                 A/"Ta_SDR_final_classification.tsv", A/"Ta_SDR_member_evidence.tsv",A/"Ta_SDR_model_policy.tsv",
                 A/"Ta_SDR_input_audit.tsv", A/"runs/Ta/local_trees/tree_assessments.tsv",
                 ROOT/"scripts/phase02b_benchmark.py",ROOT/"scripts/phase02b_phylogeny.py",
                 ROOT/"database/genomes/Ta/processed/gene_transcript_protein.tsv",
                 SDR/"phase02b/config/rules.yaml",SDR/"phase02b/reference/sdr_reference_expanded.fasta",
                 SDR/"phase02c/config/phase02c_rules.yaml",SDR/"phase02c/runs/panel_sequences.fasta",
                 SDR/"reference/metadata/sdr_model_registry.tsv",SDR/"phase02c/scripts/screen.py",
                 SDR/"phase02c/scripts/review.py",A/"classify.py",A/"search.py",B1/"classify_species.py",
                 PREVIOUS/"audit_members.py",PREVIOUS/"integrate.py",PREVIOUS/"evidence.py",
                 PREVIOUS/"integration/SDR_family_registry.tsv",ROOT/"AGENTS.md",ROOT/"README.md"):
        lock(path,"historical_reference_or_rules")
    for scope in ("At","Os","external_curated"):
        path=SDR/"phase02b"/f"runs/{scope}/negative_blast/blast_queries.fasta"
        if path.is_file():
            lock(path,"archived_tree_reference")
    for name in ("multi","pfam_sensitivity_ga","family","old_hmm","far"):
        lock(A/"runs"/f"{name}.tsv","unchanged_hmm_evidence")
    from inputs import catalog
    for kind in ("protein","gff3","cds"):
        lock(ROOT/catalog()["Ta"]["files"][kind],"official_Ta_input")

    directory=B1/"config"
    PANEL.mkdir(parents=True,exist_ok=True)
    historical_meta=indexed(tsv(EXPANDED),"reference_id")
    common_meta=indexed(tsv(directory/"query_reference_metadata.tsv"),"reference_id")
    negative_meta=indexed(tsv(HARD),"panel_id")
    download_manifest=SDR/"phase02c/runs/panel_download_manifest.tsv"
    lock(download_manifest,"archived_negative_source_versions")
    downloads={r["url"]:r for r in tsv(download_manifest)}
    references={}
    metadata=[]
    manifest=[]
    for cohort in COHORTS:
        filename=f"{cohort}.fasta"
        p=directory/filename
        lock(p,"chosen_archived_reference_panel")
        destination=PANEL/filename
        shutil.copyfile(p,destination)
        references[cohort]=signature(sequences(destination))
        for pid, digest in references[cohort].items():
            ref=common_meta[pid]
            old=historical_meta.get(pid,{})
            hard=negative_meta.get(pid,{})
            assets=[downloads[url] for url in hard.get("source_asset","").split(";") if url in downloads]
            for asset in assets:
                lock(SDR/"phase02c"/asset["path"],"archived_negative_source_record",asset["local_sha256"])
            source_digest=hard.get("sequence_hash") or old.get("sequence_sha256") or ref["sequence_sha256"]
            require(digest==source_digest,f"参考序列摘要不符 {pid}")
            metadata.append(dict(cohort=cohort,query_id=pid,species=ref["species"],family=ref["family"],label=ref["label"],
                         original_protein=old.get("original_protein") or ref.get("original_protein","NA"),
                         accession=hard.get("accession","NA"),partition=ref["partition"],
                         source_asset=hard.get("source_asset",old.get("source",ref["source"])),
                         source_version=old.get("source_version") or ";".join(sorted({r["version"] for r in assets})) or "NA",
                         source_database=hard.get("source_database","Phase 02B expanded references"),
                         source_record_sha256=old.get("source_sha256") or ";".join(r["local_sha256"] for r in assets) or "NA",
                         source_retrieved_at=";".join(r["retrieved_at"] for r in assets) or "NA",
                         sequence_representation=hard.get("sequence_representation","archived_reference_Fasta"),
                         sequence_sha256=digest,panel_version=sha256(B1/"config/v03_execution_snapshot.yaml")))
        manifest.append(dict(file=relative(destination),sha256=sha256(destination),source=relative(p),
                             bytes=destination.stat().st_size,sequence_records=len(references[cohort])))
    lock(directory/"query_reference_metadata.tsv","frozen_reference_labels")
    emit(PANEL/"reference_metadata.tsv",metadata)
    metadata_path=PANEL/"reference_metadata.tsv"
    metadata_count=len(metadata)
    manifest.append(dict(file=relative(metadata_path),sha256=sha256(metadata_path),source="archived_source_metadata",
                         bytes=metadata_path.stat().st_size,sequence_records=metadata_count))
    emit(PANEL/"sha256_manifest.tsv",manifest)

    audit=[]; delta=[]; query_inventory=[]
    for sid in SPECIES:
        base=src_dir(sid)
        for name, cohort in zip(actual_names(sid),COHORTS,strict=True):
            folder=base/name
            queries=folder/"blast_queries.fasta"
            target=folder/"proteome.fasta"
            search_command,cmdpath=command_log(sid,base,name,cohort)
            lock(cmdpath,"original_search_commands")
            # 数据库二进制是报告空间的实物凭证。校验 v5 索引及实际使用的所有卷。
            db=folder/"protein_db"
            index_files=[p for p in folder.glob("protein_db*") if p.is_file()]
            require(index_files,f"缺少 BLAST 目标库：{relative(folder)}")
            for p in index_files:
                lock(p,"original_search_database")
            for path in (queries,target,folder/"blast.tsv",folder/"blast.raw.tsv"):
                lock(path,"original_search_inputs_and_hits")
            observed=signature(sequences(queries))
            selected=references[cohort]
            missing=selected.keys()-observed.keys()
            extra=observed.keys()-selected.keys()
            changed={p for p in observed.keys()&selected.keys() if observed[p]!=selected[p]}
            query_inventory.extend(dict(species=sid,cohort=cohort,query_position=i,query_id=pid,sequence_sha256=digest,
                                        same_as_unified=selected.get(pid)==digest,source_file=relative(queries))
                                   for i,(pid,digest) in enumerate(observed.items(),1))
            for pid in sorted(missing|extra|changed):
                lineage=historical_meta.get(pid,common_meta.get(pid,{}))
                delta.append(dict(species=sid,cohort=cohort,query_id=pid,
                     change="remove" if pid in extra else "add" if pid in missing else "different_sequence_same_id",
                     reference_species=lineage.get("species","NA"),family=lineage.get("family","NA"),
                     source=lineage.get("source","NA"),source_version=lineage.get("source_version","NA"),
                     observed_sha256=observed.get(pid,"NA"),unified_sha256=selected.get(pid,"NA"),
                     observed_fasta=relative(queries),unified_fasta=relative(PANEL/f"{cohort}.fasta")))
            n,residues=log_db(db)
            args=search_command[-1]
            target_cap=int(args[args.index("-max_target_seqs")+1])
            require(args[args.index("-task")+1]=="blastp" and
                    float(args[args.index("-evalue")+1])==RULES["blast_reporting_evalue"] and target_cap==n,
                    f"{sid}/{cohort} 的历史 BLAST 参数异常")
            audit.append(dict(species=sid,cohort=cohort,query_count=len(observed),unified_query_count=len(selected),
                              unchanged_id_and_sequence=len(observed.keys()&selected.keys())-len(changed),
                              query_removed=len(extra),query_added=len(missing),query_changed=len(changed),
                              target_sequences=n,target_residues=residues,target_cap=target_cap,
                              target_scope="historical_candidate_isoforms" if sid=="Ta" and name=="hard_negative" else "full_proteome",
                              original_query_fasta=relative(queries),original_query_sha256=locked[relative(queries)]["sha256"],
                              original_target_fasta=relative(target),original_target_sha256=locked[relative(target)]["sha256"],
                              original_command_file=relative(cmdpath)))
    for sid in SPECIES:
        p,v,h=[r for r in audit if r["species"]==sid]
        require(p["target_sequences"]==v["target_sequences"] and p["original_target_sha256"]==v["original_target_sha256"],
                f"{sid} 原正负目标集合不同")
        require(sid=="Ta" or h["original_target_sha256"]==p["original_target_sha256"],f"{sid} 补充阴性范围与全量不符")
    require(all(r["species"]=="Ta" for r in delta),"原六物种查询面板出现额外差异，需扩大核对")
    emit(OUT/"reference_scope_audit.tsv",audit)
    emit(OUT/"original_query_manifest.tsv",query_inventory)
    emit(OUT/"reference_sequence_differences.tsv",delta)
    emit(OUT/"historical_input_manifest.tsv",(locked[k] for k in sorted(locked)))
    dump(OUT/"execution_snapshot.json",dict(source_snapshot=relative(snapshot),source_snapshot_sha256=sha256(snapshot),
         rules=RULES, versions=versions, reviewed_commit=git("rev-parse","HEAD"), frozen_parent_phase=parent["protocol"],
         latest_scope="existing_candidate_loci_only",confirmed_panel=relative(PANEL/"sha256_manifest.tsv"),
         historical_inputs=len(locked)))
    print(f"七物种 {len(audit)} 个运行队列，{len(delta)} 条查询差异，核验 {len(locked)} 个输入文件",flush=True)


def verify():
    inputs=list(tsv(OUT/"historical_input_manifest.tsv"))
    for r in inputs:
        path=ROOT/r["path"]
        require(path.stat().st_size==int(r["bytes"]) and sha256(path)==r["sha256"],f"历史文件改变：{r['path']}")
    for r in tsv(PANEL/"sha256_manifest.tsv"):
        require(sha256(ROOT/r["file"])==r["sha256"],f"统一参考文件改变：{r['file']}")
    return len(inputs)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    if args.verify:
        print(f"复验 {verify()} 个历史输入")
    else:
        prepare()
