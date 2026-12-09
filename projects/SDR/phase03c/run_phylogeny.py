"""从冻结成员和独立裁决叠加层构建有界家族树。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256 as digest
from pathlib import Path
import os
import shutil
import subprocess
import sys

from Bio import SeqIO

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"phase03b23"))
from phase23_shared import (AUDIT, CAT, MANUAL, REF, ROOT, SDR, SPECIES, TARGETS, checked, dump, emit, fasta,
                             fasta_records, grouped, read_json, relative, require, sha256, tsv, yes)
from families.run_blast_search import executable

FAMILIES=("SDR114C","SDR117E","SDR119C","SDR368C","SDR460A")
BOUNDARY="SDR73C_SDR7C"
SHARED="04fce15dfb54ea02"
ACCEPTED={"high_confidence","probable"}
METADATA=ROOT/"database/metadata/genome_catalog.json"
MODEL_SET="LG,WAG,JTT,VT,Dayhoff,PMB"
SEED=31523


def clean(seq):
    return seq.removesuffix("*").replace("*","X")


def best_isoform(gene, isoforms, strict):
    label=gene["SDR_family"]
    candidates=[r for r in isoforms if r["identity_status"] in ACCEPTED and r["SDR_family"]==label
                and not yes(r["non_sdr_conflict"])]
    if strict:
        candidates=[r for r in candidates if r["identity_status"]=="high_confidence" and
                    r["family_confidence"]=="formal_supported" and r["model_integrity"]=="apparently_intact"
                    and r["cds_integrity"]=="complete" and not yes(r["protein_has_internal_stop"])
                    and int(r["uncertain_residues"])==0 and (yes(r["core_domain_passed"]) or yes(r["far_pair"]))]
    if not candidates:
        return None

    def rank(r):
        bits={x.split("=")[0]:float(x.split("=")[1]) for x in r["qualified_family_blast"].split(";") if "=" in x}
        return (r["family_confidence"]=="formal_supported",
                r["identity_status"]=="high_confidence",r["model_integrity"]=="apparently_intact",
                r["cds_integrity"]=="complete",yes(r["core_domain_passed"]) or yes(r["far_pair"]),
                r["phylogeny_status"]=="supported" and r["phylogeny_family"]==label,bits.get(label,0),
                r["protein_id"]==gene["evidence_protein_id"],r["protein_id"])
    return max(candidates,key=rank)


def cohort_member(gene, r):
    return dict(species=gene["species_id"],gene_id=gene["gene_id"],stable_locus_key=gene["stable_locus_key"],
                assembly_version=gene["assembly_version"],annotation_version=gene["annotation_version"],
                subgenome=gene["subgenome"],original_id=r["protein_id"],transcript_id=r["transcript_id"],
                identity=r["identity_status"],family=gene["SDR_family"],family_confidence=r["family_confidence"],
                model_integrity=r["model_integrity"],cds_integrity=r["cds_integrity"],
                core_domain_passed=r["core_domain_passed"],far_pair=r["far_pair"],
                phylogeny_status=r["phylogeny_status"],qualified_family_blast=r["qualified_family_blast"],
                sequence_sha256=r["sequence_sha256"],source_file=r["source_file"],role="member",cluster="NA",
                historical_focal=gene["evidence_protein_id"],selection="evidence_ranked_isoform")


def reference_rows(family, rows, refs, count):
    pool=[r for r in rows if r["family"]==family and r["cluster"]!="NA" and
          r["reference_id"] in refs and r["label"] in {"positive","historical_prediction"}]
    ranked=sorted(pool,key=lambda r:(r["label"]!="positive",r["partition"]!="independent",
                                   -int(r["length"]),r["reference_id"]))
    used=set()
    result=[]
    for r in ranked:
        if len(result)>=count:
            break
        if r["cluster"] in used:
            continue
        used.add(r["cluster"])
        result.append(r)
    return result


def anchor_row(r):
    return dict(species=r["species"],gene_id="NA",stable_locus_key="NA",assembly_version="NA",
                annotation_version=r["source_version"],subgenome="NA",original_id=r["reference_id"],
                transcript_id="NA",identity=r["label"],family=r["family"],family_confidence=r["class_evidence"],
                model_integrity="archived_reference",cds_integrity="NA",core_domain_passed="NA",far_pair="NA",
                phylogeny_status="NA",qualified_family_blast="NA",sequence_sha256=r["sequence_sha256"],
                source_file=r["source"],role="reference",cluster=r["cluster"],historical_focal="NA",
                selection=f"archive_anchor:{r['partition']}")


def select_boundary(meta, refs):
    loci=list(tsv(AUDIT/"locus_adjudication_overlay.tsv"))
    iso=grouped(tsv(AUDIT/"isoform_adjudication_overlay.tsv"),"stable_locus_key")
    included, excluded=[], []
    for locus in loci:
        members=iso[(locus["stable_locus_key"],)]
        candidates=members if locus["gene_id"] in TARGETS[:2] else [r for r in members if r["protein_id"]==locus["evidence_protein"]]
        seen=set()
        for r in sorted(candidates,key=lambda x:x["protein_id"]):
            member=dict(species=r["species"],gene_id=r["gene_id"],stable_locus_key=r["stable_locus_key"],
                         assembly_version=r["assembly_version"],annotation_version=r["annotation_version"],
                         subgenome="NA",original_id=r["protein_id"],transcript_id=r["transcript_id"],identity=r["isoform_identity"],
                         family=locus["locus_family"],family_confidence=locus["locus_family_confidence"],
                         model_integrity=r["model_integrity"]+"|"+r["protein_model_review"],cds_integrity=r["cds_integrity"],
                         core_domain_passed=r["qualifying_core"]!="NA",far_pair="NA",phylogeny_status="archived_SDR7C" if yes(r["archived_tree_SDR7C"]) else "NA",
                         qualified_family_blast=r["qualifying_SDR73C_reference_ids"],sequence_sha256=r["sequence_sha256"],
                         source_file=r["source_fasta"],role="member",cluster="NA",historical_focal=locus["evidence_protein"],
                         selection="boundary_locus_representative" if len(candidates)==1 else "boundary_model_comparison")
            if yes(r["weak_hit_excluded"]) or r["sequence_sha256"] in seen:
                excluded.append(member | {"excluded_reason":"below_v03_gate" if yes(r["weak_hit_excluded"]) else "exact_isoform_duplicate"})
                continue
            seen.add(r["sequence_sha256"])
            included.append(member)
    # 两个 SDR73C 历史簇均纳入。共享簇只按一个锚点簇计数。
    fixed_ids=("P21218","Q8W3D9","historical:783","historical:785","historical:233","historical:236",
               "historical:302","historical:304")
    fixed=[r for uid in fixed_ids for r in meta if r["reference_id"]==uid and uid in refs]
    present={(r["family"],r["cluster"]) for r in fixed}
    extra=[r for r in reference_rows("SDR7C",meta,refs,8) if (r["family"],r["cluster"]) not in present]
    anchors=[anchor_row(r) for r in (*fixed,*extra)]
    for r in anchors:
        require(r["original_id"]!="Q42850","边界分析不得重复收录大麦精确自匹配")
    return included,anchors,excluded


def locked_sources(paths):
    previous=read_json(SDR/"phase03b2/run_manifest.json")["artifacts"]
    overlays=read_json(AUDIT/"run_manifest.json")["artifacts"]
    manual={r["path"]:r for r in tsv(MANUAL/"input_manifest.tsv")}
    records=[]
    for path in sorted(set(paths)):
        key=relative(path)
        prior=overlays.get(key) or previous.get(key) or manual.get(key)
        if prior:
            checked(path,prior)
        records.append(dict(path=key,bytes=path.stat().st_size,sha256=sha256(path),
                            previous_sha256=prior["sha256"] if prior else "NA"))
    emit(OUT/"input_manifest.tsv",records)


def write_cohort(directory, rows, sequences):
    directory.mkdir(parents=True,exist_ok=True)
    fields=list(rows[0]) if rows else None
    require(bool(fields),f"空树输入 {directory}")
    records={}
    for r in rows:
        raw=sequences[(r["species"],r["original_id"])] if r["role"]=="member" else sequences[("reference",r["original_id"])]
        require(digest(raw.encode()).hexdigest()==r["sequence_sha256"],f"序列校验失败 {r['original_id']}")
        r["tip_id"]=f"L{len(records)+1:03}" if r["role"]=="member" else f"R{len(records)+1:03}"
        r["sequence_length"]=len(clean(raw))
        r["sequence_has_ambiguity"]="X" in clean(raw)
        records[r["tip_id"]]=clean(raw)
    emit(directory/"members.tsv",rows)
    fasta(directory/"input.fasta",records.items())


def prepare():
    require(read_json(AUDIT/"run_manifest.json")["status"]=="COMPLETE","须先完成裁决叠加层")
    genome=read_json(METADATA)["species"]
    genes=[r for r in tsv(CAT/"Triticeae_SDR_gene_catalog.tsv") if r["SDR_family"] in FAMILIES and yes(r["provisional_accepted"])]
    wanted={r["stable_locus_key"] for r in genes}
    iso=grouped((r for r in tsv(CAT/"Triticeae_SDR_isoform_evidence.tsv") if r["stable_locus_key"] in wanted),"stable_locus_key")
    metadata=list(tsv(REF/"sdr_reference_metadata.tsv"))
    refs={h[0]:s.decode() for h,s in fasta_records(REF/"sdr_reference_expanded.fasta")}
    boundary,anchors,exclusions=select_boundary(metadata,refs)
    jobs={BOUNDARY:{"full":boundary+anchors}}
    rejected=[]
    for family in FAMILIES:
        cohorts={"strict":[],"provisional":[]}
        if family=="SDR460A":
            cohorts["evidence_rich"]=[]
        for gene in (r for r in genes if r["SDR_family"]==family):
            members=iso[(gene["stable_locus_key"],)]
            broad=best_isoform(gene,members,False)
            if broad:
                cohorts["provisional"].append(cohort_member(gene,broad))
            else:
                rejected.append(dict(family=family,gene_id=gene["gene_id"],species=gene["species_id"],reason="no_nonconflicting_matching_admitted_isoform"))
            if yes(gene["strict_comparison"]):
                strict=best_isoform(gene,members,True)
                require(strict is not None,f"严格基因座无合格异构体 {gene['gene_id']}")
                cohorts["strict"].append(cohort_member(gene,strict))
            if family=="SDR460A" and broad and gene["audited_identity_status"]=="high_confidence" and (
                broad["identity_status"]=="high_confidence" and broad["family_confidence"]=="formal_supported" and
                broad["cds_integrity"]=="complete" and broad["model_integrity"]=="apparently_intact" and
                not yes(broad["protein_has_internal_stop"]) and int(broad["uncertain_residues"])==0 and
                not any(yes(gene[k]) for k in ("isoform_conflict","family_competition","non_SDR_conflict"))):
                cohorts["evidence_rich"].append(cohort_member(gene,broad))
        anchor=[anchor_row(r) for r in reference_rows(family,metadata,refs,3)]
        jobs[family]={name: rows+[dict(r) for r in anchor] if rows else [] for name,rows in cohorts.items()}
    all_members=[r for cohorts in jobs.values() for rows in cohorts.values() for r in rows if r["role"]=="member"]
    seqs={("reference",k):v for k,v in refs.items()}
    sources=[METADATA,CAT/"Triticeae_SDR_gene_catalog.tsv",CAT/"Triticeae_SDR_isoform_evidence.tsv",
             REF/"sdr_reference_expanded.fasta",REF/"sdr_reference_metadata.tsv",AUDIT/"locus_adjudication_overlay.tsv",
             AUDIT/"isoform_adjudication_overlay.tsv",AUDIT/"Phase03B23_Report.md"]
    for (sid,),members in grouped(all_members,"species").items():
        wanted={r["original_id"] for r in members}
        source=ROOT/genome[sid]["files"]["protein"]
        sources.append(source)
        seqs.update({(sid,h[0]):s.decode() for h,s in fasta_records(source) if h[0] in wanted})
        require(all((sid,pid) in seqs for pid in wanted),f"{sid} 存在未定位原蛋白")
    locked_sources(sources)
    emit(OUT/"sequence_exclusions.tsv",rejected,["family","gene_id","species","reason"])
    counts=[]
    for family,cohorts in jobs.items():
        for scenario, rows in cohorts.items():
            directory=OUT/family/scenario
            directory.mkdir(parents=True,exist_ok=True)
            counts.append(dict(family=family,scenario=scenario,loci=len({r["stable_locus_key"] for r in rows if r["role"]=="member"}),
                               tips=len(rows),anchors=sum(r["role"]=="reference" for r in rows)))
            if rows:
                write_cohort(directory,rows,seqs)
            else:
                emit(directory/"members.tsv",[],["species","gene_id","stable_locus_key","original_id","role"])
                dump(directory/"status.json",dict(status="not_estimable",reason="archived_strict_set_empty",member_count=0))
    emit(OUT/BOUNDARY/"excluded_isoforms.tsv",exclusions)
    emit(OUT/"cohort_counts.tsv",counts)
    print("\n".join(f"{r['family']} {r['scenario']}: {r['loci']} loci / {r['tips']} tips" for r in counts),flush=True)


def iq_binary():
    hits=list((ROOT/".venv/phase02/iqtree2").rglob("iqtree2.exe"))
    found=os.environ.get("SDR_IQTREE2") or shutil.which("iqtree2") or (str(hits[0]) if len(hits)==1 else "")
    require(found,"未配置 IQ-TREE 2")
    return Path(found).resolve()


def bypass_exact_anchor(rows):
    return [r for r in rows if not (r["role"]=="reference" and r["cluster"]==SHARED)]


def boundary_mask(full, scenario):
    ids=list(tsv(full/"members.tsv"))
    rows=ids
    if scenario=="omit_shared_cluster":
        rows=bypass_exact_anchor(ids)
    elif scenario=="cluster_balanced":
        # 每簇恰留一条参考。优先保留有实验档案的 P21218。
        unique={}
        for r in ids:
            if r["role"]=="reference":
                unique.setdefault((r["family"],r["cluster"]),r["tip_id"])
        rows=[r for r in ids if r["role"]=="member" or r["tip_id"] in unique.values()]
    seqs={r.id:str(r.seq) for r in SeqIO.parse(full/"alignment.fasta","fasta")}
    directory=full.parent/scenario
    directory.mkdir(exist_ok=True)
    emit(directory/"members.tsv",rows)
    tips=[r["tip_id"] for r in rows]
    if scenario=="shared_core":
        short=[r["tip_id"] for r in rows if r["original_id"] in ("AET1Gv20441900.2","TuG1812G0100001929.01.T02")]
        anchors={r["cluster"]:r["tip_id"] for r in reversed(rows) if r["role"]=="reference"}
        require(len(short)==2,"核心比对须含两个短模型")
        keep=[i for i in range(len(next(iter(seqs.values())))) if all(seqs[tip][i] not in "-X?" for tip in short)
              and sum(seqs[tip][i] not in "-X?" for tip in anchors.values())/len(anchors)>=0.8]
    else:
        keep=[i for i in range(len(next(iter(seqs.values())))) if any(seqs[tip][i]!="-" for tip in tips)]
    fasta(directory/"alignment.fasta",[(tip,"".join(seqs[tip][i] for i in keep)) for tip in tips])
    emit(directory/"column_map.tsv",(dict(alignment_col=j,full_alignment_col=i+1) for j,i in enumerate(keep,1)))
    return directory


def sdr114_core(strict):
    """保留严格成员并检验非典型长参考与低占有比对列的影响。"""
    original=list(tsv(strict/"members.tsv"))
    rows=[r for r in original if r["original_id"]!="historical:1544"]
    require(len(original)==len(rows)+1,"SDR114C 的 925 aa 历史参考缺少唯一映射")
    seqs={r.id:str(r.seq) for r in SeqIO.parse(strict/"alignment.fasta","fasta")}
    tips=[r["tip_id"] for r in rows if r["role"]=="member"]
    keep=[i for i in range(len(next(iter(seqs.values()))))
          if 5*sum(seqs[tip][i] not in "-X?" for tip in tips)>=4*len(tips)]
    directory=strict.parent/"strict_core"
    directory.mkdir(exist_ok=True)
    emit(directory/"members.tsv",rows)
    fasta(directory/"alignment.fasta",[(r["tip_id"],"".join(seqs[r["tip_id"]][i] for i in keep)) for r in rows])
    emit(directory/"column_map.tsv",(dict(alignment_col=j,full_alignment_col=i+1) for j,i in enumerate(keep,1)))
    return directory


def mafft(directory):
    cmd=[str(executable(ROOT,"mafft")),"--quiet","--auto","--thread","1","--out","alignment.fasta","input.fasta"]
    with (directory/"mafft.log").open("wb") as log:
        subprocess.run(cmd,cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=True)
    dump(directory/"mafft_command.json",{"command":["mafft",*cmd[1:]],"alignment_sha256":sha256(directory/"alignment.fasta")})


def infer(directory, threads):
    binary=iq_binary()
    inputs=directory/"alignment.fasta"
    state=directory/"iqtree_receipt.json"
    old=read_json(state) if state.exists() else {}
    cmd=[str(binary),"-s",inputs.name,"-st","AA","-m","MFP","-mset",MODEL_SET,
         "-alrt","1000","-B","1000","-seed",str(SEED),"-T",str(threads),"--prefix","ml"]
    plan=dict(command=["iqtree2",*cmd[1:]],alignment_sha256=sha256(inputs),executable_sha256=sha256(binary),
              version=subprocess.check_output([str(binary),"--version"],text=True).splitlines()[0])
    if old==plan and (directory/"ml.treefile").is_file():
        return
    # IQ-TREE 检查点只用于同一输入与参数的续跑。
    if ((directory/"ml.ckp.gz").exists() or (directory/"ml.treefile").exists()) and read_json(directory/"iqtree_plan.json")!=plan:
        raise RuntimeError(f"检查点参数不同 {relative(directory)}")
    dump(directory/"iqtree_plan.json",plan)
    with (directory/"iqtree_console.log").open("ab") as log:
        subprocess.run(cmd,cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=True)
    require((directory/"ml.treefile").is_file() and (directory/"ml.iqtree").is_file(),f"缺少树输出 {directory}")
    dump(state,plan)


def run(workers,threads):
    directories=[OUT/r["family"]/r["scenario"] for r in tsv(OUT/"cohort_counts.tsv") if int(r["tips"])>=4]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for task in as_completed([pool.submit(mafft,d) for d in directories]):
            task.result()
        full=OUT/BOUNDARY/"full"
        directories += [boundary_mask(full,kind) for kind in ("shared_core","cluster_balanced","omit_shared_cluster")]
        directories += [sdr114_core(OUT/"SDR114C/strict")]
        futures={pool.submit(infer,d,threads):d for d in directories}
        failures=[]
        for task in as_completed(futures):
            d=futures[task]
            try:
                task.result()
                print(f"IQ-TREE 完成 {relative(d)}",flush=True)
            except Exception as error:
                failures.append(f"{relative(d)}: {error}")
                print(f"IQ-TREE 失败 {failures[-1]}",flush=True)
        require(not failures,"\n".join(failures))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("prepare","infer"))
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--threads",type=int,default=2)
    args=p.parse_args()
    prepare() if args.action=="prepare" else run(args.workers,args.threads)
