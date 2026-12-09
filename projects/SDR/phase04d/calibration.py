"""SDR460A 生化参考分层、簇隔离、模型对照与补充参考拓扑。"""
from collections import Counter, defaultdict
import gzip
from contextlib import nullcontext
from pathlib import Path
import subprocess

from Bio import Phylo
from Bio.Align import PairwiseAligner
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
import pyhmmer
from base import C, OUT, P, RUN, emit, fasta, joined, put_fasta, receipt, sha, tsv
from references import snapshots

DEST=OUT/"04_calibration"
SDR=OUT.parent
PRE=SDR/"phase02c"
WORK=RUN/"calibration"
AA=pyhmmer.easel.Alphabet.amino()
CLASS={
    "P52575":("PIP_family_function_positive","IFR","生化和晶体结构，催化 Lys144","https://pubmed.ncbi.nlm.nih.gov/16600295/"),
    "P52576":("PIP_family_function_positive","IFR","豌豆 IFR 克隆及产物证据","https://www.uniprot.org/uniprotkb/P52576/publications"),
    "P52580":("homology_only","IFR_like","玉米 IRL 蛋白，底物专一性待证","https://www.uniprot.org/uniprotkb/P52580/entry"),
    "Q8VYH7":("homology_only","IFR_like","水稻 IRL，表达/抗逆与家族同源","https://www.uniprot.org/uniprotkb/Q8VYH7/entry"),
    "Q9LL41":("PIP_family_function_positive","PCBER","催化证据，可作 PIP 家族阳性与 IFR 活性对照","https://pubmed.ncbi.nlm.nih.gov/10066819/"),
    "Q9LD14":("PIP_family_function_positive","PLR","实验功能 PLR，可作 PIP 家族阳性与 IFR 活性对照","https://www.uniprot.org/uniprotkb/Q9LD14/entry"),
    "Q4W2K4":("PIP_family_function_positive","LAR","Vitis LAR1 有配体结构及功能","https://www.rcsb.org/structure/3I52"),
    "Q84V83":("PIP_family_function_positive","LAR","Desmodium LAR 独立功能","https://www.uniprot.org/uniprotkb/Q84V83/entry"),
    "Q9FVQ6":("development_family_function","PrR","归档 Arabidopsis PCBER-like 支系，已有 7CS 系列结构；校准成员","https://www.uniprot.org/uniprotkb/Q9FVQ6/entry"),
}
GA_MIN={"core":.60,"FAR_pair":.50}


def identity(aln,a,b):
    c=aln.align(a.decode(),b.decode())[0].counts()
    return c.identities/(c.identities+c.mismatches+c.gaps), (c.identities+c.mismatches)/max(len(a),len(b))


def components(data,aln):
    head={k:k for k in data}
    def root(k):
        while head[k]!=k:
            k=head[k]
        return k
    scores={}
    for i,a in enumerate(sorted(data)):
        for b in sorted(data)[i+1:]:
            x,y=identity(aln,data[a],data[b])
            scores[a,b]=x,y
            if x>=.70 and y>=.75:
                head[root(b)]=root(a)
    groups=defaultdict(set)
    for a in data:
        groups[root(a)].add(a)
    return {a:min(g) for g in groups.values() for a in g},scores


def seq_objects(data):
    return pyhmmer.easel.DigitalSequenceBlock(AA,[pyhmmer.easel.TextSequence(name=k,sequence=s.decode().strip("*").replace("*","X"))
                                                   .digitize(AA) for k,s in data.items()])


def search(model,targets,label,minimum=None):
    rows=[]
    hits=next(iter(pyhmmer.hmmsearch(model,targets,cpus=1,E=10,domE=10)))
    for hit in hits.reported:
        for dom in hit.domains.reported:
            a=dom.alignment
            name=hit.name.decode() if isinstance(hit.name,bytes) else hit.name
            cov=(a.hmm_to-a.hmm_from+1)/model.M
            rows.append(dict(model=label,sequence=name,seq_bits=hit.score,domain_bits=dom.score,
                             i_evalue=dom.i_evalue,coverage=round(cov,6),seq_from=a.target_from,seq_to=a.target_to,
                             model_from=a.hmm_from,model_to=a.hmm_to,
                             score_pass=bool(minimum and hit.score>=minimum[0] and dom.score>=minimum[1])))
    return rows


def external_panel():
    old= {r["accession"]:r for r in tsv(P/"04B/supplemental_reference_audit.tsv")}
    all_external=[]
    for k,v in CLASS.items():
        role,activity,basis,url=v
        path=P/"04B/references"/f"{k}.json"
        if k in old and path.exists():
            import json
            seq=json.loads(path.read_text(encoding="utf-8"))["sequence"]["value"].encode()
            all_external.append((old[k]|dict(panel_role=role,activity=activity,evidence=basis,publication=url),seq))
        else:
            all_external.append((dict(accession=k,panel_role=role,activity=activity,evidence=basis,publication=url),b""))
    missing=[(r["accession"],"SDR460A",r["evidence"],r["publication"]) for r,s in all_external if not s]
    retrieved={r["accession"]:(r,s) for r,s in snapshots(DEST/"references",missing)}
    for r,seq in all_external:
        if not seq:
            meta,seq=retrieved[r["accession"]]
            r=meta|r
        yield r,seq


def main():
    DEST.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    params=next(r for r in tsv(SDR/"phase03b2/config/hmm_model_policy.tsv") if r["model"]=="B32")
    path=Path(params["path"])
    assert sha(path)==params["sha256"]
    training=dict(fasta(path.with_suffix(".fa")))
    training_alignment=dict(fasta(path.with_suffix(".afa")))
    with pyhmmer.plan7.HMMFile(path) as hmm:
        model=next(hmm)
    b32_cut=(float(params["sequence_cutoff"]),float(params["domain_cutoff"]))
    panel_seqs=dict(fasta(PRE/"runs/panel_sequences.fasta"))
    ext=list(external_panel())
    seqs={r["accession"]:s for r,s in ext if s}
    meta={r["accession"]:r for r,s in ext}
    negative_sources=[
        (PRE/"benchmark/hard_negative_panel.tsv","hard_negative"),
        (PRE/"benchmark/independent_positive_panel.tsv","competing_SDR_family"),
    ]
    for source,role in negative_sources:
        for r in tsv(source):
            pid=r["panel_id"]
            if r["partition"]!="strict_observed_holdout" or r["representative"]!="True" or r["SDR_family"]=="SDR460A":
                continue
            if pid not in panel_seqs:
                continue
            seqs[pid]=panel_seqs[pid]
            meta[pid]=r|dict(panel_role=role,activity=r["protein_name"],evidence=r["experimental_evidence"])
    arch={r["original_id"]:r for r in tsv(C/"SDR460A/provisional/members.tsv") if r["role"]=="reference"}
    chrom_seq=dict(fasta(C/"SDR460A/provisional/input.fasta"))
    for k,r in arch.items():
        if k not in seqs:
            seqs[k]=chrom_seq[r["tip_id"]]
            meta[k]=dict(accession=k,panel_role="training_or_historical_family_reference",activity="NA",
                         evidence=r["family_confidence"],url=r["source_file"])
    aligner=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
    d=training|seqs
    clusters,scores=components(d,aligner)
    training_groups={clusters[k] for k in training}
    oldrefs=dict(fasta(SDR/"phase02b/reference/sdr_reference_expanded.fasta"))
    by_family={r["reference_id"]:r for r in tsv(SDR/"phase02b/reference/sdr_reference_metadata.tsv") if r["family"]=="SDR460A"}
    prior={k:oldrefs[k] for k in by_family if k in oldrefs}
    rows=[]
    for k,r in sorted(meta.items()):
        if k not in seqs:
            rows.append(r|dict(panel_id=k,benchmark_status="source_unavailable"))
            continue
        src=seqs[k]
        best=max((1.0,k) if k==x else (scores[tuple(sorted((k,x)))][0],x) for x in training)
        close_prior=[x for x,s in prior.items() if (lambda xy:xy[0]>=.70 and xy[1]>=.75)(identity(aligner,src,s))]
        role=r["panel_role"]
        independent=clusters[k] not in training_groups and not close_prior
        admissible=role in ("PIP_family_function_positive","hard_negative","competing_SDR_family")
        rows.append(r|dict(panel_id=k,sequence_sha256=__import__("hashlib").sha256(src).hexdigest(),
                           cluster=clusters[k],near_training_cluster=clusters[k] in training_groups,
                           near_prior_family_reference=joined(close_prior),nearest_B32_seed=best[1],
                           global_identity_nearest_B32_seed=round(best[0],5),
                           benchmark_status=("independent_cluster_eligible" if independent and admissible else
                                             "related_to_prior_excluded" if admissible else "descriptive_control")))
    selected={}
    for row in rows:
        if row["benchmark_status"]=="independent_cluster_eligible":
            selected.setdefault(row["cluster"],[]).append(row)
    used=set()
    for cluster,rr in selected.items():
        classes={r["panel_role"]=="PIP_family_function_positive" for r in rr}
        if len(classes)==1:
            used.add(min(r["panel_id"] for r in rr))
    for row in rows:
        row["independent_representative"]=row["panel_id"] in used
    emit(DEST/"reference_and_holdout_panel.tsv",rows)
    put_fasta(DEST/"reference_panel.fasta",sorted(seqs.items()))

    ms=list(tsv(C/"SDR460A/provisional/members.tsv"))
    focal={r["tip_id"]:chrom_seq[r["tip_id"]] for r in ms if r["role"]=="member"}
    targets=seq_objects(seqs|focal)
    archived=search(model,targets,"B32",b32_cut)
    domains=[]
    model_sources=[dict(model="B32",path=path.as_posix(),sha256=sha(path),role="family_model",ga_sequence=b32_cut[0],ga_domain=b32_cut[1])]
    for r in tsv(SDR/"phase03b1/config/pfam_versions.tsv"):
        source=Path(r["path"])
        assert sha(source)==r["local_sha256"]
        acc=r["accession"].split(".")[0]
        cut=(float(r["ga_sequence"]),float(r["ga_domain"]))
        with (gzip.open(source,"rb") if source.suffix==".gz" else nullcontext(source)) as model_input:
            with pyhmmer.plan7.HMMFile(model_input) as handle:
                domains.extend(search(next(handle),targets,acc,cut))
        model_sources.append(dict(model=acc,path=source.as_posix(),sha256=sha(source),role=r["role"],
                                  ga_sequence=cut[0],ga_domain=cut[1]))
    emit(DEST/"model_sources.tsv",model_sources)
    emit(DEST/"frozen_model_hits.tsv",archived+domains)
    best_b32={}
    for h in sorted(archived,key=lambda h:-h["domain_bits"]):
        best_b32.setdefault(h["sequence"],h)
    arch_by_seq=defaultdict(list)
    for h in domains:
        if h["score_pass"]:
            arch_by_seq[h["sequence"]].append(h)
    statuses=[]
    for ref in sorted((seqs|focal)):
        b=best_b32.get(ref,{})
        specs=arch_by_seq[ref]
        role_by={r["model"]:r["role"] for r in model_sources}
        core=[h for h in specs if role_by[h["model"]]=="core" and h["coverage"]>=.60]
        pfa={x:[h for h in specs if h["model"]==x and h["coverage"]>=.50] for x in ("PF07993","PF03015")}
        far=any(a["seq_to"]<b["seq_from"] or b["seq_to"]<a["seq_from"] for a in pfa["PF07993"] for b in pfa["PF03015"])
        statuses.append(dict(sequence=ref,B32_domain_bits=b.get("domain_bits","NA"),B32_coverage=b.get("coverage","NA"),
                             B32_reported_score_pass=b.get("score_pass",False),core_GA_coverage_pass=bool(core),FAR_pair=far,
                             NmrA_GA=any(h["model"]=="PF05368" for h in specs),
                             passing_architecture=joined(f'{h["model"]}@{h["seq_from"]}-{h["seq_to"]}' for h in
                                                         sorted(specs,key=lambda h:h["seq_from"])),
                             role=meta.get(ref,{}).get("panel_role","wheat_candidate"),is_independent_representative=ref in used))
    emit(DEST/"frozen_architecture_comparison.tsv",statuses)

    loo=[]
    builder=pyhmmer.plan7.Builder(AA,seed=42)
    for cluster in sorted(training_groups):
        held={k for k in training if clusters[k]==cluster}
        if len(training)-len(held)<3:
            continue
        aligned=[pyhmmer.easel.TextSequence(name=k,sequence=s.decode().replace(".","-"))
                 for k,s in training_alignment.items() if k not in held]
        msa=pyhmmer.easel.TextMSA(name="B32_leave_cluster",sequences=aligned).digitize(AA)
        rebuilt,*_=builder.build_msa(msa,pyhmmer.plan7.Background(AA))
        check={k:d[k] for k in held|used}
        hits=search(rebuilt,seq_objects(check),"B32_leave_cluster")
        best={}
        for h in sorted(hits,key=lambda h:-h["domain_bits"]):
            best.setdefault(h["sequence"],h)
        for k in sorted(check):
            loo.append(dict(held_cluster=cluster,n_training=len(training)-len(held),query=k,
                            query_role="heldout_historical_training" if k in held else meta[k]["panel_role"],
                            B32_domain_bits=best.get(k,{}).get("domain_bits","NA"),
                            B32_model_coverage=best.get(k,{}).get("coverage","NA")))
    emit(DEST/"leave_cluster_out.tsv",loo)
    placement(ms,seqs)
    member_data={r["tree_tip"]:r for r in tsv(P/"04B/SDR460A_member_audit.tsv")}
    expanded={r["sequence"]:r for r in statuses}
    local=defaultdict(set)
    for r in tsv(OUT/"01_methods/replayed/seven_species_collinearity.tsv"):
        if r["family"]=="SDR460A":
            local[r["gene_a"]].add(r["gene_b"])
            local[r["gene_b"]].add(r["gene_a"])
    evo={r["tip"]:r for r in tsv(DEST/"candidate_reference_placement.tsv")}
    emit(DEST/"SDR460A_locus_evidence.tsv",
         [dict(r,uncapped_bilateral_pairs=len(local[r["species"]+"|"+r["gene_id"]]),
               **{f"replicate_{k}":v for k,v in expanded[p].items() if k!="sequence"},
               NJ_assay_reference=evo[p]["nearest_function_reference"],
               NJ_assay_branch=evo[p]["reference_activity"])
          for p,r in member_data.items()])


def placement(ms,seqs):
    old=C/"SDR460A/provisional"
    anchor={r["tip_id"]:r["original_id"] for r in ms if r["role"]=="reference"}
    supplemental={f"X{i:02d}":k for i,k in enumerate(CLASS,1) if k in seqs and k not in anchor.values()}
    put_fasta(WORK/"supplement.fa",((tip,seqs[k]) for tip,k in supplemental.items()))
    mafft=next(Path(".venv/phase02/mafft").rglob("mafft.bat")).resolve()
    import shutil
    shutil.copyfile(old/"alignment.fasta",WORK/"archived.fa")
    with (WORK/"mafft.log").open("wb") as log:
        subprocess.run([mafft,"--quiet","--thread","1","--add","supplement.fa","--out","extended.fa","archived.fa"],
                       cwd=WORK,stdout=log,stderr=subprocess.STDOUT,check=True)
    shutil.copyfile(WORK/"extended.fa",DEST/"supplemental_alignment.fasta")
    aligned=dict(fasta(WORK/"extended.fa"))
    tips=list(aligned)
    def pdist(a,b):
        compare=[(x,y) for x,y in zip(aligned[a],aligned[b]) if x in b"ACDEFGHIKLMNPQRSTVWY" and y in b"ACDEFGHIKLMNPQRSTVWY"]
        return sum(x!=y for x,y in compare)/len(compare) if compare else 1.0
    distances=[[pdist(a,b) for b in tips[:i]]+[0] for i,a in enumerate(tips)]
    tree=DistanceTreeConstructor().nj(DistanceMatrix(tips,distances))
    Phylo.write(tree,DEST/"supplemental_NJ.nwk","newick")
    taxa={x.name:x for x in tree.get_terminals()}
    refs={t:k for t,k in (anchor|supplemental).items() if k in CLASS and CLASS[k][0]=="PIP_family_function_positive"}
    rows=[]
    for r in ms:
        if r["role"]!="member":
            continue
        t=r["tip_id"]
        distance,ref=min((tree.distance(taxa[t],taxa[z]),name) for z,name in refs.items())
        rows.append(dict(tip=t,species=r["species"],gene_id=r["gene_id"],protein_id=r["original_id"],
                         nearest_function_reference=ref,reference_activity=CLASS[ref][1],NJ_distance=round(distance,7)))
    emit(DEST/"candidate_reference_placement.tsv",rows)
    emit(DEST/"supplemental_tree_references.tsv",[dict(tip=t,accession=k) for t,k in (anchor|supplemental).items()])


if __name__=="__main__":
    main()
