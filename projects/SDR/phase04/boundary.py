"""用有版本和来源的 LPOR／TIC32／EpSDR 参考复核家族边界。"""
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

from Bio import Phylo, SeqIO
from Bio.Align import PairwiseAligner

from common import C, OUT, emit, fasta, joined, put_fasta, sha, tsv
from references import snapshots

DEST=OUT/"04C"
ARCHIVE=C/"SDR73C_SDR7C/full"
PAPER="https://pubmed.ncbi.nlm.nih.gov/35584121/"
TIC_PAPER="https://pubmed.ncbi.nlm.nih.gov/17035502/"
POR_PAPER="https://doi.org/10.1002/prot.26151"
REFS=(
    ("O80333","SDR73C","地钱全长 cDNA 与光依赖 LPOR","https://pubmed.ncbi.nlm.nih.gov/9697347/"),
    ("Q39617","SDR73C","绿藻 LPOR，蛋白质组检测","https://pmc.ncbi.nlm.nih.gov/articles/PMC7355495/"),
    ("Q01289","SDR73C","豌豆 LPOR，全长和已有生化文献",POR_PAPER),
    ("Q41249","SDR73C","黄瓜光依赖 LPOR",POR_PAPER),
    ("Q6RVV4","SDR7C","植物 SDR7C 的豌豆 TIC32，生化与进口复合体证据",TIC_PAPER),
    ("A2RVM0","SDR7C","拟南芥 TIC32 的蛋白进口复合体证据","https://pubmed.ncbi.nlm.nih.gov/15180984/"),
    ("Q9LDY7","SDR7C","TIC32 同源物；家族为文献和同源证据","https://www.ncbi.nlm.nih.gov/gene/826745"),
)


def euphorbia():
    rows=[]
    for version, tag in (("MW594428.1",1),("MW594429.1",2),("MW594430.1",4),("MW594434.1",8)):
        path=DEST/"references"/f"{version}.embl"
        url=f"https://www.ebi.ac.uk/ena/browser/api/embl/{version}"
        if not path.exists():
            try:
                with urlopen(url,timeout=15) as response:
                    path.write_bytes(response.read())
            except OSError as exc:
                rows.append((dict(accession=version,status="fetch_failed",url=url,error=str(exc)),b""))
                continue
        rec=SeqIO.read(StringIO(path.read_text(encoding="utf-8")),"embl")
        for feat in rec.features:
            if feat.type!="CDS":
                continue
            q=feat.qualifiers
            if q.get("gene") != [f"SCDH-{tag}"]:
                raise RuntimeError(f"{version}：基因标识与论文不符")
            seq=q["translation"][0].encode()
            coding=feat.extract(rec.seq)
            if str(coding.translate(cds=True)).encode()!=seq or rec.annotations["organism"]!="Euphorbia peplus":
                raise RuntimeError(version)
            acc=q["protein_id"][0]
            rows.append((dict(accession=acc,family="SDR7C",status="verified",species="Euphorbia peplus",
                              protein_name=q["product"][0],database="ENA / GenBank",
                              sequence_version=acc.rsplit(".",1)[-1],amino_acids=len(seq),
                              sequence_sha256=hashlib.sha256(seq).hexdigest(),source_sha256=sha(path),
                              evidence_basis=f"EpSDR-{tag}，原始 cDNA 完整 CDS，论文 clade 1",
                              evidence_url=PAPER,nucleotide_accession=rec.id,url=url),seq))
    return rows


def identity(aligner,a,b):
    c=aligner.align(a.decode(),b.decode())[0].counts()
    return c.identities/(c.identities+c.mismatches+c.gaps)


def prepare():
    old={r["tip_id"]:r for r in tsv(ARCHIVE/"members.tsv")}
    archived=dict(fasta(ARCHIVE/"input.fasta"))
    with ThreadPoolExecutor(max_workers=2) as pool:
        uni=pool.submit(snapshots,DEST/"references",REFS)
        ep=pool.submit(euphorbia)
        retrieved=uni.result()+ep.result()
    aligner=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
    archive_refs={t:r for t,r in old.items() if r["role"]=="reference"}
    candidates={t:r for t,r in old.items() if r["role"]=="member"}
    by_cluster={t:r["cluster"] for t,r in archive_refs.items()}
    seqs={t:archived[t] for t in archive_refs}
    metadata=[dict(tip_id=t,accession=r["original_id"],family=r["family"],status="archived",
                   species=r["species"],sequence_version=r["annotation_version"],amino_acids=r["sequence_length"],
                   sequence_sha256=r["sequence_sha256"],source_url=r["source_file"],
                   evidence_basis=r["family_confidence"],cluster=r["cluster"]) for t,r in archive_refs.items()]
    verified=[(r,s) for r,s in retrieved if r["status"]=="verified"]
    new={}
    for i,(row,seq) in enumerate(verified,1):
        top=max((identity(aligner,seq,archived[t]),t) for t in archive_refs)
        close=sorted({by_cluster[t] for t in seqs if identity(aligner,seq,seqs[t])>=.80})
        matches=[r["original_id"] for t,r in candidates.items() if archived[t]==seq]
        admission="excluded_candidate_exact_match" if matches else "included"
        tip=f"N{i:03d}"
        cluster=close[0] if close else "phase04_"+row["sequence_sha256"][:12]
        by_cluster[tip]=cluster
        seqs[tip]=seq
        row.update(tip_id=tip,max_archived_global_identity=round(top[0],4),
                   nearest_archived_accession=old[top[1]]["original_id"],cluster=cluster,
                   similar_clusters=joined(close),exact_candidate_matches=joined(matches),panel_status=admission)
        if not matches:
            new[tip]=seq
    metadata.extend(r for r,s in retrieved)
    emit(DEST/"reference_sequence_inventory.tsv",metadata)
    put_fasta(DEST/"new_reference_proteins.fasta",new.items())
    return old, {r["tip_id"]:r for r in metadata if "tip_id" in r and r.get("panel_status")!="excluded_candidate_exact_match"}, candidates


def run_scenario(name, allowed, refs, candidates, alignment):
    directory=DEST/name
    directory.mkdir(exist_ok=True)
    put_fasta(directory/"alignment.fasta",((k,s) for k,s in alignment.items() if k in allowed))
    iq=next(Path(".venv/phase02/iqtree2").rglob("iqtree2.exe")).resolve()
    opts=["-s","alignment.fasta","-st","AA","-m","MFP","-mset","LG,WAG,JTT,VT,Dayhoff,PMB",
          "-alrt","1000","-B","1000","-seed","31523","-T","2","--prefix","ml","--redo"]
    (directory/"iqtree_command.json").write_text(json.dumps(opts),encoding="utf-8")
    with (directory/"iqtree_console.log").open("wb") as log:
        subprocess.run([iq,*opts],cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=True)
    tree=Phylo.read(directory/"ml.treefile","newick")
    tips={t.name:t for t in tree.get_terminals()}
    ref_by_family={f:{t for t in tips if t in refs and refs[t]["family"]==f} for f in ("SDR73C","SDR7C")}
    splits=[]
    for clade in tree.get_nonterminals():
        side={t.name for t in clade.get_terminals()}
        complement=set(tips)-side
        for s,c in ((side,complement),(complement,side)):
            if ref_by_family["SDR73C"]<=s and ref_by_family["SDR7C"]<=c:
                value=clade.name or ""
                parts=value.split("/")
                sh,uf=map(float,parts) if len(parts)==2 else (0,0)
                splits.append(dict(scenario=name,sh_alrt=sh,ufboot=uf,double_supported=sh>=80 and uf>=95,
                                   candidates_on_SDR73C_side=len(set(candidates)&s),
                                   candidates_on_SDR7C_side=len(set(candidates)&c),
                                   SDR73C_side=joined(sorted(s)),SDR7C_side=joined(sorted(c))))
    rows=[]
    for t,r in candidates.items():
        row=dict(scenario=name,species=r["species"],gene_id=r["gene_id"],protein_id=r["original_id"],tip_id=t)
        distances={}
        for family, ts in ref_by_family.items():
            if not ts:
                raise RuntimeError(family)
            d,best=min((tree.distance(tips[t],tips[q]),q) for q in ts)
            distances[family]=d
            overlap=sum(a!=45 and b!=45 for a,b in zip(alignment[t],alignment[best]))
            row.update({f"{family}_nearest_distance":round(d,7),f"{family}_nearest_accession":refs[best]["accession"],
                        f"{family}_nearest_cluster":refs[best]["cluster"],f"{family}_aligned_residues":overlap,
                        f"{family}_reference_clusters":len({refs[q]["cluster"] for q in ts})})
        row["nearest_family"]=min(distances,key=distances.get)
        row["double_supported_SDR73C_split"]=any(s["double_supported"] and t in s["SDR73C_side"].split(";") for s in splits)
        rows.append(row)
    return rows,splits


def run():
    DEST.mkdir(exist_ok=True)
    (DEST/"references").mkdir(exist_ok=True)
    old,refs,candidates=prepare()
    mafft=next(Path(".venv/phase02/mafft").rglob("mafft.bat")).resolve()
    archived=dict(fasta(ARCHIVE/"alignment.fasta"))
    put_fasta(DEST/"archived_alignment.fasta",archived.items())
    cmd=["--quiet","--thread","1","--add","new_reference_proteins.fasta","--out",
         "extended_alignment.fasta","archived_alignment.fasta"]
    (DEST/"mafft_command.json").write_text(json.dumps(cmd),encoding="utf-8")
    with (DEST/"mafft.log").open("wb") as log:
        subprocess.run([mafft,*cmd],cwd=DEST,stdout=log,stderr=subprocess.STDOUT,check=True)
    alignment=dict(fasta(DEST/"extended_alignment.fasta"))
    full=set(candidates)|set(refs)
    independent=set(candidates)|{t for t,r in refs.items() if r["cluster"]!="04fce15dfb54ea02"
                                and int(r["amino_acids"]) >= (350 if r["family"]=="SDR73C" else 300)}
    panels=dict(expanded=full,without_shared_full_length=independent)
    emit(DEST/"scenario_reference_membership.tsv",[dict(scenario=name,tip_id=t,accession=r["accession"],
         family=r["family"],cluster=r["cluster"],included=t in allowed)
         for name,allowed in panels.items() for t,r in sorted(refs.items())])
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(run_scenario,name,allowed,refs,candidates,alignment) for name,allowed in panels.items()]
        results=[future.result() for future in futures]
    rows=[r for rs,_ in results for r in rs]
    splits=[r for _,ss in results for r in ss]
    emit(DEST/"boundary_candidate_reassessment.tsv",rows)
    emit(DEST/"family_separating_splits.tsv",splits,
         ["scenario","sh_alrt","ufboot","double_supported","candidates_on_SDR73C_side",
          "candidates_on_SDR7C_side","SDR73C_side","SDR7C_side"])


if __name__=="__main__":
    run()
