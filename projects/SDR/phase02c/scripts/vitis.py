"""在同一 12X.2 坐标中连接葡萄 v0 与 v1 注释。"""
from collections import Counter, defaultdict
from hashlib import sha256 as digest
import io
import re
import subprocess
from zipfile import ZipFile

from common_c import B, OUT, read_tsv, save, sha256
from families.inputs import fasta
from methods import joined


DIR = OUT / "runs/vitis"
BASE = "https://grapedia.org/wp-content/uploads/2023/11/"


def archive(version):
    name = f"{version}_on_12Xv2"
    path = DIR / f"{name}.zip"
    headers = path.with_suffix(".zip.headers")
    if not path.exists():
        partial = path.with_suffix(".zip.part")
        subprocess.run(["curl.exe","--fail","--silent","--show-error","--location","--continue-at","-",
                        "--max-time","90","--dump-header",str(headers),"-o",str(partial),BASE+path.name],
                       check=True)
        with ZipFile(partial) as z:
            if z.testzip():
                raise ValueError(f"ZIP CRC 校验失败 {path.name}")
        partial.replace(path)
    with ZipFile(path) as z:
        if z.testzip():
            raise ValueError(f"ZIP CRC 校验失败 {path.name}")
        tx, cds = {}, defaultdict(list)
        with io.TextIOWrapper(z.open(f"{name}.gff3"),encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                if len(fields)!=9 or fields[2] not in {"mRNA","CDS"}:
                    continue
                chrom,_,kind,start,end,_,strand,_,raw_attrs = fields
                attrs = dict(item.split("=",1) for item in raw_attrs.split(";") if "=" in item)
                if kind == "mRNA" and "ID" in attrs:
                    tx[attrs["ID"]] = (chrom,int(start),int(end),strand,attrs.get("Parent","NA"))
                elif "Parent" in attrs:
                    cds[attrs["Parent"]].append((int(start),int(end)))
    date = re.findall(r"^date: (.+)",headers.read_text(encoding="utf-8"),re.I|re.M)
    return tx,cds,dict(path=path.relative_to(OUT).as_posix(),url=BASE+path.name,
                       version=f"{version} coordinate transfer / IGGP PN40024 12X.2",
                       retrieved_at=(date[-1] if date else "NA"),bytes=path.stat().st_size,
                       local_sha256=sha256(path),verification="ZIP_CRC_and_local_SHA256")


def disjoint(blocks):
    merged = []
    for start,end in sorted(blocks):
        if merged and start <= merged[-1][1] + 1:
            lo,hi = merged[-1]
            merged[-1] = (lo,max(end,hi))
        else:
            merged.append((start,end))
    return merged


def mapping(vitis):
    DIR.mkdir(exist_ok=True)
    old,old_cds,source0 = archive("v0")
    new,new_cds,source1 = archive("v1")
    save("runs/vitis_download_manifest.tsv",list(source0),[source0,source1])
    pep = dict(fasta(B / "reference/raw/Vitis_vinifera.IGGP_12x.17.pep.all.fa.gz"))
    old_pep = {k.removeprefix("EG:"):v for k,v in
               fasta(B / "reference/raw/Vitis_vinifera.IGGP_12x.pep.all.fa.gz")}
    bins = defaultdict(list)
    for tid,(chrom,_,_,strand,_) in new.items():
        bins[chrom,strand].append(tid)
    expanded,links = [],[]
    for row in vitis:
        pid = row["original_protein"]
        old_id = pid+".t01"
        current = old.get(old_id)
        hits = []
        if current and old_cds.get(old_id):
            chrom,start,end,strand,_ = current
            old_blocks = disjoint(old_cds[old_id])
            old_length = sum(b-a+1 for a,b in old_blocks)
            for tid in bins[chrom,strand]:
                _,lo,hi,_,gene = new[tid]
                if max(start,lo)>min(end,hi) or not new_cds.get(tid):
                    continue
                new_blocks = disjoint(new_cds[tid])
                common = sum(max(0,min(b,d)-max(a,c)+1) for a,b in old_blocks for c,d in new_blocks)
                if not common:
                    continue
                a,b = common/old_length,common/sum(d-c+1 for c,d in new_blocks)
                hit = dict(reference_id=row["reference_id"],old_transcript=old_id,candidate_gene=gene,
                           candidate_transcript=tid,overlap_cds_nt=common,old_cds_fraction=a,v1_cds_fraction=b,
                           protein_present=tid in pep,sequence_sha256=digest(pep[tid].encode()).hexdigest() if tid in pep else "NA",
                           both_at_least_80_percent=min(a,b)>=.8)
                hits.append(hit)
        robust = [h for h in hits if h["both_at_least_80_percent"]]
        genes = {h["candidate_gene"] for h in robust}
        old_sequence = old_pep.get(pid)
        matches = sorted(h["candidate_transcript"] for h in robust if h["candidate_transcript"] in pep)
        status = ("no_v0_coordinate" if not current else "overlap_unresolved" if not genes else
                  "multiple_v1_loci" if len(genes)>1 else "single_v1_locus_no_peptide" if not matches else
                  "single_v1_coordinate_candidate")
        expanded.append(row | dict(v0_gff_transcript=old_id if current else "NA",
                                    v0_gff_coordinate=":".join(map(str,current[:4])) if current else "NA",
                                    exact_historical_archive_protein=bool(old_sequence), v1_candidate_genes=joined(genes),
                                    v1_peptide_ids=joined(matches), phase02c_mapping_status=status))
        links.extend(hits)
    save("benchmark/vitis_historical_mapping.tsv",list(expanded[0]),expanded)
    save("benchmark/vitis_mapping_links.tsv",list(links[0]),links)
    return Counter(r["phase02c_mapping_status"] for r in expanded)
