"""核对拼接区间的官方基因组字节，并输出可重放的坐标证据。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from pathlib import Path
import re

from base import OUT, RUN, emit, fasta, manifest, tsv

DEST=OUT/"02_annotation"


def slices(path,regions):
    targets=defaultdict(list)
    for r in regions:
        targets[r["chromosome"]].append((int(r["start"]),int(r["end"]),r["region"]))
    remain={r["region"]:int(r["end"])-int(r["start"])+1 for r in regions}
    data=defaultdict(bytearray)
    intervals=[]
    coord=0
    headers=re.compile(br"(?m)^>")
    with gzip.open(path,"rb") as f:
        while remain and (block:=f.read(4*1024*1024)):
            block+=f.readline()
            parts=headers.split(block)
            for i,part in enumerate(parts):
                if i:
                    header,_,part=part.partition(b"\n")
                    chrom=header.split()[0].decode()
                    intervals=targets.get(chrom,[])
                    coord=0
                if not intervals:
                    continue
                seq=part.replace(b"\n",b"").replace(b"\r",b"")
                end=coord+len(seq)
                for a,b,region in intervals:
                    lo,hi=max(a,coord+1),min(b,end)
                    if lo<=hi:
                        data[region].extend(seq[lo-coord-1:hi-coord])
                        remain[region]-=hi-lo+1
                        if not remain[region]:
                            del remain[region]
                coord=end
    if remain:
        raise RuntimeError((path,remain))
    return data


if __name__=="__main__":
    spec=manifest()
    all_regions=list(tsv(DEST/"regions.tsv"))
    def verify(species):
        rows=[r for r in all_regions if r["species"]==species]
        path=Path(spec[species,"genome"]["local_path"])
        direct=slices(path,rows)
        out=[]
        for r in rows:
            region=r["region"]
            _,reused=next(fasta(RUN/"gaps"/region/"region.fa"))
            official=bytes(direct[region]).upper()
            if official!=reused:
                raise RuntimeError(f"官方组装窗口字节差异 {region}")
            out.append(dict(region=region,species=species,official_genome=path.as_posix(),
                            sha256_1based_inclusive=hashlib.sha256(official).hexdigest(),
                            Phase04_window_stitch_match=True))
        return out
    with ThreadPoolExecutor(max_workers=4) as pool:
        emit(DEST/"official_genome_window_verification.tsv",
             [r for result in pool.map(verify,sorted({r["species"] for r in all_regions})) for r in result])
