"""用 GrainGenes 官方 BGZF 索引提取独立 Svevo Rel.2.0 组装序列。"""
from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
from pathlib import Path
import struct
import sys
from urllib.request import Request, urlopen

OUT = Path(__file__).resolve().parent.relative_to(Path.cwd())
DEST = OUT / "runs/alternate"
BASE = "https://graingenes.org/ggds/whe-svevo2"
FASTA = BASE + "/seq/dna.fa.gz"


def get(url, byte_range=None):
    headers = {"User-Agent":"WheatFamily/1.0","Accept-Encoding":"identity"}
    if byte_range:
        a, b = byte_range
        headers["Range"] = f"bytes={a}-{b-1}"
        url += f"?wheatfamily_range={a}-{b-1}"
    for attempt in range(3):
        try:
            with urlopen(Request(url, headers=headers), timeout=18) as handle:
                if byte_range and (handle.status != 206 or not handle.headers.get("Content-Range","").startswith(f"bytes {a}-{b-1}/")):
                    raise OSError(f"组装服务器未确认 Range {handle.status}")
                data = handle.read()
            if byte_range and len(data) != b-a:
                raise OSError(f"组装服务器响应提前结束 {len(data)}/{b-a}")
            return data
        except OSError:
            if attempt == 2:
                raise


def fasta_coordinates(index, chrom, start, end):
    length, offset, bases, stride = index[chrom]
    assert 1 <= start <= end <= length
    def locate(pos):
        i = pos - 1
        return offset + (i//bases)*stride + i%bases
    return locate(start), locate(end)+1


def transfer(label, chrom, a, b, index, blocks):
    compressed, offsets = zip(*blocks)
    lo, hi = fasta_coordinates(index, chrom, a, b)
    head = bisect_right(offsets, lo)-1
    tail = bisect_right(offsets, hi-1)
    boundaries = [head]
    while boundaries[-1] < tail:
        next_block = bisect_right(compressed, compressed[boundaries[-1]]+8*1024*1024)-1
        boundaries.append(min(tail, next_block))
    ranges = list(zip(boundaries, boundaries[1:]))
    work = DEST / label
    work.mkdir(exist_ok=True, parents=True)
    def chunk(pair):
        start, end = pair
        name = work / f"{start}_{end}.bgz"
        size = compressed[end]-compressed[start]
        if not name.exists() or name.stat().st_size != size:
            data = get(FASTA, (compressed[start], compressed[end]))
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as zipped:
                assert len(zipped.read()) == offsets[end]-offsets[start]
            name.write_bytes(data)
        return name
    output = DEST / f"{label}.fa"
    draft = output.with_suffix(".fa.part")
    checksum = hashlib.sha256()
    length = 0
    with ThreadPoolExecutor(max_workers=3) as pool, draft.open("wb") as handle:
        handle.write(f">{chrom}:{a}-{b}\n".encode())
        for (start,end), path in zip(ranges,pool.map(chunk,ranges),strict=True):
            with gzip.open(path,"rb") as bgzf:
                data = bgzf.read()
            seq = data[max(lo-offsets[start],0):hi-offsets[start]].replace(b"\n",b"").replace(b"\r",b"").upper()
            checksum.update(seq)
            length += len(seq)
            for i in range(0,len(seq),100):
                handle.write(seq[i:i+100] + b"\n")
    assert length == b-a+1, (label,length,b-a+1)
    draft.replace(output)
    return label, chrom, a, b, length, checksum.hexdigest()


def main():
    DEST.mkdir(exist_ok=True, parents=True)
    indices = [DEST/"reference.fai",DEST/"reference.gzi"]
    for path in indices:
        if not path.exists():
            path.write_bytes(get(FASTA + path.suffix))
    index = dict((line.split()[0],tuple(map(int,line.split()[1:]))) for line in indices[0].read_text().splitlines())
    gzi = indices[1].read_bytes()
    assert struct.unpack_from("<Q",gzi)[0] == (len(gzi)-8)//16
    blocks = [(0,0)] + list(struct.iter_unpack("<QQ",gzi[8:]))
    default = [("Chr4A","Chr4A",1,index["Chr4A"][0]), ("Chr7A","Chr7A",1,index["Chr7A"][0]),
               ("Chr6B_tip","Chr6B",1,5_000_000)]
    tasks = [t for t in default if len(sys.argv)==1 or t[0] in sys.argv[1:]]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for result in pool.map(lambda t: transfer(*t,index,blocks),tasks):
            print(*result,sep="\t",flush=True)


if __name__ == "__main__":
    main()
