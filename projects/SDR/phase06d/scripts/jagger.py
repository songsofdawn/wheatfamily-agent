from external import *
import gzip
from pathlib import Path
# 用Ta CDS短词独立定位，达到三个相邻基因则停止扩大。
targets=set()
for line in open(C/'Ta.faa'):
 if line.startswith('>'):targets.add(line[1:].strip())
ref=Path(json.load(open('database/metadata/genome_catalog.json',encoding='utf8'))['species']['Ta']['files']['cds'])
probes={}
with gzip.open(ref,'rt') as f:
 for line in f:
  if line.startswith('>'):k=line[1:].split('.')[0];continue
  if k in targets and len(line.strip())>=32:
   t=line.strip()[:32];probes[t]=k;probes[t.translate(str.maketrans('ACTG','TGAC'))[::-1]]=k
for i in [-2,-3,-4,-5,-6,-7,-8,-9,2,3,4,-10,-11,-12]:
 n=615000000+i*3980000
 fetch(jag(n));f=C/('ja'+str(n))
 if not f.exists() or f.stat().st_size<4000000:continue
 v=''.join(f.read_text().splitlines()[1:])
 hits={g for t,g in probes.items() if t in v};print(n,len(hits),sorted(hits)[:3],flush=True)
 if len(hits)>=3:
  for j in [i-1,i+1]:fetch(jag(615000000+j*3980000))
  break
 time.sleep(.4)

