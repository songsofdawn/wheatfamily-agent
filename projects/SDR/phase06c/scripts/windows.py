from base import *
from concurrent.futures import ThreadPoolExecutor
def regions(s):
 targets=collections.defaultdict(list);seq={}
 for k,x in cases.items():
  if x['species_id']==s:
   a,b=int(x['start'])-5001,int(x['end'])+5000
   targets[x['chromosome']].append((a,b,k));seq[k]=b''
 chrom=None; pos=0
 with gzip.open(dna(s,'genome')) as f:
  while chunk:=f.read(2**22):
   if chunk.rfind(b'>')>chunk.rfind(b'\n'):chunk+=f.readline()
   for j,block in enumerate(chunk.split(b'>')):
    if j:
     header,block=block.split(b'\n',1);chrom=header.split()[0].decode();pos=0
    if chrom in targets:
     block=block.replace(b'\n',b'').replace(b'\r',b'')
     for a,b,k in targets[chrom]:
      if a<pos+len(block) and b>pos:seq[k]+=block[max(0,a-pos):b-pos]
     pos+=len(block)
 for vals in targets.values():
  for a,b,k in vals:assert len(seq[k])==b-a,k
 put(C/(s+'.fa'),{k:v.decode().upper() for k,v in seq.items()});print(s,len(seq),flush=True)
with ThreadPoolExecutor(2) as ex:list(ex.map(regions,['Aet','Tdic']))
old=fasta(F/'windows.fa')
w={**fasta(C/'Aet.fa'),**fasta(C/'Tdic.fa')}
assert old==w and len(w)==38
put(C/'windows.fa',w)
save('data/window_check.tsv',[dict(gene=k,length=len(v),sha256=digest(v),N=v.count('N'),match_06A=v==old[k]) for k,v in w.items()])
