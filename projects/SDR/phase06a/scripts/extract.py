from common import *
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
def proteins():
 for sp in ['Ta','Tdic','Aet','Td']:
  need={x['evidence_protein_id']:k for k,x in core.items() if x['species_id']==sp}
  seq={}
  with open(C/(sp+'.all.faa'),'w') as out:
   for h,v in fa(dna(sp,'protein')):
    if sp=='Ta':print('>'+h,v.rstrip('*'),sep='\n',file=out)
    if h.split()[0] in need:seq[need[h.split()[0]]]=v.rstrip('*')
  assert set(need.values())==set(seq),set(need.values())-set(seq)
  put(C/(sp+'.faa'),seq)
  need={x['evidence_cds_id']:k for k,x in core.items() if x['species_id']==sp}
  cds={need[h.split()[0]]:v.upper() for h,v in fa(dna(sp,'cds')) if h.split()[0] in need}
  put(C/(sp+'.cds'),cds);print(sp,len(seq),len(cds),flush=True)
with ThreadPoolExecutor(3) as ex:
 tasks=[ex.submit(regions,s) for s in ['Aet','Tdic']];proteins()
 for t in tasks:t.result()
