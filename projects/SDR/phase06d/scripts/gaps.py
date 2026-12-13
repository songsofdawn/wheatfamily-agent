from base import *
from concurrent.futures import ProcessPoolExecutor
import time
def scan(s):
 start=time.time();chrom=None;counts={}
 with gzip.open(dna(s,'genome')) as f,open(C/(s+'.gaps'),'w') as out:
  pos=0
  while block:=f.read(4194304):
   if block.rfind(b'>')>block.rfind(b'\n'):block+=f.readline()
   for i,v in enumerate(block.split(b'>')):
    if i:
     h,v=v.split(b'\n',1);chrom=h.split()[0].decode();pos=0
    if (s,chrom) not in den:continue
    v=v.replace(b'\n',b'').replace(b'\r',b'').upper()
    j=v.find(b'N')
    while j>=0:
     e=re.compile(b'N+').match(v,j).end()
     print(chrom,pos+j+1,pos+e,sep='\t',file=out);j=v.find(b'N',e)
    pos+=len(v);counts[chrom]=pos
 assert counts=={c:int(x['span_bp']) for (sp,c),x in den.items() if sp==s},(s,counts)
 print(s,sum(counts.values()),round(time.time()-start,2),flush=True)
if __name__=='__main__':
 with ProcessPoolExecutor(4) as ex:list(ex.map(scan,species))

