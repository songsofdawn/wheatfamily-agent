from base import *
import bisect,statistics,math
from concurrent.futures import ProcessPoolExecutor
def gaps(sp):
 g=collections.defaultdict(list)
 for line in open(C/(sp+'.gaps')):
  c,l,h=line.split();g[c].append((int(l),int(h)))
 return g
def overlap(g,a,b):
 if b<a:return 0
 i=max(0,bisect.bisect_left(g,(a,))-1);n=0
 while i<len(g) and g[i][0]<=b:
  l,h=g[i];n+=max(0,min(h,b)-max(l,a)+1);i+=1
 return n
def scan(sp):
 pos=collections.defaultdict(list);seq=collections.defaultdict(list)
 with gzip.open(dna(sp,'gff3'),'rt',encoding='utf8') as f:
  for line in f:
   if '\tgene\t' in line and 'biotype=protein_coding' in line:
    t=line.split('\t')
    if (sp,t[0]) in den:pos[t[0]].append((int(t[3]),int(t[4]),re.search(r'gene_id=([^;\n]+)',line)[1],t[6]))
 for h,v in fa(dna(sp,'protein')):
  k=h.split('gene:')[1].split()[0];v=v.removesuffix('*')
  seq[k].append((v.startswith('M') and not set(v)-set('ACDEFGHIKLMNPQRSTVWY'),len(v),h.split()[0]))
 g=gaps(sp);data=[];pool=collections.defaultdict(list)
 for c,arr in sorted(pos.items()):
  d=den[sp,c];sg=d['subgenome'];assert len(arr)==int(d['coding_loci'])
  mids=sorted((l+h)//2 for l,h,k,t in arr)
  for i,(l,h,k,t) in enumerate(sorted(arr),1):
   mid=(l+h)//2;density=bisect.bisect_right(mids,mid+cfg['radius'])-bisect.bisect_left(mids,mid-cfg['radius'])
   pool[sg].append(density);ng=overlap(g[c],l,h)
   ok,L,p=max(seq[k],default=(False,0,'NA'));q=0 if L==0 else 2 if ok and not ng else 1
   data.append(dict(sp=sp,sub=sg,chr=c,group=c[0],gene=k,left=l,right=h,strand=t,rank=i,relative=round(mid/int(d['span_bp']),9),density=density,N=ng,available=h-l+1-ng,iso=len(seq[k]),protein=p,aa=L,intact=int(ok),quality=q,strict=st.get(k,{}).get('SDR_family','-'),provisional=core.get(k,{}).get('SDR_family','-')))
 for v in pool.values():v.sort()
 for r in data:
  v=pool[r['sub']];r.update(decile=min(9,int(10*r['relative'])),quintile=5*bisect.bisect_left(v,r['density'])//len(v))
 save('cache/'+sp+'.tsv',data);print(sp,len(data),flush=True)
if __name__=='__main__':
 with ProcessPoolExecutor(4) as ex:list(ex.map(scan,species))

