from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
import numpy as np,zlib
from Bio import SeqIO
groups=defaultdict(list)
data={};rank={};strict=[]
for r in rows(D/'Opportunity_Set.tsv'):
 key=r['sp'],r['chr'],int(r['rank'])
 data[key]=r['gene'];rank[r['gene']]=key
 if r['strict']=='SDR114C':strict.append(r['gene'])
pool=defaultdict(list)
for r in rows(D/'data/strata.tsv'):
 if r['scenario']=='main':pool[r['family'],r['mode']].append(r)
prec=[]
for (family,mode),cells in pool.items():
 n=sum(int(r['n']) for r in cells)
 if mode=='A':mu=sum(int(r['n'])*int(r['group2'])/int(r['m']) for r in cells)/n
 else:
  assert all(r['merge']=='0' for r in cells)
  target={g:i for i,r in enumerate(cells) for g in r['genes'].split(',')}
  eligible={}
  for r in rows(D/'Opportunity_Set.tsv'):
   if r['gene'] in target:eligible[tuple(r[k] for k in ('sp','chr','quality','decile','quintile'))]=target[r['gene']]
  assert len(eligible)==len(cells)
  which={}
  for r in rows(D/'Opportunity_Set.tsv'):
   idx=eligible.get(tuple(r[k] for k in ('sp','chr','quality','decile','quintile')))
   if idx!=None:which[rank[r['gene']]]=idx
  counts=Counter(which.values())
  assert all(counts[i]==int(r['m']) for i,r in enumerate(cells))
  score=0
  for (sp,ch,pos),i in which.items():
   near=Counter(which[sp,ch,k] for k in range(pos-10,pos+11) if k!=pos and (sp,ch,k) in which)
   prob=1
   for j,num in near.items():
    m=counts[j]-int(j==i);draw=int(cells[j]['n'])-int(j==i)
    prob*=math.comb(m-num,draw)/math.comb(m,draw)
   score+=int(cells[i]['n'])/counts[i]*(1-prob)
  mu=score/n
 stat=next(r for r in rows(R/'tests.tsv') if r['family']==family and r['mode']==mode and r['stat'] in ['2','partner'])
 se=float(stat['se_mean'])
 prec.append([family,mode,n,mu,stat['simulated_mean'],se,(float(stat['simulated_mean'])-mu)/se,float(stat['fraction'])/mu])
tab(T/'expectations.tsv',prec,'family mode n analytic simulated mcse z observed_over_analytic')
ef={(v['gene'],v['mode']):float(v['delta']) for v in rows(D/'data/effects.tsv')}
pairs=[v for v in rows(D/'Cluster_Microsynteny.tsv') if v['accepted']=='True']
unique=[v for v in pairs if v['partners_a']==v['partners_b']=='1']
comp={g:{g} for g in strict}
def join(a,b):
 q=comp[a]|comp[b]
 for v in q:comp[v]=q
for a,b in itertools.combinations(strict,2):
 if rank[a][:2]==rank[b][:2] and abs(rank[a][2]-rank[b][2])<=10:join(a,b)
for r in unique:join(r['a'],r['b'])
blocks=sorted(set(tuple(sorted(s)) for s in comp.values()))
rng=np.random.default_rng(60611429)
out=[]
for mode in 'AB':
 x=np.array([np.mean([ef[g,mode] for g in b]) for b in blocks])
 sim=rng.choice(x,(2000,len(x))).mean(axis=1)
 out.append([mode,len(pairs),len(unique),len(blocks),max(map(len,blocks)),x.mean(),*np.quantile(sim,[.025,.975])])
tab(T/'unique_blocks.tsv',out,'mode original_links retained_links blocks largest delta low high')
tab(T/'unique_members.tsv',[[i+1,len(b),','.join(b)] for i,b in enumerate(blocks)],'block n members')
print('严格连接',out)
q=C/'cache';seq={s.id:str(s.seq) for s in SeqIO.parse(C/'data/reconstructed.fna','fasta')}
b=zlib.decompressobj(31).decompress((q/'DRR842311.gz').read_bytes()+(q/'DRR842311.cont').read_bytes())
a=b.index(b'@DRR842311.323373 ');r=b[a:].split(b'\n',4)
query=r[1].decode()
assert query==seq['TRIDC2BG049700'][419:569]
rival=seq['TRIDC2AG047110'][419:569]
diff=[j for j,(c,d) in enumerate(zip(query,rival)) if c!=d]
assert len(diff)==1
tab(T/'competition.tsv',[['DRR842311.323373','R1',419,569,len(query),0,1,419+diff[0],r[3][diff[0]]-33]],'read mate start0 stop0 length distance_2B distance_2A distinguishing_position0 phred')
