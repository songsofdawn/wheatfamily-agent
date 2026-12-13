from base import *
import math,time,numpy as np,warnings
from statistics import NormalDist
ids=[];species_i=[];chrom=[];groups=[];q=[];ds=[];rel=[];dens=[];pos=[];labels=[];pv=[];sg=[]
for sp in species:
 for x in rows(C/(sp+'.tsv')):
  ids.append(x['gene']);species_i.append(sp);chrom.append(sp+x['chr']);groups.append(int(x['group']));q.append(int(x['quality']));ds.append(int(x['quintile']));rel.append(int(x['decile']));dens.append(int(x['rank']));pos.append((int(x['left'])+int(x['right']))//2);labels.append(x['strict']);pv.append(x['provisional']);sg.append(x['sub'])
chrom=np.unique(chrom,return_inverse=True)[1];sg=np.array(sg);sp=np.array(species_i);lin=np.unique(np.char.add(sp,sg),return_inverse=True)[1]
groups,q,ds,rel,ranks,pos,labels,pv=map(np.asarray,[groups,q,ds,rel,dens,pos,labels,pv])
idx={k:i for i,k in enumerate(ids)};assert len(idx)==len(ids)
assert all(np.array_equal(ranks[chrom==j],np.arange(1,sum1+1)) for j,sum1 in zip(*np.unique(chrom,return_counts=True)))
dist=chrom*100000+ranks
def metrics(v,k,details):
 order=np.argsort(dist[v],axis=1);a=np.take_along_axis(v,order,axis=1);diff=np.diff(dist[a],axis=1)
 edge=diff<=k;before=np.pad(edge,((0,0),(1,0)));after=np.pad(edge,((0,0),(0,1)));paired=before|after
 partners=np.take_along_axis(paired,np.argsort(order,axis=1),axis=1)
 out={'partner':paired.sum(1)}
 if details:
  out['edges']=sum(((dist[a[:,i:]]-dist[a[:,:-i]])<=k).sum(1) for i in range(1,min(k+1,v.shape[1])))
  starts=~before;st0=np.maximum.accumulate(starts*np.arange(v.shape[1]),axis=1)
  sizes=(1+np.arange(v.shape[1])-st0)*(~after)
  out['clusters']=(sizes>=2).sum(1);out['max_component']=sizes.max(1)
  for i in range(2,8):out['size'+str(i)]=(sizes==i).sum(1)
  out['size8plus']=(sizes>=8).sum(1)
  # 邻近起点通常与中点同序，物理距离仍须按中点重新排序
  p=np.sort(chrom[a]*2000000000+pos[a],axis=1);delta=np.diff(p,axis=1)
  near=np.minimum(np.pad(delta,((0,0),(1,0)),constant_values=3000000000),np.pad(delta,((0,0),(0,1)),constant_values=3000000000))
  with warnings.catch_warnings():
   warnings.simplefilter('ignore');out['nearest_bp']=np.nanmedian(np.where(near<1000000000,near,np.nan),axis=1)
 return out,partners
def draw(pool,n,N,rng):
 a=rng.integers(len(pool),size=(N,n))
 if n>1:
  if len(pool)<n*n:
   for i in range(N):a[i]=rng.choice(len(pool),n,replace=False)
  else:
   while True:
    dup=(np.diff(np.sort(a,axis=1),axis=1)==0).any(1)
    if not dup.any():break
    a[dup]=rng.integers(len(pool),size=(dup.sum(),n))
 return pool[a]
def strata(mode,T,mask,quality,scenario,f):
 base=(lin if mode=='A' else chrom)*3+(q if quality else 0)
 packs=[]
 for key in np.unique(base[T]):
  u=np.flatnonzero(mask&(base==key));tags=np.flatnonzero(T&(base==key))
  for merge,(di,ri) in enumerate([(1,1),(2,1),(5,1),(5,2),(5,10)]):
   c=rel[u]//ri*10+ds[u]//di;gt=rel[tags]//ri*10+ds[tags]//di
   cells=[(u[c==b],tags[gt==b]) for b in np.unique(gt)]
   if all(len(a)>len(t) for a,t in cells):break
  for a,t in cells:
   packs.append((a,t))
   if scenario!='pilot':
    cellsout.append(dict(scenario=scenario,family=f,mode=mode,base=int(key),merge=merge,cell=str((int(rel[t[0]]//ri),int(ds[t[0]]//di))),m=len(a),n=len(t),group2=int((groups[a]==2).sum()),frozen=len(a)==len(t),log10=math.log10(math.comb(len(a),len(t))),genes=','.join(ids[i] for i in t)))
 return packs
def summarize(obs,v):
 v=v[np.isfinite(v)];n=len(v)
 if not n or not np.isfinite(obs):return dict(obs='NA',mean='NA',delta='NA',ratio='NA',exceed='NA',p='NA',mcse='NA',wilson_low='NA',wilson_high='NA',null025='NA',null975='NA',draws=n)
 x=int((v>=obs).sum());p=(1+x)/(1+n);mu=v.mean();z=1.959964;h=x/n;d=1+z*z/n;cen=(h+z*z/(2*n))/d;half=z*math.sqrt(h*(1-h)/n+z*z/(4*n*n))/d
 return dict(obs=obs,mean=mu,delta=obs-mu,ratio=obs/mu if mu else 'NA',exceed=x,p=p,mcse=math.sqrt(p*(1-p)/(1+n)),wilson_low=max(0,cen-half),wilson_high=min(1,cen+half),null025=np.quantile(v,.025),null975=np.quantile(v,.975),draws=n)
cellsout=[];effects=[];secondary=[];results=[];rob=[]
def run(scenario,f,N,mode,mask=None,k=10,quality=True,tags=None):
 if mask is None:mask=np.ones(len(q),bool)
 if quality:mask=mask&(q>0)
 T=mask&((labels==f) if tags is None else tags);packs=strata(mode,T,mask,quality,scenario,f)
 if not packs:raise ValueError(scenario)
 t=np.concatenate([b for a,b in packs]);n=len(t)
 seed=int(hashlib.sha256((str(cfg['seed'])+scenario+mode+f).encode()).hexdigest()[:12],16);rng=np.random.default_rng(seed)
 logspace=sum(math.log10(math.comb(len(a),len(b))) for a,b in packs)
 assert logspace>0
 main=scenario=='main'
 info=dict(scenario=scenario,family=f,mode=mode,rank_limit=k,opportunities=int(mask.sum()),n=n,occupied_cells=len(packs),min_pool=min(len(a) for a,b in packs),frozen=sum(len(b) for a,b in packs if len(a)==len(b)),log10_space=logspace,seed=seed)
 if mode=='A':
  obs=groups[t]==2;om={i:int((groups[t]==i).sum()) for i in range(1,8) if main or i==2}
 else:
  om,obs=metrics(t[None,:],k,True);om={h:v[0] for h,v in om.items()};obs=obs[0]
 hist=collections.defaultdict(list);es=np.zeros(n)
 for low in range(0,N,3000):
  V=np.column_stack([draw(a,len(b),min(3000,N-low),rng) for a,b in packs])
  if mode=='A':
   y=groups[V];v={i:(y==i).sum(1) for i in om};hit=y==2
  else:v,hit=metrics(V,k,main or scenario=='pilot')
  for key,b in v.items():hist[key].append(b)
  es+=hit.sum(0)
 if main and f==families[0]:
  for i,r in enumerate(t):effects.append(dict(gene=ids[r],mode=mode,obs=int(obs[i]),mean=es[i]/N,delta=obs[i]-es[i]/N))
 for key,v in hist.items():
  z=np.concatenate(v)
  if mode=='B' and key!='partner':
   if main:secondary.append(dict(family=f,stat=key,n=n,observed=om[key],mean=z.mean(),null025=np.quantile(z,.025),null975=np.quantile(z,.975)))
   continue
  summary=summarize(om[key]/n,z/n)
  variable=sum(len(b) for a,b in packs if len(np.unique(groups[a]==key))>1 and len(a)>len(b)) if mode=='A' else n-info['frozen']
  r=dict(**info,stat=key,num=om[key],exchangeable_labels=variable,edges=om.get('edges','NA'),clusters=om.get('clusters','NA'),**summary)
  if main:
   assert np.std(z)>0 and variable>0
   results.append(r);np.save(C/(f+mode+str(key)+'.npy'),z)
  elif scenario!='pilot':rob.append(r)
 return info
def pair(name,**opt):
 for mode in 'AB':run(name,families[0],cfg['sensitivity'],mode,**opt)
if __name__=='__main__':
 tic=time.time();pilot=[]
 t=np.flatnonzero(labels==families[0]);m,_=metrics(t[None,:],10,True);assert [int(m[key][0]) for key in ['partner','edges','clusters']]==[55,79,17]
 for f in families:
  for m in 'AB':
   start=time.time();r=run('pilot',f,cfg['pilot'],m);pilot.append(dict(**r,seconds=time.time()-start,trial=cfg['pilot']))
 save('data/pilot.tsv',pilot);print('试运行完成',time.time()-tic,flush=True)
 if '--main' not in sys.argv:sys.exit()
 for f in families:
  for m in 'AB':
   run('main',f,cfg['N'],m);print(f,m,time.time()-tic,flush=True)
 save('Spatial_Null_Model_Results.tsv',results);save('data/secondary.tsv',secondary);save('data/effects.tsv',effects)
 holm=sorted(results,key=lambda r:r['p']);assert len(holm)==32
 prev=0;mt=[]
 for i,r in enumerate(holm):
  prev=max(prev,min(1,(32-i)*r['p']));mt.append(dict(family=r['family'],mode=r['mode'],stat=r['stat'],p=r['p'],holm=prev,rank=i+1))
 save('Multiple_Testing_Results.tsv',mt)
 def remove(ix):
  mask=np.ones(len(q),bool)
  for i in ix:
   b=[idx[g.split('|')[1]] for g in cl[i]['members'].split(';')];mask[min(b):max(b)+1]=False
  return mask
 for i in range(17):pair('drop_'+str(i+1),mask=remove([i]))
 for i,j in itertools.combinations(range(1,5),2):pair('top_1_'+str(i+1)+'_'+str(j+1),mask=remove([0,i,j]))
 for b in 'ABDHR':pair('omit_'+b,mask=sg!=b)
 for s in species:pair('material_'+s,mask=sp==s)
 for k in [5,20]:pair('rank_'+str(k),k=k)
 pair('internal',mask=(rel>0)&(rel<9));pair('all_coding',quality=False);pair('provisional',tags=pv==families[0])
 pair('06C_exploratory',tags=(labels==families[0])|(np.array(ids)=='TRIDC2AG051180'))
 save('Robustness_Analysis.tsv',rob);save('data/strata.tsv',cellsout);print('总秒',time.time()-tic)


