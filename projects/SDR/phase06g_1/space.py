from base import *
import numpy as np,bisect
cfg=json.loads(load(D/'config.json'))
den={(v['species_id'],v['group_id']):v for v in rows(S/'phase05b/expansion/chromosome_denominators.tsv') if v['group_type']=='chromosome'}
chrom=defaultdict(list);genes={};pool=defaultdict(list);quality=Counter()
for v in rows(D/'Opportunity_Set.tsv'):
 key=v['sp'],v['chr'];id=v['gene'];assert id not in genes
 v={k:int(t) if k in 'left right density N available quality decile quintile rank intact group'.split() else t for k,t in v.items()}
 genes[id]=v;chrom[key].append(v);pool[v['sp'],v['sub']].append(v['density']);quality[v['quality']]+=1
for ar in pool.values():ar.sort()
assert len(genes)==375806 and len(chrom)==77
for key,g in chrom.items():
 assert len(g)==int(den[key]['coding_loci'])
 mids=sorted((v['left']+v['right'])//2 for v in g)
 for i,v in enumerate(sorted(g,key=lambda r:(r['left'],r['right'],r['gene'])),1):
  mid=(v['left']+v['right'])//2;d=bisect.bisect_right(mids,mid+10**6)-bisect.bisect_left(mids,mid-10**6)
  pool1=pool[v['sp'],v['sub']]
  assert v['rank']==i and d==v['density'] and 5*bisect.bisect_left(pool1,d)//len(pool1)==v['quintile']
  assert int(10*mid/int(den[key]['span_bp']))==v['decile'] and v['quality']==1+int(v['intact'] and not v['N'])
  assert v['available']>0 and v['group']==int(v['chr'][0])
print('机会',quality)
strict={f:[v for v in genes.values() if v['strict']==f] for f in fam}
x=strict[fam[0]]
def neighbors(x,k=10):
 return [(u['gene'],v['gene']) for u,v in itertools.combinations(x,2) if u['sp']==v['sp'] and u['chr']==v['chr'] and abs(u['rank']-v['rank'])<=k]
def stat(v,tag,k=10):
 return len(set(itertools.chain.from_iterable(neighbors(v,k)))) if tag=='partner' else sum(r['group']==int(tag) for r in v)
arr=np.load(D/'data/main_draws.npz',allow_pickle=False);results=[];pmax=0
for i,r in enumerate(sorted(rows(D/'Spatial_Null_Model_Results.tsv'),key=lambda r:float(r['p']))):
 f,m,k=r['family'],r['mode'],r['stat'];v=strict[f];n=len(v);num=stat(v,k)
 a=arr[f+m+k];assert len(a)==99999 and n==int(r['n']) and num==int(r['num'])
 p=(1+np.count_nonzero(a>=num))/100000;pmax=max(pmax,min(1,(32-i)*p))
 h=next(t for t in rows(D/'Multiple_Testing_Results.tsv') if (t['family'],t['mode'],t['stat'])==(f,m,k))
 assert max(abs(float(h['holm'])-pmax),abs(p-float(r['p'])),abs(float(r['mean'])-a.mean()/n),abs(float(r['ratio'])-num/a.mean()))<1e-10
 results.append([f,m,k,num,n,num/n,a.mean()/n,a.std()/n/np.sqrt(len(a)),p,pmax,r['seed']])
tab(R/'tests.tsv',results,'family mode stat num n fraction simulated_mean se_mean p holm seed')
spans=defaultdict(list)
for v in rows(D/'Cluster_Locus_Registry.tsv'):spans[int(v['cluster'][1:])].append(genes[v['gene']])
assert len(spans)==17
out=[]
for r in rows(D/'Robustness_Analysis.tsv'):
 s=r['scenario'];v=x;omitted=0
 if s.startswith(('drop','top')):
  blocks=[spans[int(t)] for t in s.split('_')[1:]]
  gone={r['gene'] for b in blocks for r in b};v=[r for r in x if r['gene'] not in gone]
  omitted=sum(max(t['rank'] for t in b)-min(t['rank'] for t in b)+1 for b in blocks)
 if s.startswith('material'):v=[r for r in x if r['sp']==s.split('_')[1]]
 if s.startswith('omit'):v=[r for r in x if r['sub']!=s[-1]]
 if s=='internal':v=[r for r in x if 0<r['decile']<9]
 if s=='provisional':v=[r for r in genes.values() if r['provisional']==fam[0]]
 if s=='06C_exploratory':v=x+[genes['TRIDC2AG051180']]
 num=stat(v,r['stat'],int(r['rank_limit']))
 assert (num,len(v))==(int(r['num']),int(r['n'])),s
 assert int(r['draws'])==9999 and abs((1+int(r['exceed']))/10000-float(r['p']))<1e-10
 if omitted:assert 375806-omitted==int(r['opportunities'])
 out.append([s,r['mode'],len(v),num,r['mean'],r['exceed'],r['p'],r['seed']])
assert len(out)==82
tab(R/'sensitivity.tsv',out,'scenario mode n num archived_mean exceed p seed')
links=[r for r in rows(D/'Cluster_Microsynteny.tsv') if r['accepted']=='True']
assert len(links)==853
for r in links:assert r['outer_L']!='-' and r['outer_R']!='-' and genes[r['a']]['group']==genes[r['b']]['group']
def blocks(links):
 nodes={v['gene']:{v['gene']} for v in x}
 for a,b in neighbors(x)+[(r['a'],r['b']) for r in links]:
  group=nodes[a]|nodes[b]
  for t in group:nodes[t]=group
 return {min(c):sorted(c) for c in nodes.values()}
effects={(r['gene'],r['mode']):float(r['delta']) for r in rows(D/'data/effects.tsv')}
rng=np.random.default_rng(cfg['seed']);bt=[]
for nm,sub in [('local',[]),('same_lineage',[v for v in links if genes[v['a']]['sub']==genes[v['b']]['sub']]),('broad',links)]:
 b=blocks(sub)
 archive={v['block']:sorted(v['members'].split(';')) for v in rows(D/'Ancestral_Block_Registry.tsv') if v['mapping']==nm}
 assert sorted(b.values())==sorted(archive.values())
 for m in 'AB':
  for sg in ['ALL',*'ABDHR']:
   data=[[effects[g,m] for g in archive[k] if sg in ['ALL',genes[g]['sub']]] for k in sorted(archive)]
   z=np.array([np.mean(r) for r in data if r])
   lo,hi=np.quantile(rng.choice(z,(2000,len(z))).mean(1),[.025,.975])
   v=next(v for v in rows(D/'data/block_bootstrap.tsv') if (v['mapping'],v['mode'],v['stratum'])==(nm,m,sg))
   assert np.allclose([z.mean(),lo,hi],[float(v[k]) for k in ['delta','low','high']],atol=1e-11,rtol=0)
   bt.append([nm,m,sg,len(z),z.mean(),lo,hi])
tab(R/'blocks.tsv',bt,'mapping mode stratum blocks delta low high')
print('主项、情景行、分层区间',len(results),len(out),len(bt))
