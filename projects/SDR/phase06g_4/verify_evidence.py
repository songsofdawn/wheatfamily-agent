"""Run with Python 3 and NumPy. Supply paths to Additional files 3 and 4, in that order."""
import io,csv,hashlib,math,sys,zipfile,itertools
from collections import defaultdict
import numpy as np
if not __debug__:raise RuntimeError('Use Python without -O')
z,o=[zipfile.ZipFile(p) for p in sys.argv[1:]]
def rows(name,z=z):
 with z.open(name) as f:yield from csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter='\t')
catalogue=list(rows('Catalogue.tsv'))
for r in catalogue:assert hashlib.sha256(z.read(r['file'])).hexdigest()==r['sha256']
members={r['gene_id']:r for r in rows('S1/Members.tsv')}
strict={g for g,r in members.items() if r['strict_comparison']=='True'}
assert (len(members),len(strict))==(393,316)
placed=defaultdict(list)
for i,v in enumerate(rows('Opportunity_Set.tsv',o),1):
 if v['strict']=='-':continue
 assert v['gene'] in strict and members[v['gene']]['SDR_family']==v['strict']
 placed[v['strict']].append(v)
assert i==375806 and sum(map(len,placed.values()))==306
def nearby(v):
 for a,b in itertools.combinations(v,2):
  if a['sp']==b['sp'] and a['chr']==b['chr'] and abs(int(a['rank'])-int(b['rank']))<=10:
   yield a['gene'];yield b['gene']
arrays=np.load(io.BytesIO(z.read('S7/main_draws.npz')),allow_pickle=False)
results=[]
for v in rows('S7/F2B.tsv'):
 group=v['stat'];loci=placed[v['family']];n=len(loci)
 k=len(set(nearby(loci))) if group=='partner' else sum(a['group']==group for a in loci)
 assert n==int(v['n']) and k==int(v['num'])
 x=arrays[v['family']+v['mode']+group];assert len(x)==99999
 p=(1+int(np.count_nonzero(x>=k)))/(1+len(x))
 for a,b in zip([p,k/n,x.mean()/n,*np.quantile(x/n,[.025,.975])],['p','obs','mean','null025','null975']):
  assert math.isclose(a,float(v[b]),abs_tol=1e-10),b
 results.append((p,float(v['holm'])))
assert len(results)==32
q=0
for i,(p,h) in enumerate(sorted(results)):
 q=max(q,min(1,p*(32-i)));assert math.isclose(q,h)
assert sum(h<.05 for p,h in results)==9
history=list(rows('S7/block_bootstrap.tsv'))
effects={(v['gene'],v['mode']):float(v['delta']) for v in rows('S7/effects.tsv')}
rng=np.random.default_rng(60611429)
sub={r['gene']:r['sub'] for r in placed['SDR114C']}
for m in ['local','same_lineage','broad']:
 blocks={r['block']:sorted(r['members'].split(';')) for r in rows('S7/Ancestral_Block_Registry.tsv') if r['mapping']==m}
 assert sorted(itertools.chain.from_iterable(blocks.values()))==sorted(sub)
 for mode in 'AB':
  for s in ['ALL',*'ABDHR']:
   b=[[effects[g,mode] for g in blocks[k] if s in ['ALL',sub[g]]] for k in sorted(blocks)]
   d=np.array([np.mean(a) for a in b if a]);interval=np.quantile(rng.choice(d,(2000,len(d))).mean(1),[.025,.975])
   r=next(r for r in history if (r['mapping'],r['mode'],r['stratum'])==(m,mode,s))
   assert np.allclose([d.mean(),*interval],[float(r[k]) for k in ('delta','low','high')],atol=1e-10,rtol=0)
candidates={v['gene']:v for v in rows('S9/loci.tsv')}
core={g for g in strict if members[g]['SDR_family']=='SDR368C'}
sets={r['scenario']:set(r['members'].split(',')) for r in rows('S9/Family_Count_Sensitivity.tsv')}
assert sets['strict']==core and sets['assembly_supported']==core|{g for g,v in candidates.items() if v['exact_in_window']=='1'}
assert sets['all_six_upper']==core|set(candidates) and sets['provisional']=={g for g,v in members.items() if v['SDR_family']=='SDR368C'}
runs=list(rows('S9/Transcript_Followup.tsv'))
assert len(runs)==10 and len({r['run'] for r in runs})==8 and sum(int(r['screened']) for r in runs)==2849511
print('PASS',len(catalogue),'files, 32 tests, 36 block summaries, 4 membership sets, 10 file prefixes')
