from base import *
from opportunity import gaps,overlap
import numpy as np
key=lambda a:a.split('|')[-1]
D={x['gene']:x for sp in species for x in rows(C/(sp+'.tsv'))}
obs={k for k,x in D.items() if x['strict']==families[0]}
exclude={x['gene_id'] for x in allp}
def comp(links):
 sets={k:{k} for k in obs}
 for a,b in links:
  if sets[a] is not sets[b]:
   group=sets[a]|sets[b]
   for t in group:sets[t]=group
 return {k:min(v) for k,v in sets.items()}
within=[];cluster={};loc=[];junction=[];mapping=[];links=[];borders={}
for i,r in enumerate(cl,1):
 name='C%02d'%i
 genes=sorted(map(key,r['members'].split(';')),key=lambda k:int(D[k]['rank']))
 for k in genes:cluster[k]=name
 borders[name]=[int(D[g]['rank']) for g in (genes[0],genes[-1])]
 within.extend(zip(genes,genes[1:]))
for sp in species:
 g=gaps(sp)
 for k in sorted(cluster):
  x=D[k]
  if x['sp']!=sp:continue
  ns=[v for v in cluster if cluster[v]==cluster[k] and int(D[v]['rank'])>int(x['rank'])]
  loc.append(dict(cluster=cluster[k],gene=k,sp=sp,chr=x['chr'],sub=x['sub'],rank=x['rank'],left=x['left'],right=x['right'],strand=x['strand'],N=x['N'],protein=st[k]['evidence_protein_id'],cds=st[k]['evidence_cds_id'],order=int(x['rank'])-borders[cluster[k]][0]))
  if ns:
   r=D[min(ns,key=lambda v:int(D[v]['rank']))];a=int(x['right'])+1;b=int(r['left'])-1
   junction.append(dict(cluster=cluster[k],first=k,second=r['gene'],chr=x['chr'],intergenic_bp=b-a+1,intervening=int(r['rank'])-int(x['rank'])-1,N=overlap(g[x['chr']],a,b),status='坐标检查，未验证跨接长读段'))
save('Cluster_Locus_Registry.tsv',loc);save('data/junctions.tsv',junction)
for x in rows(M/'seven_species_collinearity.tsv'):
 a,b=map(key,[x['gene_a'],x['gene_b']])
 if not {a,b}<=obs or x['bilateral_support']!='True':continue
 u,v=D[a],D[b];ca=cluster.get(a,'-');cb=cluster.get(b,'-')
 flank=collections.defaultdict(set);edge=collections.defaultdict(set)
 for token in (x['left_anchors']+';'+x['right_anchors']).split(';'):
  if '=' not in token:continue
  l,r=map(key,token.split('='))
  if l in exclude or r in exclude or l not in D or r not in D:continue
  if D[l]['sp']!=u['sp'] or D[r]['sp']!=v['sp'] or D[l]['chr']!=u['chr'] or D[r]['chr']!=v['chr']:continue
  i,j=int(D[l]['rank']),int(D[r]['rank']);p,z=int(u['rank']),int(v['rank'])
  orient=1 if x['orientation']=='parallel' else -1
  if (i-p)*(j-z)*orient<=0:continue
  side='L' if i<p else 'R';flank[side].add((l,r))
  if (i<min(borders.get(ca,[p])) or i>max(borders.get(ca,[p]))) and (j<min(borders.get(cb,[z])) or j>max(borders.get(cb,[z]))):edge[side].add((l,r))
 def anchors(side):
  pairs=edge[side]
  return ';'.join(l+'='+r for l,r in sorted(pairs) if sum(ll==l or rr==r for ll,rr in pairs)==1)
 L,R=anchors('L'),anchors('R')
 passed=bool(L and R and u['group']==v['group'] and (u['sp'],u['sub'])!=(v['sp'],v['sub']))
 if passed:links.append((a,b))
 mapping.append(dict(a=a,b=b,cluster_a=ca,cluster_b=cb,orientation=x['orientation'],reported_L=x['left_count'],reported_R=x['right_count'],non_SDR_L=len(flank['L']),non_SDR_R=len(flank['R']),outer_L=L or '-',outer_R=R or '-',accepted=passed,bits=x['protein_bits'],identity=x['protein_identity'],coverage=x['protein_bidirectional_coverage']))
deg=collections.Counter()
for a,b in links:
 for u,v in [(a,b),(b,a)]:deg[u,D[v]['sp'],D[v]['sub']]+=1
for x in mapping:
 for a,b in [('a','b'),('b','a')]:
  v=D[x[b]];x['partners_'+a]=deg[x[a],v['sp'],v['sub']]
save('Cluster_Microsynteny.tsv',mapping)
scenes={'local':within,'same_lineage':within+[(a,b) for a,b in links if D[a]['sub']==D[b]['sub']],'broad':within+links}
ef={(x['gene'],x['mode']):x for x in rows(P/'data/effects.tsv')}
reg=[];summary=[];rng=np.random.default_rng(cfg['seed']);groups={}
for nm,connections in scenes.items():
 blocks=comp(connections);groups[nm]=blocks
 for rep in sorted(set(blocks.values())):
  sub=sorted(x for x in obs if blocks[x]==rep)
  reg.append(dict(mapping=nm,block=rep,n=len(sub),members=';'.join(sub),clusters=','.join(sorted({cluster[x] for x in sub if x in cluster})) or '-',lineages=','.join(sorted({D[x]['sub'] for x in sub})),materials=','.join(sorted({D[x]['sp'] for x in sub})),groups=','.join(sorted({D[x]['group'] for x in sub}))))
 for mode in 'AB':
  for lineage in ['ALL']+list('ABDHR'):
   take=[x for x in obs if lineage=='ALL' or D[x]['sub']==lineage]
   val=np.array([[np.mean([float(ef[x,mode][k]) for x in take if blocks[x]==b]) for k in ['obs','mean','delta']] for b in sorted({blocks[x] for x in take})])
   sim=val[rng.integers(len(val),size=(cfg['boot'],len(val))),2].mean(1)
   summary.append(dict(mapping=nm,mode=mode,stratum=lineage,n=len(take),blocks=len(val),observed=val[:,0].mean(),expected=val[:,1].mean(),delta=val[:,2].mean(),low=np.quantile(sim,.025),high=np.quantile(sim,.975),iterations=len(sim)))
save('Ancestral_Block_Registry.tsv',reg);save('data/block_bootstrap.tsv',summary)
save('Opportunity_Set.tsv',(dict(**x,local=groups['local'].get(k,'NA'),lineage_block=groups['same_lineage'].get(k,'NA'),broad_block=groups['broad'].get(k,'NA')) for k,x in D.items()))
save('data/unplaced.tsv',[dict(gene=k,sp=x['species_id'],chrom=x['chromosome'],family=x['SDR_family'],strict=k in st) for k,x in core.items() if k not in D])
print('双翼',len(links),'接头',len(junction),sum(x['N']>0 for x in junction))
for r in summary:
 if r['stratum']=='ALL':print(r['mapping'],r['mode'],r['blocks'],*[round(r[k],4) for k in ('observed','expected','delta','low','high')])

