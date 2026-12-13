from base import *
from Bio import Phylo
tips={x['tip']:x for x in rows(P/'trees/extended_tips.tsv')}
sp={x['gene']:x for x in rows(P/'Cluster_Locus_Registry.tsv')}
links=[x for x in rows(P/'Cluster_Microsynteny.tsv') if x['accepted']=='True']
T={n:Phylo.read(P/f'trees/{n}.treefile','newick') for n in ['extended','iso']}
blocks=rows(P/'data/split_audit.tsv')
data=[];audit=[]
for label,tip in [('I','T073'),('II','T074')]:
 row=min((r for r in blocks if r['all95']=='True' and tip in r['group'].split(',') and set(r['lineages'].split(','))>={'A','R','H'}),key=lambda r:int(r['n']))
 group=set(row['group'].split(','))
 for k in sorted(group):
  g=tips[k]['gene'];x=sp.get(g,core[g]);sub=x.get('sub',den[core[g]['species_id'],core[g]['chromosome']]['subgenome'])
  rel=[y for y in links if {g,tips[tip]['gene']}=={y['a'],y['b']}]
  data.append(dict(copy=label,tip=k,gene=g,cluster=x.get('cluster','-'),material=tips[k]['sp'],chrom=tips[k]['chrom'],sub=sub,left=core[g]['start'],orientation=rel[0]['orientation'] if rel else 'self' if tip==k else 'unresolved',support=row['main'],codon=row['codon'],iso=row['iso'],extended=row['extended']))
 for name,t in T.items():
  full={x.name for x in t.get_terminals()};u={k for k in tips if k.startswith('T')}
  for n in t.get_nonterminals():
   a={x.name for x in n.get_terminals()}
   for side in [a,full-a]:
    if side&u==group:
     audit.append(dict(copy=label,tree=name,support=n.confidence,extra=','.join(sorted(side-u)),contradictory_isoforms=','.join(sorted(k for k in side-u if 'x' in k and k.split('x')[0] not in group)),absent_isoforms=','.join(sorted(k for k in full-side if 'x' in k and k.split('x')[0] in group))))
save('data/copy_order.tsv',data);save('data/projected_clades.tsv',audit)
pairs=[]
for x,y in itertools.combinations(data,2):
 if x['copy']==y['copy'] or x['material']!=y['material'] or x['chrom']!=y['chrom']:continue
 pairs.append(dict(material=x['material'],chrom=x['chrom'],I=x['gene'],II=y['gene'],left1=x['left'],left2=y['left'],orientation=x['orientation'],same_cluster=x['cluster']==y['cluster']!='-',concordant=(x['orientation']==y['orientation'] and ((int(x['left'])<int(y['left']) and x['orientation'] in ['self','parallel']) or (int(x['left'])>int(y['left']) and x['orientation']=='inverted')))))
save('data/order_pairs.tsv',pairs)
# 窗口诊断。对Tu前两座的同源竞争比较非缺口位点与分歧模式。
out=[]
for i in range(3):
 al=fasta(P/f'trees/win{i}.faa')
 for query in ['T073','T074','T048','T049']:
  for v in ['T073','T074','T048','T049','T031','T032']:
   if query==v:continue
   aligned=[(a,b) for a,b in zip(al[query],al[v]) if '-' not in [a,b]]
   out.append(dict(window=i+1,query=query,partner=v,n=len(aligned),mismatches=sum(a!=b for a,b in aligned)))
save('data/window_distance.tsv',out)

