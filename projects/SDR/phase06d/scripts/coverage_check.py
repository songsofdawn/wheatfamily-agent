from base import *
from Bio import Phylo
t=Phylo.read(P/'trees/coverage.treefile','newick')
ids={x.name for x in t.get_terminals()};data=[]
for group in ['I','II']:
 target={x['tip'] for x in rows(P/'data/copy_order.tsv') if x['copy']==group}
 support=0
 for v in t.get_nonterminals():
  a={x.name for x in v.get_terminals()}
  if a==target or ids-a==target:support=v.confidence
 data.append(dict(group=group,n=len(ids),n_target=len(target),support=support))
print(data)
save('data/coverage_check.tsv',data)

