from base import *
from Bio import Phylo
from io import StringIO
import copy
T=P/'trees'
tips={x['tip']:x for x in rows(T/'tips.tsv') if x['focal']=='True'}
ext={x['tip']:x for x in rows(T/'extended_tips.tsv')}
maps={k:(v['sp']+v['sub']) for k,v in tips.items()}
a='(TuA,(TaA,(TdA,TdicA)))';b='(TaB,(TdB,TdicB))';d='(AetD,TaD)'
sptexts=[f'(HvH,(ScR,({b},({a},{d}))));',f'(HvH,(ScR,({d},({a},{b}))));']
(T/'subgenomes.nwk').write_text('\n'.join(sptexts)+'\n')
def leaves(c):return frozenset(x.name for x in c.get_terminals())
def canonical(s,U):
 return min([s,U-s],key=lambda t:(len(t),sorted(t)))
def splits(tree):
 u=leaves(tree.root)
 return {canonical(leaves(n),u):int(n.confidence or 0) for n in tree.get_nonterminals() if n!=tree.root}
reg=[];nodes=[];comparisons=[];windows=[];qc=[]
trees={n:Phylo.read(T/(n+'.treefile'),'newick') for n in ['main','codon','iso','win0','win1','win2','extended']}
for name,t in trees.items():
 f=T/('codon.fa' if name=='codon' else name+'.faa')
 seq=fasta(f);columns=list(zip(*seq.values()));s=splits(t);assert set(seq)==leaves(t.root)
 qc.append(dict(name=name,n=len(seq),length=len(columns),gap_fraction=sum(v.count('-') for v in seq.values())/len(seq)/len(columns),informative=sum(sum(x>=2 for x in collections.Counter(a for a in col if a not in '-X').values())>=2 for col in columns),model=re.search('Best-fit model according to BIC: (.+)',(T/(name+'.iqtree')).read_text())[1],UFBoot=0 if name.startswith('win') else 1000,ge95=sum(v>=95 for v in s.values())))
 for leaf in ['T048','T073','T074']+[x for x in ext if x.startswith('E') and name=='extended']:
  near=min((c for c in s if leaf in c),key=len,default=None)
  windows.append(dict(tree=name,tip=leaf,group=','.join(sorted(near)) if near else 'NA',support=s[near] if near and not name.startswith('win') else 'NA'))
for name in ['main','codon']:
 t=trees[name];sup=splits(t);u=leaves(t.root)
 for root in [k for k in tips if tips[k]['sp'] in ['Hv','Sc']]:
  tree=copy.deepcopy(t);tree.root_with_outgroup(root)
  for node in tree.get_nonterminals(order='postorder'):
   if node==tree.root:continue
   pair=canonical(leaves(node),u);node.confidence=sup.get(pair,0)
   if node.confidence<95:tree.collapse(node)
  if root in ['T009','T017']:Phylo.write(tree,T/f'{name}_{root}_collapsed.nwk','newick')
  for j,txt in enumerate(sptexts):
   speciesTree=Phylo.read(StringIO(txt),'newick');events=collections.Counter()
   def lca(S):
    lab=sorted({maps[x] for x in S});return speciesTree.common_ancestor(lab)
   for node in tree.get_nonterminals():
    group=leaves(node);g=lca(group);children=[lca(leaves(ch)) for ch in node.clades]
    ev='ROOT' if node==tree.root else 'UNRESOLVED' if len(children)!=2 else 'D_candidate' if g in children else 'S_compatible'
    events[ev]+=1
    if root in ['T009','T017']:
     nodes.append(dict(tree=name,root=root,topology=j+1,subtree=','.join(sorted(group)),LCA=','.join(sorted(leaves(g))),event=ev,UF=node.confidence or 'NA',arity=len(children)))
   reg.append(dict(tree=name,root=root,root_gene=tips[root]['gene'],root_material=tips[root]['sp'],topology=j+1,duplication_nodes=events['D_candidate'],speciation_nodes=events['S_compatible'],unresolved=events['UNRESOLVED'],criterion='LCA相等仅候选，折叠<95，根节点不计'))
main=splits(trees['main']);cod=splits(trees['codon']);universe=frozenset(tips);iso=splits(trees['iso']);ex=splits(trees['extended'])
def reduced(s):
 y=collections.defaultdict(int)
 for z,n in s.items():
  k=canonical(z&universe,universe);y[k]=max(y[k],n)
 return y
alt=reduced(iso);exp=reduced(ex)
for group,v in main.items():
 comparisons.append(dict(group=','.join(sorted(group)),n=len(group),lineages=','.join(sorted({tips[k]['sub'] for k in group})),main=v,codon=cod.get(group,0),iso=alt[group],extended=exp[group],all95=min(v,cod.get(group,0),alt[group],exp[group])>=95,windows=sum(group in splits(trees['win'+str(i)]) for i in range(3))))
save('Gene_Tree_Reconciliation.tsv',reg);save('data/nodes.tsv',nodes);save('data/split_audit.tsv',comparisons);save('data/windows.tsv',windows);save('trees/QC.tsv',qc)
print('协调',len(reg),'稳定分裂',sum(v['all95'] for v in comparisons))
for r in comparisons:
 if r['all95'] and (len(r['lineages'])>1 or any(x in r['group'] for x in ['T048','T073','T074'])):print(r['group'][:88],r['lineages'],r['windows'])
for x in ['main','codon']:
 print(x,[(k,min(r[k] for r in reg if r['tree']==x),max(r[k] for r in reg if r['tree']==x)) for k in ['duplication_nodes','speciation_nodes','unresolved']])


