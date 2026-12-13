from common import *
import random,statistics
rng=random.Random(606114);N=999
e=rows(D/'edge_interpretation.tsv');local=[x for x in e if x['revised_class']=='local']
edges=[x for x in local if x['family']=='SDR114C']
groups=collections.defaultdict(list)
for x in edges:groups[x['local_cluster']].append(x)
def loci(g):return {x[k] for x in g for k in ('gene_a','gene_b')}
ranked=sorted(groups,key=lambda k:(-len(groups[k]),k))
save('audits/clusters.tsv',[dict(cluster=k,edges=len(groups[k]),n=len(loci(groups[k])),members=';'.join(sorted(loci(groups[k])))) for k in ranked])
assert (len(e),len(local),len(edges),len(loci(edges)),len(groups),sum(len(groups[k]) for k in ranked[:3]))==(125,123,79,55,17,35)
den=rows(S/'phase05b/expansion/chromosome_denominators.tsv')
obs=[];results=[];sims=[];pairs=set()
def near(idx):
 return [(a,b) for a,b in itertools.combinations(sorted(idx),2) if b-a<=10]
for s in ['Ta','Td','Tdic','Tu','Aet','Hv','Sc']:
 d={x['group_id']:int(x['coding_loci']) for x in den if x['species_id']==s and x['group_type']=='chromosome'}
 pos={c:[] for c in d}
 with gzip.open(dna(s,'gff3'),'rt') as f:
  for l in f:
   if '\tgene\t' in l and 'biotype=protein_coding' in l:
    t=l.split('\t')
    if t[0] in d:pos[t[0]].append((int(t[3]),int(t[4]),re.search('gene_id=([^;\n]+)',l)[1]))
 assert all(len(v)==d[c] for c,v in pos.items())
 lookup={g:(c,i) for c,v in pos.items() for i,(_,_,g) in enumerate(sorted(v),1)}
 genes={x['gene_id'] for x in strict if x['species_id']==s and x['SDR_family']=='SDR114C'}
 at={c:{} for c in d}
 for g in sorted(genes):
  c,i=lookup.get(g,('NA',0));obs.append(dict(ref=s,gene=g,chrom=c,rank=i,included=bool(i)))
  if i:at[c][i]=s+'|'+g
 ps={tuple(sorted((v[a],v[b]))) for v in at.values() for a,b in near(v)}
 pairs|=ps
 n=sum(map(len,at.values()));m=sum(d.values());n2=sum(v for c,v in d.items() if c[0]=='2')
 for mode in 'AB':
  value=sum(len(v) for c,v in at.items() if c[0]=='2') if mode=='A' else len(ps)
  null=[]
  for j in range(N):
   z=sum(i<n2 for i in rng.sample(range(m),n)) if mode=='A' else sum(len(near(rng.sample(range(d[c]),len(v)))) for c,v in at.items() if len(v)>1)
   null.append(z);sims.append(dict(ref=s,model=mode,rep=j+1,stat=z))
  mu=statistics.mean(null);results.append(dict(ref=s,model=mode,coding=m,coding2=n2,n=n,obs=value,mean=mu,delta=value-mu,lo=sorted(null)[24],hi=sorted(null)[974],p_plus1=(1+sum(z>=value for z in null))/(N+1)))
save('pilot/ranks.tsv',obs);save('pilot/null.tsv',results);save('pilot/draws.tsv',sims)
hist={tuple(sorted((x['gene_a'],x['gene_b']))) for x in edges}
save('audits/local_recheck.tsv',[dict(first=a,second=b,rank10=(a,b) in pairs,historical=(a,b) in hist) for a,b in sorted(hist|pairs)])
print('秩配对及双方差集',len(pairs),len(hist-pairs),len(pairs-hist))
big=loci(groups[ranked[0]]);sy=rows(S/'phase04d/01_methods/replayed/seven_species_collinearity.tsv')
save('pilot/cluster_anchors.tsv',[x for x in sy if {x['gene_a'],x['gene_b']}&big and x['bilateral_support']=='True' and x['species_a']!=x['species_b']])
