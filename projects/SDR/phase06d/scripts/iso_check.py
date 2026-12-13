from trees import *
from Bio import Align
tips=rows(out/'tips.tsv');al=fasta(out/'iso.faa');cd=fasta(out/'cds.fa');raw=fasta(out/'all.faa')
res=[];chosen={};qual=[]
for i in range(1,79):
 t='T%03d'%i
 candidates=[k for k in al if k.split('x')[0]==t]
 key=max(candidates,key=lambda k:(len(al[k].replace('-','')),k==t))
 include=al[key].count('-')<=.2*len(al[key])
 qual.append(dict(tip=t,chosen=key,occupied=len(al[key].replace('-','')),reference=len(al[t].replace('-','')),keep=include))
 if include:chosen[t]=al[key]
save('trees/iso_QC.tsv',qual);put(out/'coverage.faa',chosen)
for a in ['T073','T074','T074x1','T031','T031x1','T032','T032x1','T032x2']:
 for b in ['T048','T049']:
  x,y=al[a],al[b];idx=[i for i in range(len(x)) if x[i]!='-' and y[i]!='-'];diff=[i+1 for i in idx if x[i]!=y[i]]
  res.append(dict(query=a,partner=b,raw_identical=raw[a]==raw[b],aa1=len(raw[a]),aa2=len(raw[b]),aligned=len(idx),differences=diff,coding_mismatches=sum(x!=y for x,y in zip(cd[a],cd[b])) if len(cd[a])==len(cd[b]) else 'NA'))
save('data/iso_pairs.tsv',res)
run('coverage')
