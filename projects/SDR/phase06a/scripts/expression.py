from common import *
run=[]
for f,pr in [('5314','PRJEB5314b'),('780107','PRJNA780107'),('892720','PRJNA892720b')]:
 ena={x['run_accession']:x for x in rows(C/(pr+'.tsv'))}
 for x in csv.DictReader(open(C/('sra'+f))):
  e=ena.get(x['Run'],{})
  run.append(dict(project=pr.rstrip('b'),**{k:x[k] for k in ['Run','SampleName','LibraryStrategy','LibraryLayout','spots','bases','avgLength','Platform','Model']},ftp=e.get('fastq_ftp','NA'),ena_bases=e.get('base_count','NA')))
save('resources/read_runs.tsv',run)
Q={k:v for k,v in fa(C/'Ta.cds') if k in focus or k=='TraesCS7D03G0194700'}
print([(k,len(v)) for k,v in Q.items()])
from Bio import Align
a=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
out=[]
for i,j in itertools.combinations(Q,2):
 al=a.align(Q[i],Q[j])[0];out.append(dict(gene1=i,gene2=j,identical=al.counts().identities,cols=al.length,identity=al.counts().identities/al.length))
save('pilot/cds_identity.tsv',out)
# 长度至少101的任一命中必含一个步长64、长20的完整种子
seed=set();lookup=collections.defaultdict(set)
for k,v in Q.items():
 for u in [v,str(Seq(v).reverse_complement())]:
  seed.update(u[i:i+20] for i in range(len(u)-19))
  for n in [101,150]:
   for i in range(len(u)-n+1):lookup[u[i:i+n]]
total=0
for h,v in fa(dna('Ta','cdna')):
 total+=1; v=v.upper()
 if not any(v[i:i+20] in seed for i in range(0,len(v)-19,64)):continue
 gene=re.search(r'\bgene:(\S+)',h)[1]
 for n in [101,150]:
  for i in range(len(v)-n+1):
   if (w:=v[i:i+n]) in lookup:lookup[w].add(gene)
out=[];windows=[]
for k,v in Q.items():
 for n in [101,150]:
  cnt=collections.Counter()
  for i in range(len(v)-n+1):
   w=v[i:i+n];g=lookup[w]|lookup[str(Seq(w).reverse_complement())]
   label='not_self' if k not in g else 'unique' if len(g)==1 else 'shared'
   cnt[label]+=1;windows.append(dict(gene=k,n=n,start1=i+1,result=label,matches=';'.join(sorted(g)) or 'NA'))
  out.append(dict(gene=k,cds=core[k]['evidence_cds_id'],n=n,transcripts=total,windows=sum(cnt.values()),unique=cnt['unique'],shared=cnt['shared'],missing=cnt['not_self']))
save('pilot/window_detail.tsv',windows);save('pilot/mappability.tsv',out)
