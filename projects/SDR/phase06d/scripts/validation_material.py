from holdout import *
def B10():
 f=next(x for x in rows(S/'phase03b1/config/hmm_model_policy.tsv') if x['model']=='B10')
 with plan7.HMMFile(f['path']) as m:model=m.read()
 with easel.SequenceFile(str(C/'ja2A.faa'),digital=True) as file:seq=file.read_block()
 return {x.name:x.score for x in next(hmmer.hmmsearch([model],seq,cpus=3)) if x.score>=float(f['sequence_cutoff']) and max(h.score for h in x.domains)>=float(f['domain_cutoff'])}
jag=B10()
refs=[('long',sp,'forward'+sp,'reverse'+sp,i,611000000,612000000,'Chr02') for sp,i in [('Ta',2),('Sc',1),('Tu',0)]]+[('jag','Ta','jagforward','jagreverse',2,628500000,629500000,'2A')]
# 已由局部同源命中定位。只在独立测量的两侧锚之间评价拷贝。
checks=[];anchors=[];members=[];out=[]
for material,sp,F,R,i,l,h,ch in refs:
 meta={x['protein']:x for x in rows(C/(material+'_meta.tsv'))};genes={r['gene']:r for r in meta.values()}
 b10=jag if material=='jag' else {x['protein']:x['seqbits'] for x in rows(P/'data/long_hmm.tsv') if x['passed']=='True'}
 geneset=sorted({meta[p]['gene'] for p in b10 if meta[p]['chrom']==ch and l<int(meta[p]['left'])<h})
 order=sorted([k for k,v in genes.items() if v['chrom']==ch],key=lambda k:(int(genes[k]['left']),int(genes[k]['right']),k))
 order={g:j+1 for j,g in enumerate(order)}
 ta={x['gene']:x for x in rows(C/(sp+'.tsv'))}
 def best(file):
  res=collections.defaultdict(list)
  for y in rows(P/('data/'+file+'.tsv')):
   res[y['qseqid']].append((float(y['bitscore']),y['sseqid'],float(y['pident']),min(int(y['length'])/int(y[m]) for m in ['qlen','slen'])))
  return {g:[x for x in z if x[0]==max(t[0] for t in z)] for g,z in res.items()}
 f=best(F);r=best(R);src=[t.split('|')[1] for t in cl[i]['members'].split(';')]
 left=min(int(ta[g]['left']) for g in src);right=max(int(ta[g]['right']) for g in src)
 lo=min(int(genes[g]['left']) for g in geneset);hi=max(int(genes[g]['right']) for g in geneset)
 pairs=[]
 for g,peaks in f.items():
  if g in core or g in {x['gene_id'] for x in allp} or len({meta[y[1]]['gene'] for y in peaks})>1:continue
  score,p,ident,cov=max(peaks);z=meta[p]
  if p not in r or len(r[p])!=1 or r[p][0][1]!=g or z['chrom']!=ch or cov<.6:continue
  side1=-1 if int(ta[g]['right'])<left else 1 if int(ta[g]['left'])>right else 0
  side2=-1 if int(z['right'])<lo else 1 if int(z['left'])>hi else 0
  if abs(int(z['left'])-lo)>10000000:continue
  pairs.append(dict(material=material,ref=sp,source=g,source_pos=ta[g]['left'],target=z['gene'],protein=p,target_pos=z['left'],target_chr=ch,identity=ident,coverage=cov,side_a=side1,side_b=side2))
 anchors+=pairs
 for g in geneset:
  for p in b10:
   if meta[p]['gene']!=g:continue
   members.append(dict(material=material,ref=sp,**{k:meta[p][k] for k in ['gene','protein','chrom','left','right','strand']},rank=order[g],B10=b10[p],reverse_best=';'.join(y[1] for y in r.get(p,[])) or 'NA'))
 counts=[sum(y['side_a']==d and y['side_b']==d for y in pairs) for d in (-1,1)]
 inv=[sum(y['side_a']==d and y['side_b']==-d for y in pairs) for d in (-1,1)]
 out.append(dict(material=material,assembly='GWHBFXT00000000.1' if material=='long' else 'GCA_903993795.1',reference=sp,chromosome=ch,begin=lo,end=hi,distinct=len(geneset),ranks=[order[k] for k in sorted(geneset,key=order.get)],left_anchors=counts[0],right_anchors=counts[1],inverted=inv,local='SUPPORTED' if len(geneset)>=2 and (min(counts)>0 or min(inv)>0) else 'PARTIAL',global_test='仅B10方向筛查，7/10' if material=='long' else '未执行全基因组同口径检验'))
save('Independent_Material_Validation.tsv',out);save('data/holdout_anchors.tsv',anchors);save('data/holdout_members.tsv',members)
for t in out:print(t)
dna_start=626940000
v=next(fa(C/('ja'+str(dna_start))))[1];pr=fasta(C/'ja2A.faa')
co=collections.defaultdict(list)
for line in gzip.open(C/'jag.gff.gz','rt'):
 if '\tCDS\t' in line:
  a=line.strip().split('\t');pid=re.search('protein_id=([^;]+)',a[8])[1]
  co[pid].append((int(a[3]),int(a[4]),int(a[7]),a[6]))
for m in members:
 if m['material']!='jag':continue
 p=m['protein'];ex=co[p.split('.CDS')[0]];d='';phase=True
 for a,b,q,s in sorted(ex,reverse=m['strand']=='-'):
  phase&=-len(d)%3==q;w=v[a-dna_start:b-dna_start+1];d+=str(Seq(w).reverse_complement()) if s=='-' else w
 u=str(Seq(d).translate())
 checks.append(dict(protein=p,coords=ex,aa=len(pr[p]),start=d[:3],end=d[-3:],phase=phase,N=d.count('N'),internal_stop=u[:-1].count('*'),translation=u.rstrip('*')==pr[p],cds_sha256=hashlib.sha256(d.encode()).hexdigest()))
save('data/Jagger_DNA.tsv',checks)
print([(x['protein'],x['translation'],x['start'],x['end']) for x in checks])

