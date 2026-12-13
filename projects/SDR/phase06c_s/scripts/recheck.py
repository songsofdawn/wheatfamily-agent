import sys,time
sys.path.insert(0,'projects/SDR/phase06d/scripts')
from base import *
import base,zipfile,io
base.P=Z;locked(Z);tic=time.process_time()
files={r['key']:r['checksum'] for r in json.loads((Z/'cache/zen').read_bytes())['files']}
def stream(f):
 archive=zipfile.ZipFile(f);name=archive.namelist()[0]
 assert 'md5:'+hashlib.file_digest(open(f,'rb'),'md5').hexdigest()==files[name+'.zip']
 return io.TextIOWrapper(archive.open(name),encoding='utf8')
src=[A/'cache'/('nt'+str(i)+'.zip') for i in range(3)]+[V/'cache/nt.zip']
save('Assembly_File_Consistency.tsv',[dict(file=f.as_posix(),source='Zenodo 19882165',sha256=sha(f),status='MD5匹配',role=role) for f,role in zip(src,['Liftoff','发布蛋白','GTF','发布CDS'])]+[dict(file=f.as_posix(),source='作者公开流程',sha256=sha(f),status='可读',role='流程模板，未确认实际导出命令') for f in [V/'cache/workflow',Z/'cache/code']]+[dict(file=x,source='GWHHHUI00000000.1 / PRJCA051525',sha256='NA',status='BLOCKED',role='未获得对应版本，访问回执见logs') for x in ['DNA','FASTA index']])
pos={r['gene']:r for r in rows(A/'Annotation_Recovery_Pilot.tsv') if r['species']=='Tdic'}
lift=collections.defaultdict(list)
for line in stream(src[0]):
 if '\tgene\t' not in line:continue
 a=line.strip().split('\t');gene=re.search(r'(?:^|;)ID=([^;]+)',a[8])[1]
 if gene in pos:lift[gene].append((a[0],int(a[3]),int(a[4]),a[6]))
ranges=collections.defaultdict(list)
for k,v in lift.items():
 for c,l,h,s in set(v):ranges[c,s].append((l,h,k))
links={};coords=collections.defaultdict(list)
for line in stream(src[2]):
 a=line.strip().split('\t')
 if len(a)<9 or a[2] not in ['transcript','CDS']:continue
 t=a[8].split('"')[1];l,h=int(a[3]),int(a[4])
 if a[2]=='transcript':
  for b,e,k in ranges[a[0],a[6]]:
   if h>=b and l<=e:links[t]=(k,a[6])
 elif t in links:coords[t].append((l,h,int(a[7])))
def subset(f):return {h:v for h,v in SimpleFastaParser(stream(f)) if h in links}
pep= subset(src[1]);nt=subset(src[3]);w=fasta(A/'cache/windows.fa')
out=[];seg=[];trans=[];old=fasta(V/'data/reconstructed.fna')
for k,x in sorted(pos.items()):
 sp=x['strand'];ch=x['chrom'];index=2*int(ch[0])-int(ch[1]=='A')
 b=min(l for c,l,h,s in lift[k]);e=max(h for c,l,h,s in lift[k]);ds=b-int(x['window_start'])-5000;de=e-int(x['window_end'])+5000
 hist=collections.Counter();unique=set();marks=0;lengths=[];n=0
 for t,(kk,d) in sorted(links.items()):
  if k!=kk:continue
  lengths.append(len(nt[t]));v=nt[t];p=pep[t];aa=str(Seq(v).translate())
  assert aa.removesuffix('*').replace('*','.')==p
  assert all(v[3*j:3*j+3] in ['TGA','TAG','TAA'] for j,y in enumerate(p) if y=='.')
  marks+=p.count('.');i=0;phase=True
  for a,z,ph in sorted(coords[t],reverse=d=='-'):
   phase&=ph==-i%3;part=v[i:i+z-a+1];i+=len(part)
   if d=='-':part=str(Seq(part).reverse_complement())
   n+=1;j=w[k].find(part);single=j>=0 and w[k].find(part,j+1)==-1
   delta=ds-a+int(x['window_start'])+j if single else 'NA'
   if single:hist[delta]+=1;unique.add((a,z,delta))
   seg.append(dict(gene=k,model=t,begin=a,end=z,strand=d,phase=ph,old_start=int(x['window_start'])+j if single else 'NA',single=single,offset=delta,expected=22*index))
  assert i==len(v) and phase
  trans.append(dict(gene=k,model=t,strand=d,phase=phase,nt=i,start=v[:3],stop=v[-3:],internal_stop=aa[:-1].count('*'),dots=p.count('.'),translated_matches=True,same_old_candidate=v==old[k] if k in old else 'NA',matched_new_DNA='BLOCKED',method='独立翻译和旧窗精确匹配，未重提新版DNA'))
 counts=collections.Counter(delta for a,z,delta in unique)
 def assess(h):
  if not h:return 'NA'
  modes=[u for u,v in h.items() if v==max(h.values())]
  return str(modes==[22*index])
 out.append(dict(gene=k,chrom=ch,index=index,old_strand=sp,lift_strand=lift[k][0][3],left_delta=ds,right_delta=de,same_direction_equal=sp==lift[k][0][3] and ds==de,models=len(lengths),segments=n,unique_hits=sum(hist.values()),dots=marks,offsets=dict(hist),expected=index*22,pass_mode=assess(hist),dedup_segments=len(unique),dedup_mode=assess(counts),right_end_mode=assess({v+de-ds:n for v,n in hist.items()})))
save('Offset_Pattern_Recheck.tsv',out);save('Independent_CDS_Extraction.tsv',trans);save('data/segments.tsv',seg)
save('Independent_Control_Results.tsv',[dict(chrom=c,strand=d,structure=s,status='BLOCKED',reason='版本匹配DNA缺失，未启动对照提取，非阴性') for c in ['1A','2B','5A','7B'] for d in '+-' for s in ['单段','多段']])
print('总计',len(out),len(links),len(seg),sum(t['single'] for t in seg),sum(x['dots'] for x in out),sum(x['same_direction_equal'] for x in out),time.process_time()-tic)
for col in ['pass_mode','dedup_mode','right_end_mode']:print(col,collections.Counter(x[col] for x in out))

