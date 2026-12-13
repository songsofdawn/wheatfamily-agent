from base import *
from difflib import SequenceMatcher
w=fasta(C/'windows.fa');seq=fasta(P/'data/reconstructed.fna');test={x['gene']:x for x in rows(P/'Independent_ORF_Validation.tsv')}
models=rows(A/'pilot/nt_models.tsv');names={x['new'] for x in models}
def unpack(f):
 z=zipfile.ZipFile(f);return io.TextIOWrapper(z.open(z.namelist()[0]),encoding='utf8')
assert hashlib.file_digest(open(C/'nt.zip','rb'),'md5').hexdigest()=='d4a70859931d6e1b4931e8358209de0d'
nt,pep=[{h:s for h,s in SimpleFastaParser(unpack(f)) if h in names} for f in [C/'nt.zip',F/'nt1.zip']]
gtf=collections.defaultdict(list);lf=collections.defaultdict(set)
for line in unpack(F/'nt2.zip'):
 if '\tCDS\t' not in line:continue
 t=line.strip().split('\t');name=t[8].split('"')[1]
 if name in names:gtf[name].append((int(t[3]),int(t[4]),int(t[7]),t[6],t[0]))
neighbors=rows(P/'data/neighbors.tsv');need={x['neighbor'] for x in neighbors}
for line in unpack(F/'nt0.zip'):
 if '\tgene\t' not in line:continue
 t=line.strip().split('\t');g=t[8].split(';')[0][3:]
 if g in need:lf[g].add((t[0],int(t[3]),int(t[4]),t[6]))
near=[];pair={}
for k,x in pilot.items():
 if x['species']!='Tdic':continue
 sides=[set(),set()]
 for r in neighbors:
  if r['gene']!=k:continue
  g=r['neighbor'];n=int(r['offset'])
  for ch,a,b,d in sorted(lf[g]):
   ok=ch=='chr'+x['chrom'] and any(c==ch and (b<l if n<0 else a>h) for c,l,h,_ in lf[k]) and n!=0
   if ok:sides[int(n>0)].add(g)
   near.append(dict(**r,chrom=ch,new_start=a,new_end=b,strand=d,ordered=ok))
 pair[k]=[len(s) for s in sides]
save('data/lift_neighbors.tsv',near)
out=[]
for r in models:
 k=r['gene'];id=r['new'];x=pilot[k];v=nt[id].upper();p=pep[id];u=trans(v);d=x['strand']
 d=gtf[id][0][3];t=sorted(gtf[id],reverse=d=='-');assert all(y[3:]==(d,t[0][4]) for y in t)
 co=[y[:3] for y in t]
 z=ast.literal_eval(test[k]['coords'] if k in test else x['CDS_coords'])
 y=seq.get(k,cds(k,z,w[k]));shift=co[0][0]-z[0][0]
 same=d==x['strand'] and [(a+shift,b+shift,c) for a,b,c in z]==co
 matcher=SequenceMatcher(None,y,v,autojunk=False);b=matcher.find_longest_match()
 marks=[i for i,c in enumerate(p) if c=='.']
 out.append(dict(gene=k,new=id,chrom=t[0][-1],strand=d,coords=co,phase_ok=parts(co)==co,nt=len(v),expected=sum(b-a+1 for a,b,c in co),aa=len(p),first=v[:3],end=v[-3:],dots=len(marks),dot_codons=','.join(f'{i+1}={v[3*i:3*i+3]}' for i in marks) or 'NA',terminal_stop_trimmed=u.endswith('*') and len(u)==len(p)+1,normalized_translation=u.removesuffix('*').replace('*','.')==p,translation_matches=u.replace('*','.')==p,comparison='candidate' if k in test else 'official',constant_shift=shift if same else 'NA',same_structure=same,exact_CDS=y==v,exact_RC=y==rc(v),longest_run=b.size,run_candidate=b.a,run_new=b.b,cds_hash=digest(v),protein_hash=digest(p)))
save('data/nt_models.tsv',out)
cross=[];aet=[]
for k,x in pilot.items():
 if x['species']=='Tdic':
  a=[r for r in out if r['gene']==k]
  cross.append(dict(gene=k,source='WEW_NT / GWHHHUI00000000.1',material='Zavitan',strand=x['strand'],left=pair[k][0],right=pair[k][1],anchor_unit='相邻六基因内投影顺序一致数',models=len(a),same_structure=','.join(r['new'] for r in a if r['same_structure']) or 'NA',same_CDS=','.join(r['new'] for r in a if r['exact_CDS']) or 'NA',new_coords='data/nt_models.tsv',interval_match='NA',L2='UNRESOLVED',note='投影非独立；未核对新版局部DNA'))
 else:
  f=C/('372' if k.startswith('AET5') else 'chr2_415835000')
  h,s=next(fa(f));start=int(h.split(':')[1].split('-')[0]);z=ast.literal_eval(test[k]['coords'])
  b=min(l for l,r,c in z)-int(x['window_start']);e=max(r for l,r,c in z)-int(x['window_start'])+1
  raw=w[k][b:e];j=s.find(raw)
  assert j>=0 and s.count(raw)==1 and s.count(rc(raw))==0
  flanks=[]
  for idx in [b-100,e]:
   marker=w[k][idx:idx+100];assert s.count(marker)==1 and s.count(rc(marker))==0 and s.find(marker)==j+idx-b
   flanks.append(s.find(marker)+start)
  delta=j+start-b-int(x['window_start']);co=[(l+delta,r+delta,c) for l,r,c in z]
  v=''.join((rc if x['strand']=='-' else str)(s[l-start:r-start+1]) for l,r,c in co)
  assert v==seq[k]
  cross.append(dict(gene=k,source='GCA_002575655.3 '+h.split()[0],material='AL8/78',strand=x['strand'],left=flanks[0],right=flanks[1],anchor_unit='各100 bp局部唯一锚首坐标',models='NA',same_structure='DNA连续一致',same_CDS=True,new_coords=co,interval_match=len(raw),L2='SUPPORTED',note='含内含子及两侧各100 bp同序；非独立转录验证'))
  aet.append(dict(gene=k,file=f.name,header=h,offset=delta,span=len(raw),span_sha256=digest(raw),left_sha256=digest(s[j-100:j]),right_sha256=digest(s[j+len(raw):j+len(raw)+100]),cds_sha256=digest(v)))
save('Assembly_Crosswalk.tsv',cross);save('data/AL8_v6.tsv',aet)
print(len(out),len(names),len({x.split('.')[0] for x in names}),collections.Counter((x['translation_matches'],x['phase_ok'],x['exact_CDS']) for x in out))
for r in out:
 if r['gene'] in test:print(*[r[i] for i in 'gene new nt aa first end dots translation_matches constant_shift longest_run run_candidate run_new'.split()])


