from pathlib import Path
import sys,zlib,time
sys.path.insert(0,'projects/SDR/phase06d/scripts')
from base import *
sys.path.insert(0,str(V/'cache/packages'))
import ahocorasick
import base
base.P=Z;locked(Z);tic=time.process_time()
y=fasta(V/'data/reconstructed.fna')['TRIDC2BG049700'];comp=fasta(V/'data/reconstructed.fna')['TRIDC2AG047110']
ac=ahocorasick.Automaton()
for j in range(len(y)-20):
 for d,t in [('+',y[j:j+21]),('-',str(Seq(y[j:j+21]).reverse_complement()))]:
  ac.add_word(t,ac.get(t,[])+[(j,d)])
ac.make_automaton()
# 复核长度>=60、Q20连续覆盖和最多一个错配的近似支持
cand=[];runs=[]
for r in rows(V/'data/samples.tsv'):
 if r['species']!='Tdic' or int(r['actual_reads'])==0:continue
 k=r['run_accession'];end=r['sampled'];f=V/'cache'/(k+('.gz' if end=='R1' else '.mate'));extra=V/'cache'/(k+'.cont')
 packed=f.read_bytes()+(extra.read_bytes() if end=='R1' and extra.exists() else b'')
 b=zlib.decompressobj(31).decompress(packed).split(b'\n')[:-1]
 assert len(b)//4==int(r['actual_reads'])
 runs.append((k,end,len(b)//4))
 for i in range(0,len(b)-3,4):
  s=b[i+1].decode();q=b[i+3]
  sites={(j-(a-20 if d=='+' else 149-a),d) for a,keys in ac.iter(s) for j,d in keys}
  for p,d in sites:
   u,Q=(s,q) if d=='+' else (str(Seq(s).reverse_complement()),q[::-1])
   left=max(0,-p);right=min(150,len(y)-p)
   best=(0,0,0,0)
   for match in re.finditer('1{60,}',''.join('1' if a>=53 else '0' for a in Q[left:right])):
    l=left+match.start();e=left+match.end();bad=[a for a in range(l,e) if u[a]!=y[p+a]]
    borders=[l-1]+bad+[e]
    for z in range(len(borders)-1):
     start=borders[z]+1;stop=borders[min(z+2,len(borders)-1)]
     best=max(best,(stop-start,start,stop,sum(start<=a<stop for a in bad)))
   length,l,e,mis=best
   if length<60:continue
   v=u[l:e];a=p+l;bend=p+e;da=sum(i!=j for i,j in zip(v,comp[a:bend]))
   cand.append(dict(run=k,end=end,read=b[i].decode().split()[0],p=p,orientation=d,left0=a,right0=bend,length=length,mismatch=mis,homoeolog_mismatch=da,first83=max(0,min(83,bend)-a),added=max(0,min(282,bend)-a),J1=a<=346 and bend>=370,J2=a<=506 and bend>=530,probe=v))
# 检查任一候选窗口的两个半段，必能检出至多1个错配的全长竞争者
index=ahocorasick.Automaton()
for i,r in enumerate(cand):
 v=r['probe'];r['rivals']=set()
 for seq in (v,str(Seq(v).reverse_complement())):
  for j,t in [(0,seq[:len(seq)//2]),(len(seq)//2,seq[len(seq)//2:])]:
   index.add_word(t,index.get(t,[])+[(i,j+len(t),seq)])
index.make_automaton()
def search(g,v):
 for e,keys in index.iter(v):
  for i,offset,seq in keys:
   b=e+1-offset
   if b>=0 and b+len(seq)<=len(v) and sum(a!=t for a,t in zip(seq,v[b:b+len(seq)]))<=1:cand[i]['rivals'].add(g)
for h,v in fa(dna('Tdic','cdna')):
 g=h.split('gene:')[1].split()[0]
 if g!='TRIDC2BG049700':search(g,v)
for g,v in fasta(V/'data/reconstructed.fna').items():
 if g.startswith('TRIDC') and g!='TRIDC2BG049700':search(g,v)
for r in cand:
 r.pop('probe');r['specific']=not r['rivals'];r['rivals']=','.join(sorted(r['rivals'])) or '-'
save('data/RNA_segments.tsv',cand)
out=[]
for k,end,n in runs:
 a=[x for x in cand if x['run']==k and x['end']==end];u=[x for x in a if x['specific']]
 out.append(dict(run=k,end=end,screened=n,plausible=len(a),specific=len({x['read'] for x in u}),first83=sum(x['first83']>0 for x in u),added_reads=sum(x['added']>0 for x in u),J1=sorted({x['p'] for x in u if x['J1']}),J2=sorted({x['p'] for x in u if x['J2']}),both=sum(x['J1'] and x['J2'] for x in u),full_length='UNRESOLVED'))
save('Transcript_Followup.tsv',out)
print(len(cand),sum(x['specific'] for x in cand),time.process_time()-tic)

