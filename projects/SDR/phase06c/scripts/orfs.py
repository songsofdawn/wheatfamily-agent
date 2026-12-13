from base import *
w=fasta(C/'windows.fa'); refs=fasta(F/'Ta.faa')
test=[];seq={}
for k in list(main)+extra:
 t=pilot[k];ref=refs[t['Ta']]
 raw=[x for x in rows(P/('data/main.tsv' if k in main else 'data/extra.tsv')) if x['gene']==k]
 best,alt=sorted(raw,key=lambda x:-int(x['score']))
 d=best['strand'];assert d==t['strand']
 v=w[k] if d=='+' else rc(w[k]);l,h=int(t['window_start']),int(t['window_end'])
 b,e=int(best['s0']),int(best['s1'])
 # 局部端点允许末端错配。双向只补到首个同框起止，不跨终止或 N。
 starts=[]
 for j in range(b,max(-1,b-303),-3):
  if set(v[j:j+3])-set('ACGT') or trans(v[j:j+3])=='*':break
  if v[j:j+3]=='ATG':starts.append(j)
 start=starts[0] if starts else b
 stop=e
 for j in range(e,min(len(v)-2,e+303),3):
  if set(v[j:j+3])-set('ACGT'):break
  if trans(v[j:j+3])=='*':stop=j+3;break
 gaps=[list(map(int,x.split(','))) for x in best['introns'].split(';') if x]
 coords=[(l+i,l+j-1) if d=='+' else (h-j+1,h-i) for i,j in zip([start]+[p[1] for p in gaps],[p[0] for p in gaps]+[stop])]
 y=cds(k,coords,w[k]);u=trans(y);sp=[v[a:a+2]+'-'+v[b1-2:b1] for a,b1 in gaps]
 ok=y.startswith('ATG') and u.endswith('*') and not set(y)-set('ACGT') and '*' not in u[:-1] and not len(y)%3 and all(x=='GT-AG' for x in sp)
 old=ast.literal_eval(t['CDS_coords']);off=cds(k,old,w[k]);delta=(coords[0][0]-old[0][0] if d=='+' else old[0][1]-coords[0][1])
 seq[k]=y
 test.append(dict(gene=k,reference=t['Ta'],ref_aa=len(ref),strand=d,score=best['score'],opposite=alt['score'],q0=best['q0'],q1=best['q1'],ins=best['ins'],deletions=best['del'],left_added=b-start,right_added=stop-e,coords=parts(coords),splice=','.join(sp) or 'single',start=y[:3],end=y[-3:],mod=len(y)%3,internal=u[:-1].count('*'),N=y.count('N'),N_window=t['N_window'],aa=len(u.rstrip('*')),complete=ok,old_first=off[:3],old_aa=t['aa'],shift_nt=delta,old_in_new=y.find(off),new_in_old=off.find(y),upstream_ATG_offsets=[i-start for i in starts[1:]],sha256=digest(y)))
proposals=fasta(A/'pilot/proposed.fna')
for x in test:
 k=x['gene'];x['same_06A']=seq[k]==proposals[k] and [t[:2] for t in ast.literal_eval(str(x['coords']))]==ast.literal_eval(main[k]['coordinates']) if k in main else 'NA'
save('Independent_ORF_Validation.tsv',test);put(P/'data/reconstructed.fna',seq);put(P/'data/reconstructed.faa',{k:trans(v).removesuffix('*') for k,v in seq.items()})
for x in test:print(*[x[k] for k in 'gene aa start end right_added complete shift_nt old_in_new new_in_old same_06A'.split()])
