from base import *
ntfile=C/'nt.zip';z=zipfile.ZipFile(ntfile)
data=rows(P/'data/nt_models.tsv');ids={r['new'] for r in data}
nt={h:v.upper() for h,v in SimpleFastaParser(io.TextIOWrapper(z.open(z.namelist()[0]))) if h in ids}
w=fasta(C/'windows.fa');res=[]
for r in data:
 k=r['gene'];n=r['new'];v=nt[n];x=pilot[k];co=ast.literal_eval(r['coords'])
 oriented=w[k] if r['strand']=='+' else rc(w[k]);off=0
 for j,(a,b,p) in enumerate(co):
  y=v[off:off+b-a+1];off+=b-a+1
  pos=oriented.find(y);hit=oriented.count(y)
  l=int(x['window_start'])+pos if r['strand']=='+' else int(x['window_end'])-pos-len(y)+1
  res.append(dict(gene=k,new=n,segment=j+1,nt=len(y),N=y.count('N'),expected_GTF_start=a,exact_in_window=hit,old_start=l if hit==1 else 'NA',observed_shift=a-l if hit==1 else 'NA',GTF_minus_observed=int(r['constant_shift'])-a+l if hit==1 and r['constant_shift']!='NA' else 'NA',sha256=digest(y)))
save('data/segment_offsets.tsv',res)
for x in res:
 if x['gene'] in main and x['new'].endswith('.1'):print(x['gene'],x['nt'],x['old_start'],x['GTF_minus_observed'])
print('完全匹配分段',sum(x['exact_in_window']==1 for x in res),len(res))
for x in data:
 if x['translation_matches']=='False':print(x['new'],x['nt'],x['aa'],x['expected'],x['dot_codons'][:75])
