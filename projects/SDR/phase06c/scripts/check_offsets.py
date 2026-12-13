from base import *
segs=rows(P/'data/segment_offsets.tsv');nt=rows(P/'data/nt_models.tsv')
lf=rows(A/'pilot/liftoff.tsv');g=rows(P/'data/neighbors.tsv')
audit=[]
for k,x in pilot.items():
 if x['species']!='Tdic':continue
 chrom=x['chrom'];idx=(int(chrom[0])-1)*2+(1 if chrom[1]=='A' else 2)
 pred=22*idx
 old=next(t for t in g if t['gene']==k and t['offset']=='0')
 lift=[r for r in lf if r['gene']==k]
 dl=min(int(r['start']) for r in lift)-int(old['left'])
 dr=max(int(r['end']) for r in lift)-int(old['right'])
 c=collections.Counter(dl-int(t['observed_shift']) for t in segs if t['gene']==k and t['observed_shift']!='NA')
 modal=[i for i,n in c.items() if n==max(c.values())]
 audit.append(dict(gene=k,group='discovery' if k in main else 'other',chrom=chrom,index=idx,delta_start=dl,delta_end=dr,lift_strands=','.join(sorted({t['strand'] for t in lift})),old_strand=x['strand'],unique_segments=sum(c.values()),histogram=dict(c),expected=pred,mode=modal,pass_mode=modal==[pred] if modal else 'NA',match_segments=c[pred]))
save('data/offset_test.tsv',audit)
for d in ['discovery','other']:print(d,collections.Counter(x['pass_mode'] for x in audit if x['group']==d))
print('同起止',collections.Counter(x['pass_mode'] for x in audit if x['delta_start']==x['delta_end'] and x['old_strand']==x['lift_strands']))
print(sum(int(r['dots']) for r in nt),sum(r['dots']!='0' for r in nt))
