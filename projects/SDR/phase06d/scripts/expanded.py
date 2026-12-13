from trees import *
tips=[x for x in rows(out/'tips.tsv') if x['focal']=='True']
seq={x['tip']:fasta(out/'all.faa')[x['tip']] for x in tips}
records=[dict(tip=x['tip'],gene=x['gene'],sp=x['sp'],protein=x['protein'],chrom=x['chrom'],source='strict') for x in tips]
for sp in species:
 m={r['evidence_protein_id']:k for k,r in core.items() if k not in st and r['SDR_family']=='SDR114C' and r['species_id']==sp and r['chromosome'].startswith('2')}
 for h,v in fa(dna(sp,'protein')):
  p=h.split()[0]
  if p in m:
   k=m[p];t='P'+str(len(seq));seq[t]=v.rstrip('*').replace('*','X')
   records.append(dict(tip=t,gene=k,sp=sp,protein=p,chrom=core[k]['chromosome'],source='provisional'))
for sp,name in [('long','long.faa'),('jag','ja2A.faa')]:
 sub=fasta(C/name)
 for x in rows(P/'data/holdout_members.tsv'):
  if x['ref']!='Ta' or x['material']!=sp:continue
  t='E'+str(len(seq));seq[t]=sub[x['protein']]
  records.append(dict(tip=t,gene=x['gene'],sp=sp,protein=x['protein'],chrom=x['chrom'],source='external_B10'))
save('trees/extended_tips.tsv',records);put(C/'more.faa',seq)
with open(C/'more.aln','w') as f,open(P/'logs/more.mafft','w') as e:subprocess.run([str(mafft),'--thread','2','--auto',str(C/'more.faa')],stdout=f,stderr=e,check=True)
al=fasta(C/'more.aln');L=len(next(iter(al.values())));keep=[i for i in range(L) if sum(v[i]!='-' for v in al.values())>=.7*len(al)]
put(out/'extended.faa',{t:''.join(v[i] for i in keep) for t,v in al.items()})
print(len(al),len(keep),flush=True)
run('extended')
