from holdout import *
ref=fasta(C/'Ta.faa');qry={k:v for k,v in ref.items() if k in core and core[k]['SDR_family']=='SDR114C' and 617200000<=int(core[k]['start'])<617700000}
put(C/'legacy_query.faa',qry);put(C/'legacy.faa',{h.split()[0]:v.rstrip('*') for h,v in fa(C/'old.pep.gz')})
hits=blast(C/'legacy_query.faa',C/'legacy.faa','legacy_hits')
out=[]
for k,v in qry.items():
 sub=[x for x in hits if x['qseqid']==k]
 best=max(sub,key=lambda x:float(x['bitscore']))
 out.append(dict(gene=k,protein=core[k]['evidence_protein_id'] if k in st else 'opportunity_representative',old_hit=best['sseqid'],identity=best['pident'],coverage=min(int(best['length'])/int(best[n]) for n in ['qlen','slen']),ties=sum(x['bitscore']==best['bitscore'] for x in sub),status='exact' if float(best['pident'])==100 and best['length']==best['qlen']==best['slen'] else 'candidate'))
save('data/legacy_ids.tsv',out)

