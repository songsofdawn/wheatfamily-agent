from base import *
cand=fasta(P/'data/reconstructed.fna');hit=rows(P/'data/contiguous.tsv');stats=rows(P/'data/samples.tsv')
tx=[];summary=[]
for sp in ['Tdic','Aet']:
 for h,v in fa(dna(sp,'cdna')):
  k=h.split('gene:')[1].split()[0]
  if k not in cand:continue
  y=cand[k];junc=[358,518] if k in main and len(ast.literal_eval(main[k]['coordinates']))==3 else []
  n=max([0]+[i for i in range(1,len(y)+1) if y[:i] in v]) if y[:24] in v else 0
  tx.append(dict(gene=k,transcript=h.split()[0],length=len(v),candidate_in_cdna=v.find(y),prefix_nt=n,earliest_suffix_start0=next((i for i in range(len(y)-40) if y[i:] in v),'NA'),first_41=y[:41] in v,last_41=y[-41:] in v,joins_in_annotation=[j for j in junc if y[j-18:j+18] in v],sha256=digest(v)))
save('data/old_cdna.tsv',tx)
for k in main:
 r=[x for x in hit if x['gene']==k];junc=collections.defaultdict(set);added=set()
 for x in r:
  for j in ast.literal_eval(x['joined_long']):junc[j].add(int(x['start0']))
  if k in list(main)[:2]:
   for a,b in ast.literal_eval(x['contiguous_Q20']):added.update(range(a,min(b,[363,282][list(main).index(k)])))
 counts=collections.Counter(x['run'] for x in { (x['run'],x['read']):x for x in r }.values())
 summary.append(dict(gene=k,screened=sum(int(x['actual_reads']) for x in stats if x['species']==pilot[k]['species']),specific_ends=len({(x['read'],x['end']) for x in r}),spot_ids=len({x['read'] for x in r}),by_run=dict(counts),added_nt_covered=len(added),added_positions0=sorted(added),junction1_starts=sorted(junc[358]) if len(ast.literal_eval(main[k]['coordinates']))>1 else 'NA',junction2_starts=sorted(junc[518]) if len(ast.literal_eval(main[k]['coordinates']))>1 else 'NA',full_length='UNRESOLVED',grade='TRANSCRIPT_UNRESOLVED',old_cdna_containing=','.join(x['transcript'] for x in tx if x['gene']==k and x['candidate_in_cdna']>=0) or 'NA'))
save('data/transcript_summary.tsv',summary)


