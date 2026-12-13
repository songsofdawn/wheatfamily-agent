from common import *
import pyhmmer as hm
peps={k:v for s in ['Ta','Td','Tdic'] for k,v in fa(C/(s+'.faa'))}
put(C/'focus.faa',{k:peps[k] for k in sorted(focus&peps.keys())})
sp={h.split()[0]:v.rstrip('*') for h,v in fa(C/'spel.gz')}
put(C/'spel.faa',sp)
hits=blast('blastp',C/'focus.faa',C/'spel.faa','spel_hits')
print('近缘库',len(sp))
targets={h['sseqid'] for h in hits}
save('pilot/spel_metadata.tsv',[dict(id=h.split()[0],header=h,length=len(v)) for h,v in fa(C/'spel.gz') if h.split()[0] in targets])
put(C/'best.faa',{k:sp[k] for k in sorted({next(h['sseqid'] for h in hits if h['qseqid']==q) for q,_ in fa(C/'focus.faa')})})
blast('blastp',C/'best.faa',C/'Ta.all.faa','spel_reverse')
genes={};byseq=collections.defaultdict(list)
for h,v in fa(C/'Ta.all.faa'):
 i=h.split()[0];genes[i]=re.search(r'\bgene:(\S+)',h)[1];byseq[v].append(i)
print('Ta蛋白',len(genes))
far={h.split()[0]:v for h,v in fa(C/'far.gb')}
assert set(far)=={'AIU99981.1','AIZ97193.1','AMR68893.1','AMR68894.1'}
hs=blast('blastp',C/'far.gb',C/'Ta.all.faa','construct_hits')
def tier(g):
 x=members.get(g,{})
 return x.get('SDR_family','NA')+'/'+('strict' if x.get('strict_comparison')=='True' else 'provisional' if x.get('provisional_accepted')=='True' else 'other')
out=[]
for i,(q,v) in enumerate(far.items(),1):
 exact=byseq[v]; unique=set(genes[x] for x in exact)
 H=[h for h in hs if h['qseqid']==q];top=float(H[0]['bitscore'])
 near={genes[h['sseqid']] for h in H if float(h['bitscore'])>=.98*top and float(h['pident'])>=98 and min(h['qcov'],h['scov'])>=.95}
 status=('EXACT_UNIQUE' if len(unique)==1 else 'EXACT_MULTIPLE') if exact else ('NEAR_MATCH' if len(near)==1 else 'AMBIGUOUS' if near else 'NO_CONFIRMED_MATCH')
 for h in H:
  g=genes[h['sseqid']];out.append(dict(construct='TaFAR'+str(i),status=status,exact=h['sseqid'] in exact,near_candidate=g in near,gene=g,tier=tier(g),**h))
save('pilot/construct_map.tsv',out)
model=S/'phase02b/runs/models'
training=dict(fa(model/'B12.fa'))
panel={**far,**dict(fa(C/'focus.faa')),**dict(fa(C/'best.faa')),**{x['gene_id']:peps[x['gene_id']] for x in strict if x['species_id']=='Ta' and x['SDR_family']!='SDR117E'}}
put(C/'panel.faa',panel)
tr=blast('blastp',C/'panel.faa',model/'B12.fa','training_hits')
with hm.plan7.HMMFile(str(model/'B12.hmm')) as f: m=next(f)
with hm.easel.SequenceFile(str(C/'panel.faa'),digital=True,alphabet=m.alphabet) as f:seq=f.read_block()
hits=next(hm.hmmsearch(m,seq,cpus=1))
sc={str(h.name.decode() if isinstance(h.name,bytes) else h.name):h.score for h in hits}
save('audits/B12_panel.tsv',[dict(id=k,role='独立来源构建体' if k in far else '焦点' if k in focus else '近缘首位' if k in sp else '内部对照'+tier(k),bits=sc.get(k,'未报告'),identical_training=v in training.values(),top_train_local_ID=next((x['pident'] for x in tr if x['qseqid']==k),'NA'),cluster_independence='未证实') for k,v in panel.items()])
