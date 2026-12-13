from common import *
from Bio import SeqIO
from zipfile import ZipFile
from xml.etree.ElementTree import fromstring
import pyhmmer as hm
ta={h.split()[0]:v for h,v in fa(C/'far.gb')};aet={}
names=dict(zip(ta,['TaFAR1','TaFAR2','TaFAR3','TaFAR4']))
nt=dict(zip(ta,['KF926683.1','KJ675403.1','KT963076.1','KT963077.1']))
for f in ['far5.gb','more.gb']:
 for r in SeqIO.parse(C/f,'genbank'):
  feat=next(x for x in r.features if x.type=='CDS');k=feat.qualifiers['protein_id'][0]
  nt[k]=r.id
  if r.id.startswith('KT'):aet[k]=feat.qualifiers['translation'][0];names[k]='Ae.tFAR1'
  else:names[k]='TaFAR'+str(len(ta)+1);ta[k]=feat.qualifiers['translation'][0]
t=fromstring(ZipFile(C/'aet3').read('word/document.xml'));lines=[' '.join(x.itertext()).split() for x in t.findall('.//{*}tr')][2:]
for x in lines[1:]:
 k=x[3];nt[k]=x[1];names[k]=x[0]
 if k=='M8B4B3':v=next(fa(C/(k+'.fa')))[1]
 else:
  raw=(C/(k+'.txt')).read_text();assert x[1] in raw and 'sequence version 1' in raw
  v=''.join(raw.split('\nSQ ')[-1].split('\n',1)[1].split('//')[0].split())
 aet[k]=v
assert len(aet)==10 and len(ta)==8
save('literature/Aet_S3.tsv',[dict(name=x[0],accession=x[1],nt=x[2],protein=x[3],wheat_old=x[4] if x[4]!='No' else 'No match',historical_ID=x[5] if x[4]!='No' else 'NA',aa=len(v),activity_paper=i in [1,2,3,4,6]) for i,(x,v) in enumerate(zip(lines,aet.values()),1)])
put(C/'controls.faa',{**ta,**aet});model=S/'phase02b/runs/models'
with hm.plan7.HMMFile(str(model/'B12.hmm')) as f:m=next(f)
with hm.easel.SequenceFile(str(C/'controls.faa'),digital=True,alphabet=m.alphabet) as f:seq=f.read_block()
scores={h.name:h.score for h in next(hm.hmmsearch(m,seq,cpus=1))}
tr=blast('blastp',C/'controls.faa',model/'B12.fa','more_training')
rev=[];summary=[]
for s,panel in [('Ta',ta),('Aet',aet)]:
 genes={};exact=collections.defaultdict(set);allfile=C/(s+'_official.faa')
 with open(allfile,'w') as f:
  for h,v in fa(dna(s,'protein')):
   i=h.split()[0];genes[i]=re.search(r'\bgene:(\S+)',h)[1];v=v.rstrip('*')
   if v in panel.values():exact[v].add(i)
   print('>'+i,v,sep='\n',file=f)
 query=C/(s+'_legacy.faa');put(query,panel)
 H=blast('blastp',query,allfile,'all_'+s)
 for h in H:h['gene']=genes[h['sseqid']]
 save('pilot/mapped_'+s+'.tsv',H)
 for k,v in panel.items():
  hs=[x for x in H if x['qseqid']==k];x=hs[0];e={genes[i] for i in exact[v]}
  near={r['gene'] for r in hs if float(r['bitscore'])>=.98*float(x['bitscore']) and float(r['pident'])>=98 and min(r['qcov'],r['scov'])>=.95}
  status=('EXACT_UNIQUE' if len(e)==1 else 'EXACT_MULTIPLE') if e else ('NEAR_MATCH' if len(near)==1 else 'AMBIGUOUS' if near else 'NO_CONFIRMED_MATCH')
  g=x['gene'];train=[y for y in tr if y['qseqid']==k and min(y['qcov'],y['scov'])>=.75]
  summary.append(dict(ref=s,name=names[k],accession=nt[k],id=k,len=len(v),sha256=hashlib.sha256(v.encode()).hexdigest(),status=status,exact=';'.join(sorted(exact[v])) or 'NA',near=';'.join(sorted(near)) or 'NA',top_gene=g,top_protein=x['sseqid'],strict=members.get(g,{}).get('strict_comparison','NA'),family=members.get(g,{}).get('SDR_family','NA'),identity=x['pident'],qcov=x['qcov'],scov=x['scov'],competing_genes=len({h['gene'] for h in hs})-1,B12=scores.get(k,scores.get(k.encode(),'NA')),max_B12_seed_ID_75=max([float(y['pident']) for y in train],default='NA')))
 for g,x in core.items():
  if x['species_id']==s and x['SDR_family']=='SDR117E':
   hh=sorted([r for r in H if r['gene']==g],key=lambda r:-float(r['bitscore']))
   rev.append(dict(gene=g,ref=s,strict=x['strict_comparison'],candidates=';'.join(dict.fromkeys(y['qseqid'] for y in hh)) or 'NA',exact_ids=';'.join(k for k,v in panel.items() if any(genes[i]==g for i in exact[v])) or 'NA'))
save('pilot/legacy_reverse.tsv',rev);save('pilot/legacy_summary.tsv',summary)
print('独立来源映射',collections.Counter((x['ref'],x['status']) for x in summary))
