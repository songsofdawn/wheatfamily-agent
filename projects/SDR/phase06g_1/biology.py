from base import *
from Bio import SeqIO,Phylo
from Bio.Seq import Seq
import ast
def fa(p):return {s.id:str(s.seq).upper() for s in SeqIO.parse(p,'fasta')}
trees=D/'trees'
tips={r['tip']:r['gene'] for r in rows(trees/'tips.tsv') if r['focal']=='True'}
orders=read(D/'data/copy_order.tsv')
group={k:{r['tip'] for r in orders if r['copy']==k} for k in ('I','II')}
out=[]
for nm in ['main','codon','iso','extended']:
 tr=Phylo.read(trees/(nm+'.treefile'),'newick')
 allnames={c.name for c in tr.get_terminals()}
 assert set(tips)<=allnames and allnames==set(fa(trees/(nm+('.fa' if nm=='codon' else '.faa'))))
 for k,g in group.items():
  hits=[]
  for cl in tr.get_nonterminals():
   if cl.confidence==None:continue
   side={n.name for n in cl.get_terminals()}
   for part in [side,allnames-side]:
    if set(tips)&part==g:hits.append((cl.confidence,','.join(sorted(part-g))))
  assert hits
  val,more=max(hits)
  assert all(int(r[nm if nm!='main' else 'support'])==val for r in orders if r['copy']==k)
  out.append([nm,k,len(allnames),len(g),int(val),','.join(sorted(g)),more or '-',len(hits)])
tab(R/'splits.tsv',out,'tree copy tips n bootstrap strict extra matching_edges')
aln=fa(trees/'main.faa');nt=fa(trees/'codon.fa')
assert all(str(Seq(nt[k]).translate(gap='-'))==v for k,v in aln.items())
reg={v['gene']:v for v in rows(D/'Cluster_Locus_Registry.tsv')}
for r in rows(D/'data/order_pairs.tsv'):
 a,b=r['I'],r['II']
 assert reg[a]['cluster']==reg[b]['cluster']
 assert all(r[k]==reg[g]['left'] for k,g in [('left1',a),('left2',b)])
 assert (int(r['left1'])>int(r['left2']))==(r['orientation']=='inverted')
 assert all(g in {tips[t] for t in group[k]} for g,k in [(a,'I'),(b,'II')])
old=fa(A/'cache/windows.fa');alt=fa(C/'data/reconstructed.fna');pilot=fa(A/'pilot/proposed.fna')
cand={r['gene']:r for r in rows(C/'Candidate_Locus_Registry.tsv') if r['group']=='main'}
orfs={r['gene']:r for r in rows(C/'Independent_ORF_Validation.tsv')}
new={r['gene']:r for r in rows(C/'data/AL8_v6.tsv')}
def digest(seq):return hashlib.sha256(seq.encode()).hexdigest()
checks=[]
for g,r in cand.items():
 v=orfs[g];pos=ast.literal_eval(v['coords']);origin=int(r['window_start'])
 def extract(l,h):return old[g][l-origin:h-origin+1].upper()
 seq=''.join(extract(l,h) if r['strand']=='+' else str(Seq(extract(l,h)).reverse_complement()) for l,h,_ in pos)
 assert seq==alt[g]==pilot[g] and digest(seq)==v['sha256']
 pep=str(Seq(seq).translate(cds=True));assert len(pep)==int(v['aa'])
 start=min(t[0] for t in pos);end=max(t[1] for t in pos);span=extract(start,end)
 matches=0;ref='NA';l=h='NA'
 if g in new:
  v6=new[g];file=C/'cache'/v6['file']
  dna=next(iter(fa(file).values()))
  matches=dna.count(span);assert matches==1 and digest(span)==v6['span_sha256']
  ref=v6['header'].split(':')[0];l=int(v6['header'].split(':')[1].split('-')[0])+dna.find(span);h=l+len(span)-1
  assert int(v6['offset'])==l-start
 checks.append([g,r['chrom'],r['strand'],r['aa'],len(pep),start,end,len(span),ref,l,h,matches if g in new else 'NA',digest(seq)])
tab(R/'loci.tsv',checks,'gene chromosome strand annotated_aa candidate_aa start end span_bp v6_record v6_start v6_end exact_in_window sha256')
assert len(cand)==6
sets={v['scenario']:set(v['members'].split(',')) for v in rows(C/'Family_Count_Sensitivity.tsv')}
s=sets['strict'];assert len(s)==18 and not s.intersection(cand)
assert sets['assembly_supported']==s|set(new) and sets['all_six_upper']==s|set(cand) and sets['all_six_upper']<sets['provisional']
reads=read(U/'data/RNA_segments.tsv')
assert not any(int(r['first83']) for r in reads)
r=next(r for r in reads if r['read']=='@DRR842311.323373')
l,h=int(r['left0']),int(r['right0'])
v=alt['TRIDC2BG049700'][l:h]
competitor=alt['TRIDC2AG047110']
mismatch=min(sum(a!=b for a,b in zip(v,competitor[i:i+len(v)])) for i in range(len(competitor)-len(v)+1))
assert mismatch==1 and r['mismatch']=='0'
print('树与投射、顺序、窗口复取、读段竞争通过',len(out),len(checks))
