from base import *
sys.path.insert(0,str(C/'packages'))
import zlib,ahocorasick
def samples():
 out={}
 for f in sorted(C.glob('rna*')):
  for x in rows(f):
   if re.search('zavitan|al8.?78',str(x),re.I):out[x['run_accession']]=x
 return dict(sorted(out.items()))
samples=samples()
seq=fasta(P/'data/reconstructed.fna')
K=41
out=[];stats=[];marks=[];reads=[];uni=[]
for sp in ['Aet','Tdic']:
 ks=[k for k in main if pilot[k]['species']==sp]
 words=collections.defaultdict(set);competitors=collections.defaultdict(set);tx=collections.defaultdict(set)
 for k in ks:
  for j in range(len(seq[k])-K+1):words[seq[k][j:j+K]].add((k,j))
 def autom(values):
  ac=ahocorasick.Automaton()
  for s in values:
   for v,rev in [(s,False),(rc(s),True)]:ac.add_word(v,(s,rev))
  ac.make_automaton();return ac
 ac=autom(words);controls=set();total=0
 for h,v in fa(dna(sp,'cdna')):
  total+=1;g=h.split('gene:')[1].split()[0]
  if len(controls)<2500 and len(v)>350 and 'N' not in v[220:261] and g not in ks:controls.add(v[220:261])
  for _,(s,_) in ac.iter(v.upper()):competitors[s].add(g);tx[s].add(h.split()[0])
 count=autom(controls)
 for s,ids in words.items():
  for k,j in ids:competitors[s].add(k)
 unique={}
 for k in ks:
  jun=[358,518] if k[3:4]=='2' or k[5:6]=='2' and k.startswith('TRIDC') else []
  coords=ast.literal_eval(main[k]['coordinates']);jun=[sum(r-l+1 for l,r in coords[:j]) for j in range(1,len(coords))]
  old=ast.literal_eval(pilot[k]['CDS_coords'])
  add=set(i for l,r in coords for i in range(l,r+1))-set(i for l,r,_ in old for i in range(l,r+1))
  order=[i for l,r in coords for i in (range(l,r+1) if pilot[k]['strand']=='+' else range(r,l-1,-1))]
  new={i for i,g in enumerate(order) if g in add}
  unique[k]=dict(jun=jun,new=new)
  for j in range(len(seq[k])-K+1):
   s=seq[k][j:j+K]
   marks.append(dict(gene=k,start0=j,locus_specific=competitors[s]=={k},junction=next((i for i in jun if j+12<=i<=j+K-12),0),new_nt=len(new.intersection(range(j,j+K))),other_loci=','.join(sorted(competitors[s]-{k})) or 'NA',same_transcripts=','.join(sorted(t for t in tx[s] if t.startswith(k+'.'))) or 'NA'))
  m=[x for x in marks if x['gene']==k];u=[x for x in m if x['locus_specific']]
  uni.append(dict(gene=k,cdna_count=total,words=len(m),unique=len(u),junction_unique={i:sum(x['junction']==i for x in u) for i in jun},additional_bases=len(new),competitors=','.join(sorted({g for x in m for g in x['other_loci'].split(',') if g!='NA'})) or 'NA'))
 for run,x in samples.items():
  for endname in ['R1','R2']:
   if ('AL8' in str(x).upper())!=(sp=='Aet'):continue
   f=C/(run+('.gz' if endname=='R1' else '.mate'))
   if endname=='R2' and (not f.exists() or f.stat().st_size<1000):continue
   rec=dict(**x,species=sp,reference=pilot[ks[0]]['assembly'],sampled=endname if f.exists() else '未取得',lengths='NA',actual_reads=0,control_reads=0,control_kmers=len(controls))
   stats.append(rec)
   if not f.exists():continue
   chunk=C/(run+'.cont')
   packed=f.read_bytes()+(chunk.read_bytes() if endname=='R1' and chunk.exists() else b'')
   assert packed[:2]==bytes([31,139])
   buf=zlib.decompressobj(31).decompress(packed).split(b'\n')[:-1]
   lengths=collections.Counter();obs={k:collections.defaultdict(set) for k in ks}
   for idx in range(0,len(buf)-3,4):
    h,v,sep,q=buf[idx:idx+4];s=v.decode()
    assert h.startswith(b'@') and sep.startswith(b'+') and len(v)==len(q)
    lengths[len(v)]+=1
    if next(count.iter(s),None):rec['control_reads']+=1
    use=collections.defaultdict(set)
    for end,(word,rev) in ac.iter(s):
     if min(q[end-K+1:end+1])<53:continue
     for k,j in words[word]:
      obs[k]['any'].add(idx)
      if competitors[word]!={k}:continue
      pos=j-(len(s)-1-end if rev else end+1-K)
      use[k,pos,rev].add(j)
    for (k,pos,rev),js in use.items():
     u=unique[k];jump=[i for i in u['jun'] if any(j+12<=i<=j+K-12 for j in js)]
     bases={b for j in js for b in range(j,j+K)}
     z=obs[k];z['unique'].add(idx);z['covered'].update(bases);z['added'].update(bases & u['new'])
     for i in jump:z[i].add(pos)
     reads.append(dict(gene=k,run=run,end=endname,read=h.decode().split()[0],start0=pos,reverse=rev,kmers=len(js),first=min(js),last=max(js),joins=jump,new_nt=len(bases & u['new'])))
   rec.update(lengths=dict(lengths),actual_reads=sum(lengths.values()))
   for k,z in obs.items():
    out.append(dict(gene=k,run=run,end=endname,reads=rec['actual_reads'],any_hit=len(z['any']),specific_reads=len(z['unique']),covered=len(z['covered']),new_bases_covered=len(z['added']),first_41=len(set(range(41))&z['covered']),junction_distinct_starts={j:sorted(z[j]) for j in unique[k]['jun']},full_length='NA',status='TRANSCRIPT_UNRESOLVED'))
   print(run,rec['actual_reads'],rec['control_reads'],len(reads),flush=True)
save('data/samples.tsv',stats);save('data/mappability.tsv',uni);save('data/kmer_audit.tsv',marks);save('Transcript_Evidence.tsv',out)
if reads:save('data/read_hits.tsv',reads)
else:(P/'data/read_hits.tsv').write_text('gene\trun\tread\tstart0\treverse\tkmers\tfirst\tlast\tjoins\tnew_nt\n',encoding='utf8')


