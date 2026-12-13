from base import *
from pyhmmer import easel,plan7,hmmer
def blast(q,s,name,kind='blastp'):
 fields='qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore qlen slen'
 cmd=[str(Path('.venv/phase02/blast/ncbi-blast-2.17.0+/bin')/(kind+'.exe')),'-query',str(q),'-subject',str(s),'-outfmt','6 '+fields,'-evalue','1e-8','-seg','no','-max_target_seqs','10000','-num_threads','3']
 print(subprocess.list2cmdline(cmd),flush=True)
 h=list(csv.DictReader(subprocess.check_output(cmd).decode().splitlines(),delimiter='\t',fieldnames=fields.split()))
 if h:save('data/'+name+'.tsv',h)
 return h
if __name__=='__main__':
 long={};meta={}
 for h,v in fa(C/'long.Protein.faa.gz'):
  p=h.split()[0];long[p]=v.rstrip('*');gene=h.split('Gene=')[1].split()[0];meta[p]=dict(protein=p,gene=gene,chrom=h.split('OriSeqID=')[-1].split()[0])
 put(C/'long.faa',long)
 ge={}
 for line in gzip.open(C/'long.gff.gz','rt'):
  if '\tgene\t' in line:
   x=line.split('\t');ge[x[8].split('Accession=')[1].split(';')[0]]=dict(seqid=x[0],left=x[3],right=x[4],strand=x[6])
 print(len(ge),len(long),len(meta));assert all(r['gene'] in ge for r in meta.values())
 pol=next(x for x in rows(S/'phase03b1/config/hmm_model_policy.tsv') if x['model']=='B10')
 with plan7.HMMFile(pol['path']) as f:model=f.read()
 with easel.SequenceFile(str(C/'long.faa'),digital=True) as f:seq=f.read_block()
 hits=next(hmmer.hmmsearch([model],seq,cpus=3))
 scored=[]
 for h in hits:
  p=h.name;d=max(x.score for x in h.domains);scored.append(dict(**meta[p],**ge[meta[p]['gene']],seqbits=h.score,domainbits=d,passed=h.score>=float(pol['sequence_cutoff']) and d>=float(pol['domain_cutoff'])))
 save('data/long_hmm.tsv',scored);print('B10',collections.Counter(x['chrom'] for x in scored if x['passed']),flush=True)
 save('cache/long_meta.tsv',[dict(**r,**ge[r['gene']]) for r in meta.values()])
 for sp,i in [('Ta',2),('Tu',0),('Sc',1)]:
  loc=rows(C/(sp+'.tsv'));inds=[j for j,x in enumerate(loc) if x['gene'] in cl[i]['members']]
  around=loc[min(inds)-20:max(inds)+21]
  source={h.split()[0]:v.rstrip('*') for h,v in fa(dna(sp,'protein'))}
  sub={x['gene']:source[st[x['gene']]['evidence_protein_id'] if x['gene'] in st else x['protein']] for x in around}
  put(C/(sp+'.faa'),sub);put(C/(sp+'.all'),{x['gene']:source[x['protein']] for x in loc})
  H=blast(C/(sp+'.faa'),C/'long.faa','forward'+sp)
  tops={g:max(float(t['bitscore']) for t in H if t['qseqid']==g) for g in set(t['qseqid'] for t in H)}
  candidates={h['sseqid'] for h in H if float(h['bitscore'])==tops[h['qseqid']]}|{x['protein'] for x in scored if x['passed']}
  put(C/(sp+'rev.faa'),{p:long[p] for p in sorted(candidates)})
  blast(C/(sp+'rev.faa'),C/(sp+'.all'),'reverse'+sp)
  if sp=='Ta':
   put(C/'jagger.fa',{f.name:next(fa(f))[1] for f in [C/'ja615000000',C/'ja611020000',C/'ja618980000']})
   y=blast(C/'Ta.faa',C/'jagger.fa','jagger','tblastn')
   print('Jagger',len(y),[(x['qseqid'],x['sseqid'],x['sstart']) for x in y if float(x['pident'])>97][:5],flush=True)



