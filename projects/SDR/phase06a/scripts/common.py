from pathlib import Path
import json,re,gzip,hashlib,csv,sys,subprocess,itertools,collections,os
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.Seq import Seq
S=Path('projects/SDR'); P=S/'phase06a'; C=P/'cache'; R=S/'phase05e/revision'; D=R/'supplement/revision'; B=S/'phase03b2/datasets'
def sha(path):
 with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(path):
 with open(path,encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
def save(path,data):
 data=list(data);assert data,path
 with (P/path).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=data[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)
def fa(path):
 with (gzip.open if str(path).endswith('.gz') else open)(path,'rt',encoding='utf8') as f:yield from SimpleFastaParser(f)
def dna(s,t):return Path(gen[s]['files'][t])
def put(file,seqs):
 with open(file,'w') as out:
  for k,v in seqs.items():print('>'+k,v,sep='\n',file=out)
gen=json.load(open('database/metadata/genome_catalog.json',encoding='utf8'))['species']
allp=rows(B/'provisional_accepted_set.tsv'); strict=rows(B/'strict_comparison_set.tsv')
members={x['gene_id']:x for x in rows(B/'dataset_membership_audit.tsv')}
core={x['gene_id']:x for x in allp if x['SDR_family'] in {'SDR114C','SDR117E','SDR119C','SDR368C'}}
cases={k:x for k,x in core.items() if x['strict_comparison']=='False' and (x['species_id']=='Tdic' or x['species_id']=='Aet' and x['SDR_family']=='SDR368C')}
focus={x['locus'].split('|')[1] for x in rows(S/'phase04e/SDR117E_Locus_Coordinates.tsv') if x['species'] in ['Ta','Td','Tdic']}
def blast(kind,query,subject,label):
 fields='qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore qlen slen qseq sseq'
 cmd=[str(Path('.venv/phase02/blast/ncbi-blast-2.17.0+/bin')/(kind+'.exe')),'-query',str(query),'-subject',str(subject),'-outfmt','6 '+fields,'-evalue','1e-5','-max_target_seqs','200000','-seg','no']
 print('执行',subprocess.list2cmdline(cmd),flush=True)
 hits=list(csv.DictReader(subprocess.check_output(cmd).decode().splitlines(),delimiter='\t',fieldnames=fields.split()))
 for h in hits:
  for c in 'qs':h[c+'cov']=(abs(int(h[c+'end'])-int(h[c+'start']))+1)/int(h[c+'len'])
 save('pilot/'+label+'.tsv',hits)
 return hits
