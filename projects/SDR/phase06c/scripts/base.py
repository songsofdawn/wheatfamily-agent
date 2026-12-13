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
import ast,io,zipfile
A=P;P=S/'phase06c';C=P/'cache'; F=A/'cache'
pilot={x['gene']:x for x in rows(A/'Annotation_Recovery_Pilot.tsv')}
main={x['gene']:x for x in rows(A/'pilot/ORF_check.tsv')}
selected={}
for k,x in sorted(pilot.items()):
 if k not in main and x['Ta']!='NA' and x['N_window']=='0' and x['start']!='ATG' and x['internal_stop']=='0' and min(map(int,x['anchors'].split('/')))>0:selected.setdefault(x['family'],k)
extra=list(selected.values())
def fasta(p):return {h.split()[0]:v for h,v in fa(p)}
def rc(v):return str(Seq(v).reverse_complement())
def trans(v):return str(Seq(v[:len(v)//3*3]).translate())
def digest(v):return hashlib.sha256(v.encode()).hexdigest()
def cds(k,coords,w):
 x=pilot[k];a=int(x['window_start'])
 return ''.join((lambda s:rc(s) if x['strand']=='-' else s)(w[l-a:r-a+1]) for l,r,*_ in coords)
def parts(coords):
 n=0;out=[]
 for l,r,*_ in coords:out.append((l,r,-n%3));n+=r-l+1
 return out
