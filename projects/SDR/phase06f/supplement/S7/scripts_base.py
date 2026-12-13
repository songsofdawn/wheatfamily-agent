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
A=P;P=S/'phase06d';C=P/'cache';Z=S/'phase06c_s';V=S/'phase06c';M=S/'phase04d/01_methods/replayed'
def locked(d):
 for line in (d/'protocol.sha256').read_text(encoding='utf-8-sig').splitlines():
  h,n=line.split();assert sha(d/n)==h
locked(P)
cfg=json.loads((P/'config.json').read_text(encoding='utf-8-sig'));species=cfg['species'];families=cfg['families']
core={x['gene_id']:x for x in allp if x['SDR_family'] in families}
st={x['gene_id']:x for x in strict}
cl=rows(A/'audits/clusters.tsv')
den={(x['species_id'],x['group_id']):x for x in rows(S/'phase05b/expansion/chromosome_denominators.tsv') if x['group_type']=='chromosome'}
def fasta(f):return {h.split()[0]:s for h,s in fa(f)}
