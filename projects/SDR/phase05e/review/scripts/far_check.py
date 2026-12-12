"""Exact peptide scan and limited global comparisons. No new database search."""
import csv,gzip,hashlib
from Bio import SeqIO,Align
from pathlib import Path
base=Path(__file__).resolve().parents[1];d=base.parents[1]/'phase05d/final_analysis';q=base/'checks'
rows=list(csv.DictReader((d/'functional_reference_mapping.tsv').open(),delimiter='\t'))
root=base.parents[3]
raw=root/rows[0]['official_proteome']
assert hashlib.file_digest(raw.open('rb'),'sha256').hexdigest()==rows[0]['official_proteome_sha256']
records=[base/'literature/KF926683_3.embl']+[root/r['receipt']for r in rows]
prots={};meta={}
for i,file in enumerate(records,1):
 rec=SeqIO.read(file,'embl');ft,=[f for f in rec.features if f.type=='CDS']
 v=ft.qualifiers['translation'][0];assert str(ft.extract(rec.seq).translate()).rstrip('*')==v
 prots[i]=v;meta[i]=(rec.id,ft.qualifiers['protein_id'][0])
 if i>1:assert hashlib.sha256(v.encode()).hexdigest()==rows[i-2]['protein_sha256']
exact={k:[]for k in prots};focal={};n=0
with gzip.open(raw,'rt') as h:
 for r in SeqIO.parse(h,'fasta'):
  n+=1;v=str(r.seq).rstrip('*')
  for k,seq in prots.items():
   if seq==v:exact[k].append(r.id)
  if r.id.startswith(('TraesCS4A03G0970700.','TraesCS7A03G0214000.','TraesCS7D03G0194700.','TraesCS5A03G1240000.','TraesCS4B03G0020500.')):focal[r.id]=v
a=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-1)
with (q/'FAR_peptides.tsv').open('w',newline='',encoding='utf-8')as f:
 w=csv.writer(f,delimiter='\t');w.writerow('construct nt aa length official_n exact_IDs comparison_ID identical mismatched gaps aligned_columns'.split())
 for k,z in prots.items():
  print(k,meta[k],len(z),n,exact[k])
  for label,v in sorted(focal.items()):
   x=a.align(z,v)[0];cnt=x.counts()
   if k==1 and label.endswith(('.1.CDS','.2.CDS')):print(label,cnt.identities,len(v),x.shape[1])
   w.writerow(['TaFAR'+str(k),*meta[k],len(z),';'.join([str(n)]),';'.join(exact[k])or'NA',label,cnt.identities,cnt.mismatches,cnt.gaps,x.shape[1]])
