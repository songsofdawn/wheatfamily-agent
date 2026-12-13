from pathlib import Path
import csv,hashlib,sys,os,json,re,subprocess,gzip,shutil,itertools,statistics as st
from collections import Counter,defaultdict
S=Path('projects/SDR')
A,C,U,D,E,F=[S/('phase06'+x) for x in ('a','c','c_s','d','e','f')]
B=S/'phase05b/expansion'
V=S/'phase05e/revision'
Y=V/'supplement/revision'
M=F/'manuscript'
G=F/'figures/main'
P=F/'figures/source'
Z=F/'supplement'
Q=F/'qa'
L=F/'logs'
for d in (M,G,P,Z,Q,L,F/'figures/supplementary'):d.mkdir(exist_ok=True,parents=True)
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def rows(p):
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as h:yield from csv.DictReader(h,delimiter='\t')
def read(p):return list(rows(p))
def save(p,t):
 p.parent.mkdir(exist_ok=True,parents=True)
 p.write_text(t.strip()+'\n',encoding='utf8',newline='\n')
def tab(p,data,fields=None):
 data=iter(data)
 if fields is None:
  r=next(data);fields=list(r);data=itertools.chain([r],data)
 if isinstance(fields,str):fields=fields.split()
 with p.open('w',encoding='utf8',newline='') as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(fields)
  for r in data:
   if isinstance(r,dict):r=[r.get(k,'') for k in fields]
   assert len(r)==len(fields),(p,r)
   w.writerow(r)
def git(*args):return subprocess.check_output(['git',*args]).decode().strip()
families='SDR114C SDR117E SDR119C SDR368C'.split()
species='Ta Td Tdic Tu Aet Hv Sc'.split()
base='fc33aba82b53700e7fe0a3f917dc25bcc660b2d7'
