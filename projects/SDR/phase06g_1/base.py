from pathlib import Path
import os,sys,json,gzip,csv,hashlib,re,shutil,subprocess,itertools,math,statistics,zipfile,io
from collections import Counter,defaultdict
S=Path('projects/SDR')
A,C,U,D,E,F,R,T,W,G,J,K,H=[S/('phase06'+s) for s in 'a c c_s d e f g_1 g_2 g_3 g_4 g_5 g_6 h'.split()]
base='53dc64ddb6453b56cf5e9e700f4c0914b27efcef'
for p in [R,T,W,G,J,K,H]:
 p.mkdir(exist_ok=True)
 if not (p/'.gitattributes').exists():shutil.copyfile(F/'.gitattributes',p/'.gitattributes')
def save(p,s):
 p.parent.mkdir(exist_ok=True,parents=True);p.write_text(s.strip()+'\n',encoding='utf8',newline='\n')
def load(p):return p.read_text(encoding='utf-8-sig')
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def rows(p):
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as h:yield from csv.DictReader(h,delimiter='\t')
def read(p):return list(rows(p))
def tab(p,data,keys=None):
 data=list(data)
 if not keys:keys=list(data[0])
 if type(keys)==str:keys=keys.split()
 with p.open('w',encoding='utf8',newline='') as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(keys)
  for r in data:
   if type(r)==dict:r=[r.get(k,'') for k in keys]
   assert len(r)==len(keys),r
   w.writerow(r)
fam='SDR114C SDR117E SDR119C SDR368C'.split()
def git(*a):return subprocess.check_output(['git',*a]).decode().strip()
