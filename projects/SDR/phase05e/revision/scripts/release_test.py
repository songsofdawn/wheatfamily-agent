"""Build a portable verification manifest only from original byte-verified inputs."""
import csv,hashlib,subprocess,tempfile,sys
from pathlib import Path
U=Path(__file__).resolve().parents[1];R=U.parents[3];A=U.parent/'review';L=U.parent/'layout';Q=U/'qa'
base='4b1274f5015ec7d5e0c25594757f9f21b65897e7'
fp=U/'release_fingerprints.tsv'
def rows(f):
 with f.open(encoding='utf-8-sig')as h:return list(csv.DictReader(h,delimiter='\t'))
def sha(b):return hashlib.sha256(b).hexdigest()
def table(f,k,z):
 with f.open('w',encoding='utf8',newline='')as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(k.split());w.writerows(z)
def verify(root,which=None):
 diff=[];converted=0;binary=0;total=0
 for x in rows(fp):
  k=x['path']
  if which and k!=which:continue
  total+=1
  b=(root/k).read_bytes()
  if x['mode']=='raw':binary+=1
  if sha(b)==x['sha256']:continue
  if x['mode']=='text' and sha(b.replace(b'\r\n',b'\n'))==x['lf_sha256']:converted+=1
  else:diff.append(k)
 if diff:raise ValueError('内容校验失败 '+str(diff[:4]))
 assert total
 return total,binary,converted
if len(sys.argv)>1:
 print(verify(Path(sys.argv[1])));sys.exit()
data={}
for f in [L/'input_manifest.tsv',L/'sha256_manifest.tsv',A/'sha256_manifest.tsv']:
 for r in rows(f):
  k=r['path'];p=R/k;b=p.read_bytes()
  assert sha(b)==r['sha256'],k
  text=p.suffix in '.py .ps1 .mjs .tsv .txt .json .md .yaml .fasta .faa .svg .treefile .nwk .embl'.split() or p.name=='.gitattributes'
  if text:b.decode('utf8')
  data[k]=[k,'text' if text else 'raw',sha(b),sha(b.replace(b'\r\n',b'\n'))if text else 'NA']
table(fp,'path mode sha256 lf_sha256',sorted(data.values()))
res=[]
for name,auto in [('LF','false'),('Windows','true')]:
 with tempfile.TemporaryDirectory(dir=Q,prefix='git-') as td:
  t=Path(td)
  def git(*args,stdin=None):
   return subprocess.run(['git','-c','core.longpaths=true','-c','core.autocrlf='+auto,*args],input=stdin,cwd=t,check=True,capture_output=True).stdout.decode().strip()
  git('clone','--shared','--no-checkout','--quiet',str(R),'.')
  git('config','core.sparseCheckout','true')
  (t/'.git/info/sparse-checkout').write_text(''.join('/'+p+'\n'for p in sorted(data)),encoding='utf8')
  git('checkout','--quiet','--detach',base)
  assert git('rev-parse','HEAD')==base
  counts=verify(t)
  for sample in ['PROJECT_CONTEXT.md',next(k for k,x in data.items()if k.endswith('Figure_4.pdf'))]:
   p=t/sample;old=p.read_bytes()
   try:
    p.write_bytes(old+b'changed')
    try:verify(t,sample)
    except ValueError as exc:detected=str(exc)
    else:raise AssertionError(sample)
   finally:p.write_bytes(old)
   verify(t,sample);res.append([name,base,*counts,sample,detected,'恢复原字节'])
  assert verify(t)==counts
  assert not git('status','--porcelain')
  print(name,counts,'副本干净')
table(Q/'release_test.tsv','checkout commit files binary line_endings_only changed_sample negative_test restored',res)
