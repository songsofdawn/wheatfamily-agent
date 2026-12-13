"""从仓库根读历史交付。另行记录缺件或换行差异，不写历史文件。"""
from pathlib import Path
import csv,hashlib,subprocess,sys
from collections import Counter
S=Path('projects/SDR')
E=S/'phase06e'
base='f7bc0166a4b5d030da305a7da8cd23cca063c8f3'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f,delimiter='\t')
def table(name,header,data):
    with (E/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        h=header.split()
        w.writerow(h)
        for r in data:
            assert len(r)==len(h),(name,r)
            w.writerow(r)
def git(*args):return subprocess.check_output(['git',*args]).decode().strip()
def audit():
    assert git('rev-parse','HEAD')==base
    (E/'logs').mkdir(exist_ok=True)
    files=[Path(i) for i in git('ls-tree','-r','--name-only',base,'reports','projects/SDR').splitlines()]
    docs=[];checks=[];diff=[]
    for p in files:
        if p.suffix.lower()=='.md':
            t=p.read_text(encoding='utf-8-sig')
            lines=t.splitlines()
            focus=[(i,l.strip()) for i,l in enumerate(lines,1) if any(s in l for s in ('PARTIAL','BLOCKED','UNRESOLVED','COMPLETE','不得','降级','不能','未解','不支持','反例','冻结'))]
            docs.append((p.as_posix(),len(lines),len(t),sha(p),next((l[:100] for l in lines if l.startswith('#')),p.stem),len(focus),' / '.join(str(i)+' '+l[:170] for i,l in focus[:2]) or '见原文'))
        if p.name!='sha256_manifest.tsv' or 'reference_panel' in p.parts:continue
        c=Counter()
        for r in rows(p):
            q=Path(r['path'])
            if not q.is_file() and (p.parent/q).is_file():q=p.parent/q
            state='缺件'
            if q.is_file():
                state='一致' if sha(q)==r['sha256'] else '差异'
                if state=='差异' and q.stat().st_size<100000000:
                    b=q.read_bytes().replace(b'\r\n',b'\n')
                    if r['sha256'] in [hashlib.sha256(x).hexdigest() for x in (b,b.replace(b'\n',b'\r\n'))]:state='仅换行'
            c[state]+=1
            if state!='一致':diff.append((p.as_posix(),q.as_posix(),state))
        checks.append((p.as_posix(),sum(c.values()),*[c[k] for k in ('一致','仅换行','缺件','差异')]))
        print(checks[-1],flush=True)
    table('logs/history.tsv','manifest rows exact newline_only missing different',checks)
    table('logs/exceptions.tsv','manifest path status',diff)
    table('logs/documents.tsv','path lines characters sha256 heading markers review',docs)
    print(len(docs))
if __name__=='__main__':audit()
