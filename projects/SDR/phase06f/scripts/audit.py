from common import *
sys.path.insert(0,str(E/'scripts'))
import history,check
assert git('rev-parse',base)==base
history.E=F
check.check()
docs=[]
for p in [*E.glob('*.md'),*E.glob('*.tsv'),*V.glob('*.md'),*V.glob('*.tsv'),V/'manuscript/manuscript_revised.md',*(V.parent/'review').glob('*.md'),*(V.parent/'review').glob('*.tsv'),*[p for b in [A,C,D,U] for p in b.glob('*.md')],*C.glob('figures/*tsv'),*D.glob('figures/*tsv')]:
 t=p.read_text(encoding='utf-8-sig')
 if p.suffix=='.tsv':assert all(None not in r for r in rows(p)),p
 docs.append([p.as_posix(),len(t),len(t.splitlines()),sha(p)])
tab(L/'reading.tsv',docs,'path characters lines sha256')
for folder in (V,V.parent/'review',A,C,D,U,E):
 for r in rows(folder/'sha256_manifest.tsv'):assert sha(Path(r['path']))==r['sha256'],r
for r in rows(E/'input_manifest.tsv'):assert sha(Path(r['path']))==r['sha256'],r
import openpyxl,io
for file in A.glob('cache/aws*'):
 try:
  x=openpyxl.load_workbook(io.BytesIO(file.read_bytes()),read_only=True,data_only=True)
  r=next(x.worksheets[0].iter_rows(min_row=3486,max_row=3486,values_only=True))
  if 'TRIDC4AG058480.5' in str(r):
   print(file,r[:14]);assert int(r[5])==7;break
 except Exception:pass
else:raise ValueError('S1')
assert 'TraesCS2A03G0903900' in (D/'cache/PMC13746720').read_text(encoding='utf8')
print(len(docs),'份文本，原始表与图源通过')
