"""Read-only by default. --seal writes the stage-local manifests after successful checks."""
from pathlib import Path
import csv,sys,json,subprocess,hashlib,gzip,re,math,zipfile,platform,os
import xml.etree.ElementTree as ET
from collections import Counter
from importlib.metadata import version
from PIL import Image
from docx import Document
from pypdf import PdfReader
import pypdfium2 as pdf
L=Path(__file__).resolve().parents[1];E=L.parent;D=E.parent;R=D.parents[1];S=L/'supplement';Q=L/'qa';M=L/'manuscript'
sys.path.insert(0,str(E))
import validate as prev
BASE='80784d5cc4ca25e281c256ac113a54a8bb7bb1f4'
def rows(p):
 with p.open(encoding='utf-8-sig')as h:return list(csv.DictReader(h,delimiter='\t'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def register(p):
 return dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def table(p,rs):
 with p.open('w',encoding='utf-8',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rs[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rs)
def text(p):return p.read_text(encoding='utf-8-sig')
def git(*args):return subprocess.check_output(['git',*args],cwd=R,encoding='utf-8').strip()
def tab(name):return rows(D/name)
def check():
 assert Path.cwd()==R
 assert not git('status','--porcelain','--untracked-files=all','--','.',':(exclude)projects/SDR/phase05e/layout')
 git('merge-base','--is-ancestor',BASE,'HEAD')
 t=text(E/'manuscript.md')
 for result in [prev.audit_cohorts(t),prev.audit_evolution(t),prev.audit_expression(),prev.audit_motifs_and_annotations(),prev.audit_delivery(t)]:print('通过',result)
 for x in rows(E/'sha256_manifest.tsv'):prev.check_fingerprint(R/x['path'],x)
 t=text(M/'manuscript_review.md');body,refs=t.split('## References');refs=refs.split('## Supplementary')[0]
 assert list(map(int,re.findall(r'^(\d+)\. ',refs,re.M)))==list(range(1,22))
 for pattern,n in [('Figure ',5),('Figure S',10),('Table ',2),('Tables? S',9)]:
  order=list(dict.fromkeys(i for lo,hi in re.findall(pattern+r'(\d+)(?:–S(\d+))?',body) for i in range(int(lo),int(hi or lo)+1)))
  assert order==list(range(1,n+1)),(pattern,order)
 for path in (M/'manuscript_review.md',S/'README.md'):
  for l in re.findall(r'\]\(([^)]+)\)',text(path)):
   if not l.startswith('http'):assert (path.parent/l).exists(),l
 doc=Document(M/'manuscript_review.docx');assert len(doc.inline_shapes)==5 and [len(t.rows) for t in doc.tables]==[9,5]
 with zipfile.ZipFile(M/'manuscript_review.docx') as zipf:
  media={hashlib.sha256(zipf.read(p)).hexdigest()for p in zipf.namelist() if p.startswith('word/media/')}
  assert media=={sha(p)for p in (L/'figures/main').glob('*.png')}
 pp=pdf.PdfDocument(M/'manuscript_review.pdf')
 pages=[p.get_textpage().get_text_range()for p in pp]
 assert all(len(t)>180 for t in pages)
 for j,page in enumerate(pages[-5:],1):
  assert 'Figure '+str(j)+'.'in page and any(x.type==3 for x in pp[len(pp)-6+j].get_objects())
 assert 'Table 1.'in pages[4]and 'Table 2.'in pages[5]
 print('通过 正文首引顺序、21 条参考文献、链接、原图内容、2 张原生表格和 PDF 图注页',len(pp))
 idx=rows(L/'figure_index_final.tsv')
 assert len(idx)==len(rows(E/'figure_index.tsv'))
 for r in idx:
  if r['use']=='archive only':continue
  for k in ['source_register','PDF','PNG','SVG','script']:assert (L/r[k]).is_file()
 allf=sorted((L/'figures').rglob('*.png'));assert len(allf)==18
 for f in allf:
  k=f.stem.split('_')[-1];rec=json.loads(text(L/f'figure_data/{k}.json'))
  for dest,src in rec['sources'].items():assert sha(L/'figure_data'/dest)==sha(R/src)
  with Image.open(f)as im:assert abs(im.width/rec['width_in']-(300 if k.startswith('S')else 320))<.3
  v=text(f.with_suffix('.svg'));assert '<text' in v and '<image'not in v
  z=PdfReader(f.with_suffix('.pdf'));assert len(z.pages)==1 and abs(float(z.pages[0].mediabox.width)/72-rec['width_in'])<.01
 assert len(PdfReader(L/'figures/supplementary/Figure_S2.pdf').pages)==4
 book=PdfReader(S/'Figures_S1-S10.pdf');assert len(book.pages)==13 and len(book.outline)==10
 bounds=text(Q/'bounds.txt');assert not re.search('CHECK|OVERLAP',bounds)and bounds.count('标签数')==18
 print('通过 18 组矢量图、物理尺寸、栅格分辨率、源数据副本及可见文字边界')
 dic=rows(S/'fields.tsv');cat=rows(S/'index.tsv');assert len({x['file']for x in cat})==len(cat)
 originals={p.replace('@','projects/SDR/')for r in rows(E/'supplement/sources.tsv')for p in r['repo_paths'].split(';')}
 assert originals<={x['source'] for x in cat}
 for r in cat:
  p=S/r['file'];src=R/r['source'];assert sha(src)==r['source_sha256'] and sha(p)==r['file_sha256']
  b=gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes()
  assert hashlib.sha256(b).hexdigest()==r['uncompressed_sha256']
  assert b==(gzip.decompress(src.read_bytes()) if src.suffix=='.gz' else src.read_bytes())
  if '.tsv' in p.name:assert b.split(b'\n',1)[0].decode('utf-8-sig').rstrip('\r').split('\t')==[x['field'] for x in dic if x['file']==r['file']]
 with gzip.open(S/'S8/07_cis_element_occurrences.tsv.gz','rt',encoding='utf-8-sig')as f:
  hits=Counter(x['window_bp']for x in csv.DictReader(f,delimiter='\t') if x['q_le_0_05']=='True')
 assert hits=={'2000':8247,'1000':4489}
 for name,count,sig in [('GO',38977,61),('KEGG',655,18)]:
  v=tab('phase05d/final_analysis/'+name+'_enrichment_results.tsv')
  assert len(v)==count and sum(float(x['BH_FDR'])<=.05 for x in v)==sig and all(0<=float(x['p_value'])<=1 for x in v)
 print('通过 全量补表文件、逐列索引、候选位点及全部检验',len(cat),len(dic))
 sheets=json.loads(text(L/'figure_data/workbook.json'));n=0
 with zipfile.ZipFile(S/'Tables_S1-S9.xlsx')as z:
  def xml(p):return ET.fromstring(z.read('xl/'+p+'.xml'))
  ss=[''.join(t.itertext())for t in xml('sharedStrings')]
  for j,x in enumerate(sheets,1):
   a=xml(f'worksheets/sheet{j}')
   cells={}
   for c in a.findall('.//{*}c'):
    v=c.findtext('{*}v')
    if v is not None:cells[c.get('r')]=ss[int(v)] if c.get('t')=='s'else v
   raw=rows(S/x['source']);assert len(raw)==len(x['data'])
   for y,row in enumerate([x['labels']]+x['data'],5):
    for col,val in enumerate(row):
     saved=cells.get(chr(66+col)+str(y),'')
     v=raw[y-6][x['columns'][col]]if y>5 else val
     if isinstance(val,(float,int)):assert math.isclose(float(saved),float(v),rel_tol=1e-12),(x['name'],saved,v)
     else:assert saved==v,(x['name'],saved,v)
     n+=1
 print('通过 9 张工作表与原始字段及表头逐格核验',n)
def inputs():
 dic={}
 def add(p,role):
  if p not in dic:dic[p]=dict(**register(p),snapshot=BASE,purpose=role)
 for r in rows(E/'input_manifest.tsv'):add(R/r['path'],'05E-1 证据链 / '+r['purpose'])
 for p in E.rglob('*'):
  if p.is_file() and L not in p.parents:add(p,'05E-1 验收文件')
 for r in rows(S/'index.tsv'):add(R/r['source'],r['bundle']+' 正式补充材料')
 for p in (L/'figure_data').glob('*.json'):
  for path in json.loads(text(p)).get('sources',{}).values() if p.stem!='workbook'else []:add(R/path,'绘图输入')
 for r in rows(E/'figure_index.tsv'):
  for f in ['artwork_paths','data_paths']:
   for src in r[f].split(';'):
    if src and (R/src).is_file():add(R/src,'归档图源')
 for name in ['phase03c/plot_families.py','phase04/plot.py','phase04e/plot_validation.py','phase05b/expansion/plot_results.py','phase05b/sensitivity/plot_results.py','phase05b/tree_sensitivity/publish.py','phase05c/full_analysis/plot_formal.py','phase05d/final_analysis/figures.py']:add(D/name,'原绘图方法')
 return [dic[p] for p in sorted(dic)]
def files():return sorted(p for p in L.rglob('*')if p.is_file()and p!=L/'sha256_manifest.tsv'and 'mpl'not in p.parts and '__pycache__'not in p.parts)
if __name__=='__main__':
 if '--seal' in sys.argv:
  table(L/'input_manifest.tsv',inputs())
  deps=Path(sys.executable).parents[1];node=deps/'node/bin/node.exe'
  command=lambda *args:subprocess.check_output(args,encoding='utf-8').strip()
  info={'stage':'05E-2','baseline':BASE,'cwd':'repository root','date_Asia_Shanghai':'2026-12-12','scope':'layout only','commands':'projects/SDR/phase05e/layout/scripts/reproduce.ps1','figure_environment':command(str(R/'.venv/phase02/Scripts/python.exe'),'-B','-c','import platform,matplotlib,Bio,numpy,PIL;print(platform.python_version(),matplotlib.__version__,Bio.__version__,numpy.__version__,PIL.__version__)').split(),'figure_environment_order':['python','matplotlib','biopython','numpy','Pillow'],'layout_environment':{'python':platform.python_version(),**{k:version(k)for k in ['python-docx','pypdf','pypdfium2','Pillow']},'node':command(str(node),'--version'),'artifact-tool':json.loads(text(deps/'node/node_modules/@oai/artifact-tool/package.json'))['version'],'Word':'16.0','platform':platform.platform()},'parameters':{'seed':501,'dpi_main':320,'dpi_supplement':300,'tree':'archived Newick, no inference','drawing':'scripts/figures.py','sizes':'figure_data/{figure}.json','manuscript':'A4, 179 mm figures'},'hash_exclusions':['sha256_manifest.tsv','mpl cache','__pycache__'],'status':'COMPLETE'}
  (L/'run_manifest.json').write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 check()
 if '--seal' in sys.argv:table(L/'sha256_manifest.tsv',[register(p) for p in files()])
 if '--test'not in sys.argv:
  for row in rows(L/'input_manifest.tsv'):assert sha(R/row['path'])==row['sha256'],row['path']
  assert [register(p)for p in files()]==[{**r,'bytes':int(r['bytes'])}for r in rows(L/'sha256_manifest.tsv')]
  print('通过 输入及输出 SHA-256',len(rows(L/'input_manifest.tsv')),len(files()))

