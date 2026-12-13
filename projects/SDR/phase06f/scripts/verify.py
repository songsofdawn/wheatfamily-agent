from common import *
import zipfile,unicodedata
from xml.etree import ElementTree as ET
from pypdf import PdfReader
import openpyxl
from PIL import Image
md=(M/'manuscript.md').read_text(encoding='utf8')
paper=PdfReader(M/'manuscript.pdf')
def plain(l):
 if l.startswith('![') or l.startswith('| ---'):return ''
 l=re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',l.lstrip('#'))
 return l.replace('|','').replace('*','').replace(chr(96),'')
def clean(x):return re.sub(r'\s+','',unicodedata.normalize('NFKC',x).replace('\xad',''))
expected=clean(''.join(map(plain,md.splitlines())))
doc=zipfile.ZipFile(M/'manuscript.docx')
content=ET.fromstring(doc.read('word/document.xml'))
word=clean(''.join(v.text or '' for v in content.iter() if v.tag.endswith('}t')))
assert len(content.findall('.//{*}tbl'))==1
assert Counter(hashlib.sha256(doc.read(n)).hexdigest() for n in doc.namelist() if n.startswith('word/media/'))==Counter(sha(p) for p in G.glob('*.png'))
txt=''
links=[]
for i,page in enumerate(paper.pages,1):
 t=clean(page.extract_text())
 header='TRITICEAE/SDRFAMILYEVOLUTIONREVIEWCOPY•'+str(i)
 assert t.startswith(header),t[:75]
 txt+=t[len(header):]
 links.extend([a.get_object()['/A']['/URI'] for a in page.get('/Annots',[]) if '/A' in a.get_object() and '/URI' in a.get_object()['/A']])
for name,got in [('docx',word),('pdf',txt)]:
 print(name,len(expected),len(got),expected==got)
 if expected!=got:
  n=next((i for i,(x,y) in enumerate(zip(expected,got)) if x!=y),min(len(got),len(expected)))
  print(expected[n-35:n+70],got[n-35:n+70])
for path in re.findall(r'\]\(([^)]+)\)',md):
 if not path.startswith('http'):assert (M/path).exists(),path
 if path not in links and not path.endswith('.png'):print('PDF链接检查',path)
print('links',len(links))
assert all(r['embedded']=='True' for r in rows(Q/'fonts.tsv'))
for i in range(1,7):
 p=G/f'Figure_{i}'
 assert Image.open(p.with_suffix('.png')).info['dpi'][0]>=300
 assert '<text' in p.with_suffix('.svg').read_text(encoding='utf8')
 assert len(PdfReader(p.with_suffix('.pdf')).pages)==1
book=openpyxl.load_workbook(Z/'Tables.xlsx',data_only=True,read_only=True)
n=0
for i,s in enumerate(json.loads((L/'workbook.json').read_text(encoding='utf8')),1):
 r=list(book[f'S{i}'].values)
 assert len(r)==len(s['data'])+6
 for j,line in enumerate([s['header']]+s['data'],5):
  for k,v in enumerate(line,1):
   assert r[j][k]==v,(i,j,k,r[j][k],v)
   n+=1
assert json.loads((L/'style.txt').read_text(encoding='utf-8-sig'))['pass']
print('cells',n)
for v in rows(Z/'catalogue.tsv'):assert sha(Z/v['file'])==v['sha256']
def count(t):return len(' '.join(plain(x) for x in t.splitlines() if not x.startswith(('#','|','**Table'))).split())
abstract=count(md.split('## Abstract')[1].split('**Keywords')[0]);body=count(md.split('## Introduction')[1].split('## Data Availability')[0])
print('words',abstract,body)
assert len(read(F/'Review_Response_Crosswalk.tsv'))==39 and len(read(F/'Issue_Disposition.tsv'))==14 and len(read(F/'Historical_Claim_Resolution.tsv'))==69
assert len(read(F/'Claim_Index.tsv'))==32 and len(read(F/'Reference_Validation.tsv'))==38
assert expected==word==txt
save(Q/'verification.json',json.dumps(dict(abstract_words=abstract,body_words=body,characters=len(expected),pages=len(paper.pages),links=len(links),cells=n,table_cells_verified=True),indent=2))
