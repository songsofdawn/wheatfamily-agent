from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *

import unicodedata,openpyxl
from xml.etree import ElementTree as et
from PIL import Image
from pypdf import PdfReader
csv.field_size_limit(5000000)
def norm(v):return re.sub(r'\s+','',unicodedata.normalize('NFKC',v))
def same(a,b):
 if a!=b:
  i=next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y),min(len(a),len(b)))
  raise AssertionError((i,len(a),len(b),a[i-36:i+69],b[i-36:i+69]))
main=load(K/'Manuscript_Submission.md')
assert main==load(W/'Manuscript.md')
ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
counts=[]
for n in ['Manuscript_Submission','Title_Page','Cover_Letter','Highlights']:
 doc=zipfile.ZipFile(K/(n+'.docx'))
 xml=et.fromstring(doc.read('word/document.xml'))
 md=load(K/(n+'.md'))
 src=norm(''.join(w.lstrip('#').removeprefix('- ').replace('|','').replace('*','').replace(chr(96),'') for w in md.splitlines() if not w.startswith('| ---')))
 same(src,norm(''.join(v.text or '' for v in xml.iter(ns+'t'))))
 pdf=PdfReader(K/(n+'.pdf'));nums=[];text=[]
 def visitor(v,c,t,f,s):
  if t[5]<45 or not v.strip():return
  if n=='Manuscript_Submission' and t[4]<64 and v.strip().isdigit():nums.append(int(v));return
  text.append(v)
 for page in pdf.pages:page.extract_text(visitor_text=visitor)
 same(src,norm(''.join(text)).replace('\uf0b7','').replace('•',''))
 if n=='Manuscript_Submission':
  assert nums==list(range(1,len(nums)+1)) and len(nums)>700
  assert xml.find('.//'+ns+'lnNumType').get(ns+'restart')=='continuous'
  assert not list(xml.iter(ns+'br'))
 counts.append([n,len(pdf.pages),len(nums),len(src)])
tab(H/'Text_Audit.tsv',counts,'file pages numbered_lines matching_chars')
print(counts)
head=main.split('## References\n')[0]
cites=defaultdict(list)
for i,s in enumerate(head.splitlines(),1):
 for clause in re.findall(r'\[([\d, ]+)\]',s):
  for q in clause.split(','):cites[int(q)].append(i)
assert list(cites)==list(range(1,40)),list(cites)
refs=read(W/'References.tsv');assert len(refs)==39
assert len(set(r['doi'] for r in refs if r['doi']!='NA'))==32
links=[a.get('Target') for a in et.fromstring(zipfile.ZipFile(K/'Manuscript_Submission.docx').read('word/_rels/document.xml.rels')) if a.get('TargetMode')=='External']
for j,r in enumerate(refs,1):
 assert str(j)==r['original'] and '\n'+str(j)+'. '+r['citation']+'\n' in main,j
 for url in re.findall(r'https?://\S+',r['citation']):assert url.rstrip('.') in links,url
 r['cited_lines']=','.join(map(str,cites[j]))
tab(H/'Reference_Audit.tsv',refs)
book=openpyxl.load_workbook(K/'Supplementary_Tables.xlsx',read_only=True,data_only=True)
cfg=json.loads(load(G/'logs/workbook.json'));assert len(book.sheetnames)==len(cfg)==10
table=[]
for i,(s,c) in enumerate(zip(book,cfg),1):
 v=list(s.values);assert s.title=='S'+str(i) and list(v[5][1:])==c['header']
 assert len(v)==len(c['data'])+6
 for a,b in zip(v[6:],c['data']):
  for x,y in zip(a[1:],b,strict=True):
   assert x==y or isinstance(y,float) and math.isclose(x,y,abs_tol=1e-12),(i,x,y)
 table.append([s.title,c['source'],len(c['data']),len(c['header'])])
tab(H/'Workbook_Audit.tsv',table,'sheet source records columns')
print(table)
assert all(v['embedded']=='True' for v in rows(H/'qa/fonts.tsv'))
for p in [*K.glob('*.zip'),K/'Supplementary_Tables.xlsx',K/'Supplementary_Figures.pdf']:
 assert p.stat().st_size<20000000 and sha(p)==sha(G/p.name)
for r in rows(G/'Supplementary_Figures.tsv'):assert sha(Path(r['source']))==r['sha256']
assert len(PdfReader(K/'Supplementary_Figures.pdf').pages)==12
z=zipfile.ZipFile(K/'Derived_Evidence.zip')
assert not z.testzip() and len(z.namelist())==len(set(z.namelist()))
catalog=read(G/'Catalogue.tsv')
assert len(catalog)==len(set(r['sha256'] for r in catalog))==len(z.namelist())-9
def data(name):return list(csv.DictReader(io.StringIO(z.read(name).decode('utf8')),delimiter='\t'))
fields=defaultdict(list)
for r in data('Fields.tsv'):fields[r['file']].append(r['field'])
for r in catalog:
 p=r['file'];buf=z.read(p);assert hashlib.sha256(buf).hexdigest()==r['sha256']
 if p.endswith('.tsv'):
  assert buf.split(b'\n',1)[0].decode().split('\t')==fields[p]
  assert buf.count(b'\n')==int(r['records'])+1,p
  assert not re.search(rb'[\t\n][ACGTN]{38,}[\t\n]',buf)
assert z.read('verify_evidence.py')==(G/'verify_evidence.py').read_bytes()
for p in z.namelist():
 if p.startswith('checks/'):assert z.read(p)==(S/p[7:]).read_bytes()
op=zipfile.ZipFile(K/'Opportunity_Set.zip')
assert not op.testzip() and hashlib.sha256(op.read('Opportunity_Set.tsv')).hexdigest()==sha(D/'Opportunity_Set.tsv')
for p in (G/'Source').glob('*.tsv'):
 matches=[r['file'] for r in catalog if r['file'].endswith('/'+p.name)] if p.name!='F6A.tsv' else ['S9/Family_Count_Sensitivity.tsv']
 assert len(matches)==1 and z.read(matches[0])==p.read_bytes(),p
members=data('S1/Members.tsv');ids={v['gene_id']:v for v in members}
assert len(ids)==len(members)==393
def fig(n):return read(G/'Source'/('F'+n+'.tsv'))
for r in fig('1A'):
 vals=[v for v in members if r['reference'] in ['All',v['species_id']] and r['family'] in ['All',v['SDR_family']]]
 assert len(vals)==int(r['provisional']) and sum(v['strict_comparison']=='True' for v in vals)==int(r['strict'])
for ln in main.splitlines():
 if ln.startswith('| *') and not ln.startswith('| **'):
  ref=re.search(r'\((\w+)\)',ln)[1];v=[r for r in members if r['species_id']==ref and r['strict_comparison']=='True']
  assert all(r['annotation_version'] in ln and r['assembly_version'] in ln for r in v)
  assert [int(x) for x in ln.split('|')[2:7]]==[sum(r['SDR_family']==f for r in v) for f in fam]+[len(v)]
genes=set(re.findall(r'(?:TraesCS\w+|TRIDC\w+|AET\d\w+|TuG1812\w+\.01)',head))
assert genes<=ids.keys(),genes-ids.keys()
assert len(fig('2A'))==78
for r in fig('2A'):
 v=ids[r['gene']];assert v['start']==r['left'] and v['end']==r['right'] and v['chromosome']==r['chr']
st=[]
def check(label,raw,other,pairs,key):
 a=read(raw);b={tuple(r[k] for k in key.split()):r for r in other};assert len(a)==len(b),(label,len(a),len(b))
 for r in a:
  v=b[tuple(r[k] for k in key.split())]
  for c in pairs.split():
   i,j=c.split(':') if ':' in c else [c,c]
   assert r[i]==v[j] or math.isclose(float(r[i]),float(v[j]),abs_tol=1e-12),(label,i,r[i],v[j])
  st.append([label,raw.as_posix(),json.dumps(r,ensure_ascii=False),'PASS'])
check('F2B',R/'tests.tsv',fig('2B'),'num n fraction:obs simulated_mean:mean p holm seed','family mode stat')
check('F3A',R/'sensitivity.tsv',[r for r in fig('3A') if r['scenario']!='main'],'n num archived_mean:mean exceed p seed','scenario mode')
check('S7',R/'blocks.tsv',data('S7/block_bootstrap.tsv'),'blocks delta low high','mapping mode stratum')
check('F4B',R/'splits.tsv',fig('4B'),'tips:tree_n bootstrap:support strict:strict_tips extra:other_tips','tree copy')
assert sum(float(r['holm'])<.05 for r in fig('2B'))==9
for r in fig('2C'):
 assert r['holm']=='0.00032' and r['num']+'/110' in ''.join(PdfReader(K/'Figures/Figure_2.pdf').pages[0].extract_text().split())
 for k in ['obs','mean']:assert f"{float(r[k])*100:.2f}%" in head
for r in fig('3B')+read(T/'unique_blocks.tsv'):
 for k in ('delta','low','high'):assert f"{float(r[k])*100:.2f}".replace('-','−') in head
for r in rows(T/'expectations.tsv'):
 if r['family']==fam[0]:assert f"{float(r['analytic'])*100:.3f}%" in head
for r in rows(R/'loci.tsv'):
 v=[k for k in fig('5A') if k['gene']==r['gene']]
 assert r['gene'] in head and {k['track'].split()[1] for k in v if k['track'].endswith(' aa')}=={r['annotated_aa'],r['candidate_aa']}
 for key,agg in [('start',min),('end',max)]:assert int(r[key])==agg(int(k[key]) for k in v if k['track'].startswith('候选'))
 if r['v6_record']!='NA':
  for key,agg in [('start',min),('end',max)]:assert int(r['v6_'+key])==agg(int(k[key]) for k in v if k['track']=='v6 DNA')
  assert r['v6_record'] in head and all(format(int(r[k]),',') in head for k in ['v6_start','v6_end','span_bp'])
for r in fig('6A'):
 assert r['SDR368C']+' of '+r['four_families'] in head
 assert sum(int(r[k]) for k in 'Ta Td Tdic Tu Aet Hv Sc'.split())==int(r['SDR368C'])==len(set(r['members'].split(',')))
for p in [T/'expectations.tsv',T/'unique_blocks.tsv',T/'additional_tip.tsv',T/'competition.tsv',R/'loci.tsv',G/'Source/F6A.tsv',G/'Source/F6B.tsv']:
 for r in rows(p):st.append(['supplement',p.as_posix(),json.dumps(r,ensure_ascii=False),'MATCH'])
tab(H/'Statistics_Audit.tsv',st,'target source record result')
figs=[]
for i in range(1,7):
 p=K/'Figures'/f'Figure_{i}.pdf'
 assert p.stat().st_size<10000000 and sha(p)==sha(G/'Figures'/p.name)
 pp=PdfReader(p).pages[0];im=Image.open(p.with_suffix('.png') if p.with_suffix('.png').exists() else G/'Figures'/f'Figure_{i}.png')
 assert im.info['dpi'][0]>470 and et.parse(G/'Figures'/f'Figure_{i}.svg').getroot().tag.endswith('svg')
 q=next(s for s in main.splitlines() if s.startswith(f'**Fig. {i}.'))
 title,body=q[2:].split('**')
 assert len(title.split())-2<=15 and len(body.split())<=300 and f'Fig. {i}' in head
 figs.append([i,title,','.join(v.name for v in sorted((G/'Source').glob('F'+str(i)+'*.tsv'))),p.stat().st_size,round(float(pp.mediabox.height)/float(pp.mediabox.width)*170,1),round(im.info['dpi'][0]),len(body.split()),sha(p)])
tab(H/'Figure_Audit.tsv',figs,'figure title panels bytes height_at_170mm png_dpi legend_words pdf_sha256')
abstract=head.split('## Abstract')[1].split('**Keywords')[0]
assert len(abstract.split())<=350
print('abstract',len(abstract.split()),'body',len(head.split('## Background')[1].split('## List of abbreviations')[0].split()),'tables',len(catalog),'stat',len(st),'ids',len(genes),'authors',main.count('AUTHOR CONFIRMATION REQUIRED'))
