"""Read-only by default. Use --seal only to assemble the local revision."""
from pathlib import Path
import hashlib,sys,subprocess as sp,csv,json,zipfile,platform,os,re,xml.etree.ElementTree as ET
from datetime import datetime,timezone,timedelta
from collections import Counter
from importlib.metadata import version
from docx import Document
from pypdf import PdfReader
from PIL import Image
U=Path(__file__).resolve().parents[1];E=U.parent;A=E/'review';L=E/'layout';D=E.parent;R=U.parents[3];O=U/'supplement/revision';Q=U/'qa';M=U/'manuscript'
BASE='4b1274f5015ec7d5e0c25594757f9f21b65897e7'
def read(p):
 with p.open(encoding='utf-8-sig',newline='')as f:
  z=list(csv.DictReader(f,delimiter='\t'));assert z and all(None not in r and None not in r.values() for r in z),p
  return z
def text(p):return p.read_text(encoding='utf-8-sig')
def rel(p):return p.relative_to(R).as_posix()
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def git(*a):return sp.check_output(['git',*a],cwd=R).decode().strip()
def put(p,cols,data):
 with p.open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(data)
def outfiles():return sorted(p for p in U.rglob('*')if p.is_file()and p!=U/'sha256_manifest.tsv'and not p.is_relative_to(Q/'mpl') and '__pycache__'not in p.parts)
def stamp(p):return [rel(p),p.stat().st_size,sha(p)]
def check_manifest(f):
 for x in read(f):
  p=R/x['path'];assert int(x['bytes'])==p.stat().st_size and sha(p)==x['sha256'],x['path']
def audit():
 issues={r['id']:r for r in read(A/'Review_Issue_Register.tsv')};resp=read(U/'Review_Response_Register.tsv')
 assert len(resp)==25 and {x['id']for x in resp}==set(issues)
 assert Counter(x['priority']for x in resp)=={'P1':12,'P2':11,'P3':2}
 m=text(M/'manuscript_revised.md');lines=m.splitlines()
 for x in resp:
  assert all(x.values())and x['original_problem']==issues[x['id']]['problem']and x['result'].startswith('通过')
  assert x['status'] in ['已明确限制并降级','已修订解决']
  for k in x['evidence_and_code'].split(';'):assert (U/k).exists(),k
  assert '## '+x['id']+' 'in text(U/'Response_to_Reviewers.md')
  if x['revised_location'].startswith('L'):
   for n in re.findall('[0-9]+',x['revised_location'].split('；')[0]):assert lines[int(n)-1].strip(),x['id']
 claims=read(U/'Revised_Claim_Traceability.tsv')
 assert len(claims)==len({r['claim_id']for r in claims})==37
 for x in claims:
  if x['lines']=='NA':continue
  assert x['revised_text']==' '.join(lines[int(i)-1] for i in x['lines'].split(','))
  assert set(x['issue_ids'].split())<=issues.keys()
 print('回复与主张',len(resp),len(claims))
 for p in [*U.glob('*.md'),*M.glob('*.md'),U/'supplement/README.md',O/'README.md',U/'references/README.md']:
  for x in re.findall(r'\]\(([^)]+)\)',text(p)):
   if not x.startswith('http') and Path(x).name not in ('sha256_manifest.tsv','run_manifest.json','input_manifest.tsv'):assert (p.parent/x).exists(),(p.name,x)
 assert 'BLOCKED' not in m and 'segmental comparison'not in m and 'Both configurations coexisted'not in m
 for s in ['125 candidate edges','123 local','54 were local','31 of 44','176 distinct','8,247','6,044','3,445','4,489','9,880,673','L014 and L055','L026, L064, L091 and L080','0.00507','0.00895','179 reciprocal','39/95','unresolved','tetraploid wheat lineage']:assert s in m,s
 refs=m.split('## References')[1].split('## Supplementary')[0]
 assert re.findall(r'^(\d+)\. ',refs,re.M)==list(map(str,range(1,33)))
 cite=set()
 for s in re.findall(r'\[([0-9,–]+)\]',m.split('## References')[0]):
  for a in s.split(','):
   g=list(map(int,a.split('–')));cite.update(range(g[0],g[-1]+1))
 assert cite==set(range(1,33)),cite
 for r in read(U/'references/added.tsv'):
  assert r['doi']==json.loads(text(A/'literature'/(r['review_id']+'.json')))['DOI']and r['doi']in refs
 doc=Document(M/'manuscript_revised.docx')
 assert len(doc.tables)==2 and len(doc.inline_shapes)==5
 links={x.target_ref for x in doc.part.rels.values() if x.is_external}
 assert set(re.findall(r'\]\((https?://[^)]+)\)',m))<=links
 with zipfile.ZipFile(M/'manuscript_revised.docx')as z:
  assert not z.testzip()
  media={hashlib.sha256(z.read(p)).hexdigest()for p in z.namelist()if p.startswith('word/media/')}
  assert media=={sha(U/f'figures/main/Figure_{k}.png')for k in range(1,6)}
 pdf=PdfReader(M/'manuscript_revised.pdf');assert len(pdf.pages)==17
 for i,p in enumerate(pdf.pages,1):
  txt=p.extract_text();assert len(txt)>250 and '\ufffd'not in txt and (Q/f'page-{i:02}.png').exists()
  if i>=13:assert 'Figure '+str(i-12)+'.'in txt and len(p.images)>=1,i
 assert len(PdfReader(U/'supplement/Figures_S1-S10.pdf').pages)==13
 assert len(list(Q.glob('page-*.png')))==17
 for r in read(U/'figure_index_final.tsv'):
  assert all((U/r[k]).is_file() for k in ['PDF','SVG','PNG','drawing','evidence'])
  ET.parse(U/r['SVG']);assert len(PdfReader(U/r['PDF']).pages)==1
  with Image.open(U/r['PNG'])as im:im.verify()
  if r['figure']in '1 2 5 S1 S3 S5 S7'.split():
   for k in ('PDF','SVG','PNG'):assert sha(L/r[k])==sha(U/r[k])
  elif r['figure'] in ('S2A','S2C','S2D'):assert sha(L/r['PNG'])==sha(U/r['PNG'])
  else:assert sha(L/r['PNG'])!=sha(U/r['PNG']),r['figure']
 for j in (U/'figure_data').glob('*.json'):
  for k,v in json.loads(text(j))['sources'].items():assert sha(U/'figure_data'/k)==sha(R/v)
 print('版面和引用',len(doc.tables),len(links),len(pdf.pages))
 for r in read(U/'supplement/index.tsv'):
  p=U/'supplement'/r['file'];assert sha(p)==r['file_sha256']==sha(L/'supplement'/r['file'])
 assert len(read(U/'supplement/index.tsv'))==131
 assert sha(U/'supplement/Tables_S1-S9.xlsx')==sha(L/'supplement/Tables_S1-S9.xlsx')
 z=read(O/'edge_interpretation.tsv');local=[x for x in z if x['revised_class']=='local']
 assert len(z)==125 and len(local)==123 and {x['pair_id']for x in z if x not in local}=={'P1995','P2652'}
 assert Counter(x['local_cluster']for x in local if x['family']=='SDR114C').most_common(3)[0][1]==15
 assert sum('high_dS'in r['formal_exclusion']for r in z)==58
 assert len([r for r in local if r['formal_rate']=='True'])==54
 assert len({r['local_cluster']for r in local if r['formal_rate']=='True'})==31
 assert [r['tip_id']for r in read(O/'leaf_key.tsv')if int(r['display_row']) in (51,52,55,56,57,58)]=='L014 L055 L026 L064 L091 L080'.split()
 assert Counter(r['supported_side']for r in read(O/'splits.tsv'))=={'L014;L055':7,'L026;L064;L080;L091':7}
 assert len(read(O/'Ta117E.tsv'))==41 and all(x['status']=='unresolved'for x in read(O/'Ta117E.tsv'))
 assert len(read(O/'conflicts.tsv'))==6 and len(read(O/'chromosome_peaks.tsv'))==5
 assert len(read(O/'downgraded.tsv'))==7 and sum(x['same_set']=='True'for x in read(O/'triad_crosswalk.tsv'))==10
 assert [r['distinct_loci']for r in read(O/'slots.tsv')]==['143','33','176']
 assert [len(read(O/('intervals_'+w+'.tsv')))for w in ['2000','1000']]==[6044,3445]
 assert len(read(O/'dual_domains.tsv'))==157 and sum(x['family_architecture_pass']=='1'for x in read(O/'dual_domains.tsv'))==156
 tests=read(Q/'release_test.tsv');assert len(tests)==4 and all(r['commit']==BASE and '校验失败'in r['negative_test']and r['restored']=='恢复原字节' for r in tests)
 assert len(read(U/'release_fingerprints.tsv'))==842
 print('表、图、发布测试通过')
def seal():
 assert git('rev-parse','HEAD')==git('ls-remote','origin','refs/heads/main').split()[0]==BASE
 assert not git('status','--porcelain','--untracked-files=all','--','.',':(exclude)'+rel(U))
 assert not git('diff','--cached','--name-only')
 inputs={}
 for f in [A/'input_manifest.tsv',E/'sha256_manifest.tsv',L/'sha256_manifest.tsv',A/'sha256_manifest.tsv']:
  check_manifest(f)
  for r in read(f):inputs[r['path']]='上游逐字节比对'
  inputs[rel(f)]='清单来源'
 for r in read(U/'supplement/index.tsv'):inputs[r['source']]='冻结表原始来源'
 for p in [D/'phase03b2/reports/Triticeae_Integration_Report.md',D/'phase03b2/reports/Phase03B2_Report.md',D/'phase03b2/evidence.py',E/'supplement/sources.tsv',U/'references/shi_access.tsv',U/'references/search_log.json']:
  inputs[rel(p)]='方法与查证'
 for j in (U/'figure_data').glob('*.json'):
  for v in json.loads(text(j))['sources'].values():inputs[v]='作图来源'
 put(U/'input_manifest.tsv','path bytes sha256 role',[[*stamp(R/k),v]for k,v in sorted(inputs.items())])
 print('输入',len(inputs))
if __name__=='__main__':
 audit()
 if '--check' in sys.argv:sys.exit()
 if '--seal' in sys.argv:seal()

 if '--seal' in sys.argv:
  builds=[('python','tables.py'),('& $v','figures.py'),('python','manuscript.py'),('& $p','compose.py'),('ps','export.ps1'),('& $p','pages.py'),('python','release_test.py'),('python','responses.py'),('& $p','validate.py --seal'),('& $p','validate.py')]
  commands=[(pr+' -B -X utf8 ' if pr!='ps' else '& ')+rel(U)+'/scripts/'+name for pr,name in builds]
  record={'phase':'05E-3B','status':'COMPLETE','timestamp':datetime.now(timezone(timedelta(hours=8))).isoformat(),'timezone':'Asia/Shanghai','analysis_commit':'b47783203f023b82e1a64482fa4135d3b8f42e04','layout_commit':'047c2016188162e8a37fbb077717c652a224d85e','review_commit':BASE,'revision_id':'05E-3B-local-r1','commit_or_push':False,'cwd':'repository root','start':'本地及远端 main 均为第26次提交，工作树干净','finish':'仅 revision/ 新增，未暂存','software':{'platform':platform.platform(),'git':git('--version'),'python':sp.check_output(['python','--version']).decode().strip(),'composition':{'python':sys.version.split()[0],**{k:version(k)for k in ['python-docx','pypdf','Pillow']}},'plotting':sp.check_output([str(R/'.venv/phase02/Scripts/python.exe'),'-B','-c','import platform,matplotlib,Bio,numpy,PIL;print(platform.python_version(),matplotlib.__version__,Bio.__version__,numpy.__version__,PIL.__version__)']).decode().strip().split(),'plotting_order':['Python','matplotlib','Biopython','numpy','Pillow'],'Word':'16.0','pdftoppm':'26.11.0'},'variables':{'$p':'$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe','$v':'.venv/phase02/Scripts/python.exe'},'commands':commands,'optional_network_retrieval':'python -B -X utf8 '+rel(U)+'/scripts/search.py','preflight':['git status --short --branch --untracked-files=all','git rev-parse HEAD','git ls-remote origin refs/heads/main'],'parameters':{'seed':501,'dpi':[320,300],'page_review_dpi':87,'data':'冻结 S1–S9 和 05E-3A 核算表，修订副本独立叠加','family_unit':'参考加基因座，严格嵌套于核心暂定','edges':'局部按连通簇，跨染色体仅描述','rates':'沿用 S5，分估计、主比对、合格，主文方法给定数值','expression':'基因均值，1 TPM，SD 描述性','motif':'按窗、座、基因组两端坐标去重','GO':'按参考、队列、域和唯一基因','release':'842 项独立稀疏检出，限文本 CRLF 转 LF，二进制逐字节，文本与 PDF 负对照'},'qa':{'pages':17,'main':5,'supplemental':10,'redrawn':['3','4','S2B','S4','S6','S8','S9','S10'],'original_supplement_files':131,'revised_tables':len(list(O.glob('*.tsv'))),'issues':[0,12,11,2],'open':'Shi 2018 成员对应未决，见 references/README.md'},'input_manifest':'input_manifest.tsv','outputs':'sha256_manifest.tsv','excluded':['sha256_manifest.tsv','qa/mpl/','__pycache__/']}
  (U/'run_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
  for f in ['Phase05E_3B_Report.md','Phase05E_3B_Handoff.md','Validation_Report.md','Response_to_Reviewers.md','Scientific_Change_Log.md']:
   assert (U/f).stat().st_size>600,f
  put(U/'sha256_manifest.tsv','path bytes sha256',[stamp(p) for p in outfiles()])
 for path in U.glob('*.md'):
  for target in re.findall(r'\]\(([^)]+)\)',text(path)):
   if not target.startswith('http'):assert (path.parent/target).exists(),target
 assert [r['path']for r in read(U/'sha256_manifest.tsv')]==[rel(p)for p in outfiles()]
 check_manifest(U/'sha256_manifest.tsv')
 print('已验证修订成果',len(outfiles()))
 if '--inputs'in sys.argv or '--seal'in sys.argv:
  check_manifest(U/'input_manifest.tsv')
  print('已验证现场输入',len(read(U/'input_manifest.tsv')))
