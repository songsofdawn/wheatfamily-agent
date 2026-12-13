from common import *
from pypdf import PdfReader
from openpyxl import load_workbook
from zipfile import ZipFile
from xml.etree.ElementTree import fromstring
paths={Path(x) for x in ['AGENTS.md','README.md','PROJECT_CONTEXT.md','database/metadata/genome_catalog.json','database/metadata/genome_manifest.tsv','reports/Phase01_Handoff.md','reports/Phase01_Genome_Data_Report.md']}
files=subprocess.check_output(['git','ls-files','projects/SDR'],encoding='utf8').splitlines()
for f in files:
 if f.endswith('.md') and re.search('Handoff|[Vv]alidation|Report|Protocol_v0.3|phase05e/|phase05a/Phase05_Roadmap',f):paths.add(Path(f))
for folder,pattern in [('phase03b2','config/*.yaml'),('phase03b2','integration/*.tsv'),('phase03b2','datasets/*.tsv'),('phase03b2','integrate.py'),('phase02b/runs/models','B12.*'),('phase02b/runs/models','training_seeds.tsv'),('phase02c','benchmark/hmm_family_calibration.tsv'),('phase03c','scenario_summary.tsv'),('phase04/04B','*.tsv'),('phase04d/01_methods/replayed','*.tsv'),('phase04e','SDR117E*.tsv'),('phase04e','architecture_confusion_matrix.tsv'),('phase04e','breakpoint_comparison.tsv'),('phase05b/expansion','*denominators.tsv'),('phase05b/expansion','cds_reconstruction_audit.tsv'),('phase05c/full_analysis','*.tsv'),('phase05d/final_analysis','*.tsv'),('phase05a','*.tsv')]:
 paths.update((S/folder).glob(pattern))
expected={}
for f in [R.parent,R.parent/'layout',R.parent/'review',R]:
 m=f/'sha256_manifest.tsv';paths.add(m)
 for x in rows(m):expected[Path(x['path'])]=x['sha256']
paths.update(expected)
raw={Path(x['local_path']):x['local_sha256'] for x in rows('database/metadata/genome_manifest.tsv') if x['file_type'] in ('protein','cds','cdna','genome','gff3')}
for s in ('Ta','Tdic','Aet','Td','Sc','Tu','Hv'):
 for t in set(['gff3']+(['protein','cds'] if s in ('Ta','Td','Tdic','Aet') else [])+(['genome'] if s in ('Tdic','Aet') else [])+(['cdna'] if s=='Ta' else [])):paths.add(dna(s,t))
paths.update(Path('database/metadata').glob('cross_file_consistency.tsv'))
hist=[];docs=[]
for path in sorted(paths):
 value=sha(path);ref=expected.get(path,raw.get(path));status='一致' if ref==value else '不同' if ref else '本地指纹'
 hist.append(dict(path=path.as_posix(),bytes=path.stat().st_size,sha256=value,reference=ref or 'NA',verification=status))
 if path.suffix=='.md':
  lines=path.read_text(encoding='utf-8-sig').splitlines()
  docs.append(dict(path=path.as_posix(),count=len(lines),unit='行',detail=' | '.join(l[:100] for l in lines if re.search(r'^# |BLOCKED|PARTIAL|COMPLETE|通过',l))[:340] or '正文'))
 if path.suffix in ['.pdf','.docx'] and ('manuscript' in path.name or 'figures' in path.parts or path.name.startswith('Figures_')):
  if path.suffix=='.pdf':
   pdf=PdfReader(path);n=len(pdf.pages);t=' '.join(x.extract_text() for x in pdf.pages) if 'manuscript' in path.name else ''
  else:
   xml=fromstring(ZipFile(path).read('word/document.xml'));n=len(xml.findall('.//{*}p'));t=''.join(x.text or '' for x in xml.findall('.//{*}t'))
  docs.append(dict(path=path.as_posix(),count=n,unit='页' if path.suffix=='.pdf' else '段',detail=','.join(x for x in ['SDR114C','SDR117E','SDR368C','TRIDC4AG058480','650,758,562','overlap with the published'] if x in t) or '图页结构'))
 if path.suffix=='.xlsx':
  w=load_workbook(path,read_only=True)
  for sh in w:docs.append(dict(path=path.as_posix(),count=sum(1 for r in sh.values),unit='行含表头',detail=sh.title))
  w.close()
save('validation/documents.tsv',docs);save('validation/history.tsv',hist)
print('清单历史文件',len(expected),len(paths),collections.Counter(x['verification'] for x in hist),flush=True)
print([x['path'] for x in hist if x['verification']=='不同'][:10])
