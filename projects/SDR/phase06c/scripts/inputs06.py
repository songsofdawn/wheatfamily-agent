from base import *
import platform,importlib.metadata as meta,datetime,shutil
def cmd(*args):return subprocess.check_output(args,encoding='utf8').strip()
def info(f):return dict(path=f.as_posix(),bytes=f.stat().st_size,sha256=sha(f))
def check(path):
 for r in rows(path):
  f=Path(r['path']);assert f.stat().st_size==int(r['bytes']) and sha(f)==r['sha256'],f
def baseline():
 head=cmd('git','rev-parse','HEAD');remote=cmd('git','ls-remote','origin','refs/heads/main').split()[0]
 assert head==remote==cmd('git','rev-parse','origin/main')=='8a2d68bf5714a27ab833d254e5567f35299c8954'
 assert not cmd('git','status','--porcelain','--','.',':(exclude)projects/SDR/phase06c')
 assert not cmd('git','diff','--cached','--name-only')
 return dict(head=head,remote=remote,branch=cmd('git','branch','--show-current'),status=cmd('git','status','--short','--branch'))
def make():
 entries={}
 for file in [A/'input_manifest.tsv',A/'sha256_manifest.tsv']:
  for r in rows(file):
   f=Path(r['path']);entries[f]=('06A关联证据或历史保护校验',r['sha256'])
  entries[file]=('06A清单','')
 for f in [Path('AGENTS.md'),Path('PROJECT_CONTEXT.md'),Path('database/metadata/genome_catalog.json'),S/'phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv',S/'phase04d/01_methods/replayed/seven_species_collinearity.tsv',B/'strict_comparison_set.tsv',B/'provisional_accepted_set.tsv',B/'dataset_membership_audit.tsv',S/'phase02c/benchmark/hard_negative_panel.tsv',F/'Ta.faa',F/'windows.fa',*[dna(sp,t) for sp in ('Aet','Tdic') for t in ['cdna','genome','gff3','protein','cds']],*[S/'phase04e'/name for name in ('reference_panel_v2.fasta','reference_panel_v2.tsv','calibration_comparison.tsv','architecture_confusion_matrix.tsv','calibrate.py')]]:
  entries.setdefault(f,('本轮直接输入',''))
 for d in ['phase03b1','phase03b2','phase02c/scripts','phase02b/scripts','phase02/scripts']:
  for f in (S/d).glob('*.py'):entries.setdefault(f,('规则相关源码',''))
 for d in ['scripts/families','scripts','projects/SDR/phase03b1/config']:
  for f in Path(d).glob('*'):
   if f.is_file() and (f.suffix=='.py' or d.endswith('config')):entries.setdefault(f,('引擎及配置',''))
 for name,key in [('hmm_model_policy','sha256'),('pfam_versions','local_sha256')]:
  for r in rows(S/f'phase03b1/config/{name}.tsv'):
   if r['path']!='NA':entries[Path(r['path'])]=('冻结模型',r[key])
 access=[]
 for f in sorted((P/'logs').glob('*.json')):
  x=json.loads(f.read_bytes());v=C/x['name']
  if v.exists():entries[v]=('外部响应含失败及截断',x.get('sha256',''))
  access.append(dict(file=x['name'],url=x['url'],time=x['time'],status=x.get('status','NA'),range=x.get('content_range','NA'),result=x['result'],bytes=v.stat().st_size if v.exists() else 0,sha256=sha(v) if v.exists() else 'NA',error=x.get('error','NA')))
 save('resources/access.tsv',access)
 query=[]
 for f in sorted(C.glob('paper*')):
  t=json.loads(f.read_bytes());query.append(dict(file=f.name,query=t['request']['queryString'],hits=t['hitCount'],limit='仅检索可发现性，不能排除补件、别名和未收录研究'))
 save('resources/queries.tsv',query)
 table=[]
 for f,(role,h) in sorted(entries.items()):
  q=info(f);assert not h or h==q['sha256'],(str(f),h,q['sha256'])
  table.append(dict(**q,role=role,verified='与既有指纹相符' if h else '本地记录'))
 save('input_manifest.tsv',table)
 print('输入条目',len(table))
 shutil.copyfile(C/'replay/blast_commands.json',P/'resources/blast_commands.json')
 sys.path.insert(0,str(C/'packages'))
 runtime=dict(time=datetime.datetime.now().astimezone().isoformat(),git=baseline(),python=platform.python_version(),packages={name:meta.version(name) for name in ['numpy','matplotlib','biopython','pyhmmer','pyahocorasick','pypdf','pyyaml']},fetch_environment=cmd('python','-c','import requests,sys;print(sys.version,requests.__version__)'),powershell=cmd('pwsh','-NoProfile','-Command','$PSVersionTable.PSVersion.ToString()'),blast=cmd('.venv/phase02/blast/ncbi-blast-2.17.0+/bin/blastp.exe','-version'),commands='logs/commands.md',profile='Protocol.md',network='resources/access.tsv',seed='确定性局部比对和前缀抽取，不使用随机抽样',input_manifest=sha(P/'input_manifest.tsv'))
 (P/'run_manifest.json').write_text(json.dumps(runtime,ensure_ascii=False,indent=2),encoding='utf8')
if __name__=='__main__':make()

