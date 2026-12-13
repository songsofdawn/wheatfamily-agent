"""只读核验直接输入和历史指纹，结果按路径去重。"""
from base import *
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

@lru_cache(None)
def digest(f):
 return dict(path=f.as_posix(),bytes=f.stat().st_size,sha256=sha(f))

def collect(d):
 locked(d)
 expected={}; roles={}
 def add(f,role='直接输入',h=None):
  f=Path(f)
  if h:
   assert expected.setdefault(f,h)==h,f
  roles[f]=role
 if d==P:
  for parent in [A,V]:
   for name in ['input_manifest.tsv','sha256_manifest.tsv']:
    f=parent/name
    for x in rows(f):add(x['path'],'历史关联或保护校验',x['sha256'])
    add(f,'历史清单')
  for sp in species:
   for kind in ['genome','cds','gff3','protein']:add(dna(sp,kind))
  for f in [M/'seven_species_collinearity.tsv',S/'phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv',S/'phase03b1/config/hmm_model_policy.tsv',S/'phase02b/runs/models/B10.hmm',A/'cache/long1',A/'cache/jagger',A/'audits/local_recheck.tsv',V/'Evidence_Grade_Matrix.tsv']:add(f)
  for f in ['mafft/mafft-win/mafft.bat','iqtree2/iqtree-2.4.0-Windows/bin/iqtree2.exe','blast/ncbi-blast-2.17.0+/bin/blastp.exe','blast/ncbi-blast-2.17.0+/bin/tblastn.exe']:add(Path('.venv/phase02')/f,'软件入口')
 else:
  for f in [P/'scripts/base.py',P/'scripts/inputs.py',P/'scripts/validate.py',P/'config.json',P/'protocol.sha256',P/'Protocol.md',A/'sha256_manifest.tsv',V/'sha256_manifest.tsv',A/'Annotation_Recovery_Pilot.tsv',A/'cache/windows.fa',V/'cache/nt.zip',V/'cache/workflow',V/'Assembly_Crosswalk.tsv',dna('Tdic','cdna')]:add(f)
  for i in range(3):add(A/f'cache/nt{i}.zip')
  for name in ['samples.tsv','reconstructed.fna','nt_models.tsv','offset_test.tsv','segment_offsets.tsv']:add(V/'data'/name)
  for r in rows(V/'data/samples.tsv'):
   if r['species']!='Tdic' or not int(r['actual_reads']):continue
   k=r['run_accession'];first=r['sampled']=='R1'
   add(V/'cache'/(k+('.gz' if first else '.mate')))
   if first and (f:=V/'cache'/(k+'.cont')).exists():add(f)
  for f in (V/'cache/packages').glob('ahocorasick*.pyd'):add(f,'软件')
 for f in ['AGENTS.md','PROJECT_CONTEXT.md','database/metadata/genome_catalog.json',B/'dataset_membership_audit.tsv',B/'strict_comparison_set.tsv',B/'provisional_accepted_set.tsv',A/'audits/clusters.tsv',S/'phase05b/expansion/chromosome_denominators.tsv']:add(f,'公共依赖')
 for f in (d/'logs').glob('*.json'):
  x=json.loads(f.read_bytes())
  if x.get('sha256'):add(d/'cache'/x['name'],'网络响应，状态与用途见回执',x['sha256'])
 def verify(f):
  r=digest(f)
  assert f not in expected or r['sha256']==expected[f],f
  return dict(**r,role=roles[f],check='与记录相符' if f in expected else '本次实测')
 with ThreadPoolExecutor(3) as pool:
  result=list(pool.map(verify,sorted(roles,key=lambda f:f.as_posix())))
 save(d.resolve()/'input_manifest.tsv',result)
 print(d,len(result),len(expected),sum(x['bytes'] for x in result),flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('请启用断言')
 for d in [P,Z]:
  if not sys.argv[1:] or d.name in sys.argv[1:]:collect(d)
