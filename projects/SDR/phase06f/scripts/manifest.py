from common import *
import platform,importlib.metadata as md
tracked=set(git('ls-tree','-r','--name-only',base).splitlines())
inputs=defaultdict(set)
def add(p,k):
 p=Path(p)
 if F in p.parents:return
 assert p.is_file(),p
 inputs[p].add(k)
for r in rows(E/'input_manifest.tsv'):add(r['path'],'上游证据')
for d in (V,V.parent/'review',A,C,U,D,E):
 add(d/'sha256_manifest.tsv','历史清单')
 for r in rows(d/'sha256_manifest.tsv'):add(r['path'],'历史完整性核验')
for t in [L/'reading.tsv',Z/'catalogue.tsv',F/'figures/supplementary/index.tsv']:
 for r in rows(t):
  for k in ['path','copied_from','source']:
   if k in r:add(r[k],'直接输入')
for r in rows(E/'Final_Claim_Traceability.tsv'):
 for p in r['evidence'].split(';'):add(p,'主张')
for p in [D/'cache/PMC13746720',A/'cache/aws2',A/'literature/evidence.tsv',B/'domain_hits.tsv']:add(p,'直接输入')
tab(F/'input_manifest.tsv',[[p.as_posix(),p.stat().st_size,sha(p),p.as_posix() in tracked,' / '.join(sorted(inputs[p]))] for p in sorted(inputs)],'path bytes sha256 tracked_at_base role')
gitdata={'base':base,'head':git('rev-parse','HEAD'),'origin_main':git('rev-parse','origin/main'),'remote_main':git('ls-remote','origin','refs/heads/main').split()[0],'worktree':git('status','--short'),'staged':git('diff','--cached','--name-only'),'tracked_diff':git('diff','--name-only')}
assert set(list(gitdata.values())[:4])=={base}
assert not gitdata['tracked_diff'] and not gitdata['staged']
save(L/'git.json',json.dumps(gitdata,indent=2))
b=Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies'
versions={k:md.version(k) for k in ['biopython','numpy','matplotlib','openpyxl','pypdf','pillow']}
versions.update(python=platform.python_version(),Word='16.0',system=platform.platform(),node=subprocess.check_output([b/'node/bin/node.exe','--version']).decode().strip(),artifact_tool=json.loads((b/'node/node_modules/@oai/artifact-tool/package.json').read_text(encoding='utf8'))['version'],poppler=subprocess.run(['pdftoppm','-v'],capture_output=True,text=True).stderr.splitlines()[0])
versions['documents']=json.loads(subprocess.check_output([b/'python/python.exe','-c',"import importlib.metadata as m,platform,json;print(json.dumps(dict(python=platform.python_version(),**{k:m.version(k) for k in ['python-docx','pypdf','pillow','openpyxl']})))"]))
commands=(F/'Reproduction_Guide.md').read_text(encoding='utf8').split('~~~powershell')[1].split('~~~')[0].strip().splitlines()
run=dict(date='2026-12-14',timezone='Asia/Shanghai',status='COMPLETE',scope='内部英文审阅版，投稿元数据待确认，科学机制部分未决',baseline=gitdata,versions=versions,inputs=len(inputs),commands=commands,metadata_request='scripts/fetch.py → references/crossref.json',checks=json.loads((Q/'verification.json').read_text()),simulation_check='logs/draws.tsv',manual_review='Validation_Report.md',outputs='sha256_manifest.tsv',external_release=False)
save(F/'run_manifest.json',json.dumps(run,ensure_ascii=False,indent=2))
dst=F/'sha256_manifest.tsv'
files=sorted(p for p in F.rglob('*') if p.is_file() and p!=dst)
tab(dst,[[p.as_posix(),p.stat().st_size,sha(p)] for p in files],'path bytes sha256')
assert all(sha(Path(r['path']))==r['sha256'] for r in rows(dst))
print(len(files),len(inputs),len(set(inputs)),sum(p.stat().st_size for p in files))
