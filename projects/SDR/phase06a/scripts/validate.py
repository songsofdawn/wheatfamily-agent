from common import *
import datetime,importlib.metadata,platform
def cmd(*a):return subprocess.check_output(a,encoding='utf8').strip()
def file_info(f):return dict(path=f.as_posix(),bytes=f.stat().st_size,sha256=sha(f))
def check_list(path):
 data=rows(path)
 for x in data:
  f=Path(x['path']); assert f.stat().st_size==int(x['bytes']) and sha(f)==x['sha256'],str(f)
 print('逐件校验通过',path,len(data))
def verify():
 check_list(P/'sha256_manifest.tsv');check_list(P/'input_manifest.tsv')
if '--seal' not in sys.argv:
 verify();sys.exit(0)
head=cmd('git','rev-parse','HEAD');remote=cmd('git','ls-remote','origin','refs/heads/main').split()[0]
assert head==remote==cmd('git','rev-parse','origin/main')=='2f4c6daa80ffa38f563f10aec3454b6d172029c1'
status=cmd('git','status','--short','--branch')
assert not cmd('git','status','--porcelain','--','.',':(exclude)projects/SDR/phase06a')
assert not cmd('git','diff','--cached','--name-only')
print(status)
assert all(x['verification']!='不同' for x in rows(P/'validation/history.tsv'))
inputs=[dict(path=x['path'],bytes=x['bytes'],sha256=x['sha256'],source='本地历史',check=x['verification']) for x in rows(P/'validation/history.tsv')]
inputs.extend(dict(**x,source='冻结原始HMM命中',check='本地指纹') for x in rows(P/'validation/hmm_inputs.tsv'))
for r in rows(P/'resources/access.tsv'):
 if r['sha256']!='NA':
  f=C/r['file'];assert sha(f)==r['sha256']
  inputs.append(dict(**file_info(f),source=r['url'],check='响应快照，非空不等于可用'))
for f in [S/'phase04e/runs/catalog/SvevoGrainGenes.txt',S/'phase04e/SDR460A_Rule_Consistency_Report.md',S/'phase04e/architecture_confusion_matrix.tsv']:
 if not any(r['path']==f.as_posix() for r in inputs):inputs.append(dict(**file_info(f),source='本地补核',check='本地指纹'))
assert len(set(x['path'] for x in inputs))==len(inputs)
save('input_manifest.tsv',inputs)
for f in P.rglob('*.tsv'):
 if C in f.parents:continue
 d=rows(f);assert d and all(None not in x and None not in x.values() for x in d),str(f)
def table(f):return rows(P/(f+'.tsv'))
checks=[]
def test(label,condition,detail):
 assert condition,label
 checks.append(dict(item=label,result='PASS',detail=detail))
test('冻结统计',len(core)==393 and len(strict)==316 and len(allp)==2547 and len(members)==5291,collections.Counter(x['SDR_family'] for x in strict))
test('评审矩阵',[r['编号'] for r in table('Reviewer_Issue_Matrix')]==['R%02d'%i for i in range(1,15)] and all((P/r['证据路径']).is_file() for r in table('Reviewer_Issue_Matrix')),'R01–14均有证据路径')
test('竞争假说',len(table('Scientific_Question_and_Hypothesis_Matrix'))==10,'三个分支')
g=table('audits/Zavitan_GFF');coords=[]
for r in table('literature/Dvorak_S1'):
 if r['number'] not in ['3378','3379','3484']:continue
 k=r['transcript'].split('.')[0]
 y=next(x for x in g if 'ID=transcript:'+r['transcript']+';' in x['attrs'])
 z=next(x for x in g if x['attrs'].startswith('ID=gene:'+k+';'))
 assert (r['start'],r['end'])==(y['start'],y['end'])
 coords.append(dict(**r,gene_start=z['start'],gene_end=z['end'],start_delta=int(r['start'])-int(z['start'])))
save('validation/block_test.tsv',coords)
a,b,c=coords
test('原表和坐标',a['start_delta']==90 and c['block']=='7' and int(c['gene_start'])-int(b['start'])==9880673 and int(b['gene_start'])-int(a['gene_end'])-1==281526,'3个转录本起止一致，焦点在夹区外')
test('旧名',len(table('prior_FAR_gene_crosswalk'))==82 and len({x['old'] for x in table('prior_FAR_gene_crosswalk')[:41]})==41,'两方向各41')
test('独立对照',len(table('pilot/legacy_summary'))==18 and len(table('pilot/legacy_reverse'))==52,'Ta8 Aet10')
test('近缘检索',len({x['qseqid'] for x in table('pilot/spel_hits')})==6 and table('pilot/spel_reverse')[0]['sseqid'].startswith('TraesCS7D'),'保留竞争')
u=table('audits/SDR460A')
test('冻结排除',len({x['gene'] for x in u})==122 and all(0<float(x['B32_hmm_coverage'])<=1 and x['far_pair']==x['core_domain_passed']=='False' for x in u),collections.Counter(x['n_exclusions'] for x in u))
z=table('Annotation_Recovery_Pilot')
test('模型',len({x['gene'] for x in z})==38 and all(x['genome_exact']=='True' for x in z),collections.Counter(x['status'] for x in z))
import ast
for x in table('pilot/ORF_check'):
 gene=x['gene'];r=next(t for t in z if t['gene']==gene);start=int(r['window_start'])
 v=dict(fa(C/'windows.fa'))[gene]
 seq=''.join(str(Seq(v[u-start:b-start+1]).reverse_complement()) if r['strand']=='-' else v[u-start:b-start+1] for u,b in ast.literal_eval(x['coordinates']))
 assert seq==dict(fa(P/'pilot/proposed.fna'))[gene] and len(Seq(seq).translate(cds=True))==int(x['aa'])
test('候选ORF',len(table('pilot/ORF_check'))==6,'按坐标再提取和CDS翻译，不判功能')
test('聚集',len(table('audits/local_recheck'))==79 and all(x['historical']==x['rank10']=='True' for x in table('audits/local_recheck')) and len(table('pilot/draws'))==14*999,'两种零模型')
test('表达',len(table('resources/read_runs'))==99 and all(int(x['windows'])==int(x['unique'])+int(x['shared']) for x in table('pilot/mappability')),'99运行，按库布局分层')
test('历史',len([x for x in table('validation/history') if x['verification']=='一致'])==778,'760份历史清单和18个官方输入')
save('validation/checks.tsv',checks)
commands=['git status --short --branch','git rev-parse HEAD origin/main','git log -2 --oneline','git rev-list --count HEAD','git remote -v','git ls-remote origin refs/heads/main','Get-PSDrive C','Get-CimInstance Win32_OperatingSystem']
commands+=['python -X utf8 projects/SDR/phase06a/scripts/fetch.py '+x.stem for x in sorted((P/'logs').glob('*.tsv'))]
commands+=['.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06a/scripts/'+x+'.py' for x in 'history extract homology expression annotation reconstruct cluster extend audit integrate'.split()]
commands+=['.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06a/scripts/validate.py --seal','.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06a/scripts/validate.py']
versions={k:importlib.metadata.version(k) for k in ['biopython','pypdf','openpyxl','pyhmmer','numpy']}
versions.update(python=platform.python_version(),fetch=cmd('python','-c','import requests,sys;print(sys.version.split()[0],requests.__version__)'),git=cmd('git','--version'))
for k in ['blastp','tblastn']:versions[k]=cmd('.venv/phase02/blast/ncbi-blast-2.17.0+/bin/'+k+'.exe','-version')
run=dict(stage='06A',delivery='COMPLETE',science='PARTIAL',end=datetime.datetime.now().astimezone().isoformat(),head=head,remote=remote,start='main...origin/main clean',end_status=status,versions=versions,commands=commands,order='按依赖整理；网络命令逐批，原时间见访问日志',layers='v0.3只读，探索结果单列',logs='logs/',outputs='sha256_manifest.tsv',inputs='input_manifest.tsv',seed=606114,draws=999,limits=['无新增全基因组','无reads下载','无历史集写入','未进入06B'])
(P/'run_manifest.json').write_text(json.dumps(run,ensure_ascii=False,indent=2),encoding='utf8')
save('sha256_manifest.tsv',[file_info(f) for f in sorted(P.rglob('*')) if f.is_file() and f!=P/'sha256_manifest.tsv' and C not in f.parents and '__pycache__' not in f.parts])
print('已登记',len(inputs),'项输入',len(checks),'项测试',len(table('sha256_manifest')),'项交付')

for f in P.glob('*.md'):
 for path in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf8')):
  if not path.startswith('http'):assert (P/path).is_file(),path
