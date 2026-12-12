"""Run at the 05E-2 baseline after checks. All writes stay inside review/."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,json,hashlib,subprocess,sys,platform,re,gzip
from datetime import datetime,timezone,timedelta
U=Path(__file__).resolve().parents[1];E=U.parent;L=E/'layout';D=E.parent;R=U.parents[3]
BASE='047c2016188162e8a37fbb077717c652a224d85e'
def cmd(*args):
 return subprocess.check_output(args,cwd=R,encoding='utf-8').strip()
def git(*args):return cmd('git',*args)
def rel(p):return p.relative_to(R).as_posix()
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='')as f:
  a=list(csv.DictReader(f,delimiter='\t'))
  assert a and all(None not in x and None not in x.values() for x in a),p
  return a
def table(name,header,data):
 with (U/name).open('w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header.split());w.writerows(data)
def fp(p):return [rel(p),p.stat().st_size,sha(p)]
def verify():
 a=rows(U/'sha256_manifest.tsv')
 assert [[x['path'],int(x['bytes']),x['sha256']]for x in a]==[fp(p) for p in outputs()]
 for x in rows(U/'input_manifest.tsv'):assert sha(R/x['path'])==x['sha256'],x['path']
 print('通过，输出文件',len(a),'输入路径',len(rows(U/'input_manifest.tsv')))
def outputs():return sorted(p for p in U.rglob('*')if p.is_file()and p!=U/'sha256_manifest.tsv')
if '--verify' in sys.argv:
 verify();sys.exit()
head=git('rev-parse','HEAD');remote=git('ls-remote','origin','refs/heads/main').split()[0]
assert head==remote==git('rev-parse','main')==BASE
assert git('rev-list','--count','HEAD')=='25'
assert git('branch','--show-current')=='main'
assert not git('status','--porcelain','--untracked-files=all','--','.',':(exclude)'+rel(U))
assert not git('diff','--check') and not git('diff','--cached','--name-only')
use=defaultdict(set);expected={}
def add(p,why):
 assert p.is_file(),p
 use[p].add(why)
must=[R/'PROJECT_CONTEXT.md',E/'manuscript.md',E/'claim_traceability.tsv',E/'Phase05E_1_Report.md']+[L/f for f in ['manuscript/manuscript_review.md','manuscript/manuscript_review.pdf','Phase05E_2_Report.md','Phase05E_2_Handoff.md','Validation_Report.md','figure_index_final.tsv','figure_legends_final.md','supplement/README.md']]
for p in must:add(p,'启动必读')
for p,n in [(E/'sha256_manifest.tsv',17),(L/'sha256_manifest.tsv',336),(L/'input_manifest.tsv',441)]:
 a=rows(p);assert len(a)==n
 add(p,'上游清单')
 for x in a:
  q=R/x['path'];add(q,'完整性对照 '+rel(p))
  if q in expected:assert expected[q]==x['sha256']
  expected[q]=x['sha256']
for f in (U/'checks/data_paths.txt').read_text(encoding='utf-8').splitlines():add(R/f,'独立数值核对')
for f in """phase02c/benchmark/hmm_family_calibration.tsv phase03b1/config/v03_execution_snapshot.yaml
phase03b2/integration/SDR_family_registry.tsv phase03b2/integration/Triticeae_SDR_gene_catalog.tsv phase03b2/integrate.py phase03b2/evidence.py
phase04/04A/pairwise_evolutionary_evidence.tsv phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv
phase04e/Handoff.md phase04e/SDR117E_Independent_Locus_Models.tsv phase04e/SDR117E_Independent_Flank_Summary.tsv
phase05b/sensitivity/orthology_group_reconciliation.tsv phase05b/sensitivity/domain_hits.tsv phase05b/expansion/family_distribution.tsv
phase05c/full_analysis/focal_Td7A_common_codon_audit.tsv
phase05d/final_analysis/functional_reference_mapping.tsv phase05d/final_analysis/functional_reference_similarity.tsv phase05d/final_analysis/kronos_focal_expression.tsv
phase05d/final_analysis/figure_data/Ta_enrichment_display.tsv phase05d/final_analysis/figures.py phase05d/final_analysis/expression.py phase05d/final_analysis/scan_motifs.py""".split():add(D/f,'方法、表或定点复核')
for p in (D/'phase04e').glob('*Wide*Anchors*.tsv'):add(p,'区段来源')
for p in (D/'phase05d/expression/public_receipts').glob('*'):
 if p.is_file():add(p,'公开数据回执组')
for x in rows(D/'phase05d/final_analysis/functional_reference_mapping.tsv'):
 for k in ['receipt','official_proteome']:add(R/x[k],'全蛋白匹配')
add(R/'database/genomes/Tdic/raw/Triticum_dicoccoides.WEWSeq_v.1.0.63.gff3.gz','同版坐标')
for p in (U/'literature').iterdir():add(p,'本阶段网络查证记录')
for p in (L/'figures').glob('*/*.pdf'):add(p,'图件检查')
bundles=rows(L/'supplement/index.tsv')
assert {x['bundle']for x in bundles}=={'S'+str(i)for i in range(1,10)}
for x in bundles:
 src=R/x['source'];dest=L/'supplement'/x['file']
 add(src,'正式补表来源比对')
 assert sha(src)==x['source_sha256']and sha(dest)==x['file_sha256'],x['file']
 b=dest.read_bytes()
 if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
 assert hashlib.sha256(b).hexdigest()==x['uncompressed_sha256'],x['file']
data=[]
for p in sorted(use):
 z=fp(p);mark='现场登记'
 if p in expected:
  assert z[2]==expected[p],p
  mark='与上游原始字节一致'
 data.append(z+[' / '.join(sorted(use[p])),mark])
table('input_manifest.tsv','path bytes sha256 scope comparison',data)
print('输入',len(data),'历史逐字节',len(expected),'正式补表',len(bundles))
issues=rows(U/'Review_Issue_Register.tsv');ids={x['id']for x in issues}
assert len(ids)==len(issues)==25 and all(all(x.values()) for x in issues)
assert Counter(x['priority']for x in issues)=={'P1':12,'P2':11,'P3':2}
assert {x['reviewer'] for x in issues}=={'R1','R2','R3','R4'}
ca=rows(U/'Claim_Evidence_Audit.tsv');fa=rows(U/'Focal_4A7A_Evidence_Audit.tsv')
assert [r['claim_id']for r in ca]==[r['claim_id']for r in rows(E/'claim_traceability.tsv')]
assert len(ca)==34 and len(fa)==9
for x in ca+fa:assert set(x['issue_ids'].split())<=ids|{'NA'}
lit=rows(U/'Literature_Comparison.tsv');queries=rows(U/'literature/queries.tsv')
assert len(queries)==53 and len({x['DOI']for x in lit})==16
for x in lit:
 j=json.loads((U/'literature'/(x['id']+'.json')).read_text(encoding='utf-8'))
 assert x['DOI']==j['DOI']and set(x['query_ids'].split(','))<={r['query_id']for r in queries},x
for p in U.rglob('*.tsv'):rows(p)
c=json.loads((U/'checks/counts.json').read_text())
assert c['slots'][:2]==[179,176] and c['triads']==[12,15,10,10] and c['local rates'][:2]==[54,31]
assert c['filter A_priority'][:4]==[394,336,380,288] and c['filter B'][:4]==[125,112,117,56]
assert c['GO']==[38977,26,61,0]and c['KEGG']==[655,4,18,0] and c['checkout']==[441,113,113]
assert c['motif 2000'][:2]==[8247,6044]and c['motif 1000'][:2]==[4489,3445]
assert c['triad_summary']==[8,6,117]
assert len(rows(U/'checks/repeated_targets.tsv'))==6
assert {x['exact_IDs']for x in rows(U/'checks/FAR_peptides.tsv')if x['construct']=='TaFAR4'}=={'TraesCS5A03G1240000.1.CDS'}
for n in 'pages1 pages2 figs1 figs2 figs3 focus'.split():assert (U/'checks'/(n+'.jpg')).stat().st_size>10000
print('问题与证据交叉核对通过')


v=R/'.venv/phase02/Scripts/python.exe'
p=Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'
env={'system_python':platform.python_version(),'platform':platform.platform(),'git':git('--version'),
 'bio_python_Biopython':cmd(str(v),'-B','-c','import platform,Bio;print(platform.python_version(),Bio.__version__)'),
 'pdf_python_pdfium2_Pillow':cmd(str(p),'-B','-c','import platform,pypdfium2 as p,PIL;print(platform.python_version(),p.PYPDFIUM_INFO,PIL.__version__)')}
commands=['git status --short --branch --untracked-files=all','git rev-parse HEAD','git ls-remote origin refs/heads/main','git rev-list --count HEAD','git diff --check']
for exe,f in [('python','metadata'),('python','fetch_far1'),('python','literature_table'),('$p','inspect_pages'),('$v','recheck'),('$v','far_check'),('python','context_checks'),('python','claims'),('python','seal'),('python','seal --verify')]:
 commands.append(('& ' if exe.startswith('$') else '')+exe+' -B -X utf8 '+('-W ignore 'if f=='inspect_pages'else '')+rel(U)+'/scripts/'+f.split()[0]+'.py'+(' --verify'if ' 'in f else '')+(' | Tee-Object '+rel(U)+'/checks/context.txt'if f=='context_checks'else ''))
record={'phase':'05E-3A','status':'COMPLETE','meaning':'独立审查完成，论文待大修','decision':'大修后可进入投稿准备',
 'timestamp':datetime.now(timezone(timedelta(hours=8))).isoformat(),'timezone':'Asia/Shanghai','baseline':head,'commit_count':25,'subject':git('log','-1','--format=%s'),'branch':'main','remote_main':remote,
 'startup':'工作区干净，无未跟踪文件','outside_review_changes':0,'commit_or_push':False,'cwd':'repository root','root':rel(U),
 'software':env,'PowerShell_variables':{'$v':rel(v),'$p':'$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'},
 'commands':commands,'commands_note':'按用途汇总最终有效命令。文献定向检索和人工图文审阅另见记录。metadata 与 fetch_far1 为可选网络取证，复核已有快照时跳过。seal 默认仅用于基线封存，日常校验使用 --verify。',
 'web':{'date':'2026-12-12','search':'literature/queries.tsv','followup':'literature/targeted_checks.tsv','crossref':'https://api.crossref.org/works/{doi}','scope':'针对性查新，非系统综述'},
 'units':{'locus':'组装和原始座 ID','pair':'无序端点，跨队列去重另报','local':'局部边连通簇，按关系取簇中位','priority':'组内中位再取家族中位，逐组剔除','atlas':'15 条件均值，峰值与相对量门槛 1 TPM','motif':'按模型和窗口核验保留标记，按座和起止坐标去重','enrichment':'按参考、队列和域复算 BH，8 项精确右尾','tree':'直接解析四棵无根树，联合阈值 80/95','FAR':'全长相同另核对局部近最佳，限定全局比较得分 2/-1/-8/-1'},
 'counts':{'issues':{'P0':0,'P1':12,'P2':11,'P3':2},'reviewed_claims':23,'archive_only':11,'literature':16,'focal':9,'figures':[5,10],'pdf_pages':16,'supplement_files':len(bundles),'inputs':len(data),'upstream_verified':len(expected)},
 'inputs':'input_manifest.tsv','outputs':'sha256_manifest.tsv','excluded':['sha256_manifest.tsv'],'review_only':True,'blocked_preserved':['PRJNA780107','native Svevo']}
(U/'run_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
for n in 'Reviewer_1_Comparative_Genomics Reviewer_2_Statistics_Reproducibility Reviewer_3_Novelty_Literature Reviewer_4_Manuscript_Figures Editorial_Decision Revision_Plan Phase05E_3A_Report Phase05E_3A_Handoff Validation_Report'.split():
 assert (U/(n+'.md')).stat().st_size>500
table('sha256_manifest.tsv','path bytes sha256',[fp(p)for p in outputs()])
for f in U.glob('*.md'):
 for t in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf-8')):
  if not t.startswith('https://'):assert (U/t).is_file(),(f,t)
verify()
