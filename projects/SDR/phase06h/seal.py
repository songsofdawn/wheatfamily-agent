from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *

import platform,importlib.metadata as meta
phases=[R,T,W,G,J,K,H]
report=S/'FINAL_PROJECT_REPORT.md'
def files(d):return {p for p in d.rglob('*') if p.is_file() and '__pycache__' not in p.parts}
def record(data):return [[p.as_posix(),p.stat().st_size,sha(p)] for p in sorted(set(data))]
def verify():
 for p in phases:
  data=read(p/'sha256_manifest.tsv')
  if '--inputs' in sys.argv:data+=read(p/'input_manifest.tsv')
  for v in data:
   f=Path(v['path'])
   assert sha(f)==v['sha256'] or f==report and hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==v['sha256'],f
  print(p.name,'PASS',len(data))
if '--verify' in sys.argv:
 verify();sys.exit()
assert sys.argv[1:]==['--build']
assert git('rev-parse',base)==base
versions={x:meta.version(x) for x in 'numpy biopython matplotlib pypdf openpyxl pillow'.split()}
versions.update(python=platform.python_version(),os=platform.platform(),git=git('--version'),Word='16.0',PowerShell='7.6.9',node='v24.22.1',artifact_tool='2.8.106',requests='2.33.1',system_python='3.13.13',documents_python='3.12.14',python_docx='1.2.0',poppler=subprocess.run(['pdftoppm','-v'],capture_output=True,text=True).stderr.splitlines()[0])
cmds=['review.py space.py biology.py','check.py resolve.py','references.py revise.py','plots.py tree.py data.py','','','render.py qa.py trace.py']
log=[
'逐项反驳并回读 F 文件。先前叶集合误含非焦点叶，以 focal 选取；工作表改为逐行读取。重核 375806 个位置、32 个主检验、82 个敏感性结果、36 个区块区间、8 处分裂和 6 座通过。',
'解析期望、读段、局部连接和额外叶通过。最后将内部审稿表的输出设为仅在存在登记表时运行，重跑通过。两个新增检查均保留负面解释。',
'先以项目与文档 Python 尝试导入 requests 失败，改用系统 Python。Europe PMC 部分请求超时，Crossref 两条解析失败，替代依据和一次供应商代理失败见阶段报告。终审补足 4205 全号、斜体与图注。',
'图形旧脚本适配时一次替换未匹配，另一次缺 statistics 别名，改后重绘。剔除 qseq、sseq，修正 RNA 的 p 与 end、补零分布区间和验证脚本。检查表工作簿及十张预览通过。再次打包时工作表数据未变。',
'按期刊官网逐项核对，网址见 Sources.tsv。Frontiers 费用页面一次访问失败，使用官方索引交叉核对。无外部投稿操作。',
'Word 16.0 只读打开 DOCX 导出 PDF，更新正文后再次导出。补件字段修订后按字节重新同步两份压缩包。未代签。',
'将核查脚本的参考文献定位改为匹配完整标题行，防止命中 Methods 下的 References and assignment。区分 All 总行、表格总计、新版组装轨道与原模型。修复后 4 份文字、6 主图、10 表、12 页补图、两包及独立复算全部通过。'
]
urls=re.findall(r'\[([^\]]+)\]\((https://[^)]+)\)',load(J/'Journal_Selection.md'))
tab(J/'Sources.tsv',[['2026-12-14',k,v] for k,v in urls],'review_date label url')
def paths(d,s):return {d/v for v in s.split()}
inputR={F/'input_manifest.tsv',F/'sha256_manifest.tsv',A/'cache/windows.fa',A/'pilot/proposed.fna',C/'data/reconstructed.fna',U/'data/RNA_segments.tsv',S/'phase05b/expansion/chromosome_denominators.tsv'}
for f in ['input_manifest.tsv','sha256_manifest.tsv']:inputR.update(Path(r['path']) for r in rows(F/f))
inputR.update(C/'cache'/r['file'] for r in rows(C/'data/AL8_v6.tsv'))
inputR.update(paths(C,'Candidate_Locus_Registry.tsv Independent_ORF_Validation.tsv data/AL8_v6.tsv Family_Count_Sensitivity.tsv'))
inputR.update(paths(D,'config.json Opportunity_Set.tsv data/main_draws.npz Spatial_Null_Model_Results.tsv Multiple_Testing_Results.tsv Cluster_Locus_Registry.tsv Robustness_Analysis.tsv Cluster_Microsynteny.tsv data/effects.tsv Ancestral_Block_Registry.tsv data/block_bootstrap.tsv data/copy_order.tsv data/order_pairs.tsv trees/tips.tsv trees/codon.fa trees/main.faa trees/iso.faa trees/extended.faa'))
inputR.update(D/'trees'/(k+'.treefile') for k in 'main iso extended codon'.split())
inputT=paths(D,'Opportunity_Set.tsv data/strata.tsv data/effects.tsv Cluster_Microsynteny.tsv trees/extended_tips.tsv')|paths(C,'data/reconstructed.fna cache/DRR842311.gz cache/DRR842311.cont')
inputW=paths(F,'references/bibliography.tsv references/order.tsv references/crossref.json manuscript/manuscript.md logs/paragraphs.tsv Claim_Index.tsv')
inputG=paths(S,'phase03b2/datasets/provisional_accepted_set.tsv phase05b/expansion/locus_features.tsv phase05b/expansion/domain_hits.tsv phase05b/expansion/chromosome_denominators.tsv')|paths(D,'Opportunity_Set.tsv Multiple_Testing_Results.tsv Spatial_Null_Model_Results.tsv Robustness_Analysis.tsv data/block_bootstrap.tsv figures/F3_source.tsv data/holdout_members.tsv trees/main.treefile trees/tips.tsv')|paths(C,'figures/F1_source.tsv data/AL8_v6.tsv Family_Count_Sensitivity.tsv')|paths(A,'literature/coordinates.tsv audits/Zavitan_GFF.tsv')|{U/'data/RNA_segments.tsv',F/'logs/splits.tsv',F/'logs/workbook.json',F/'supplement/dictionary.tsv'}
inputG.update(Path(r['source']) for r in rows(G/'Supplementary_Figures.tsv') if G not in Path(r['source']).parents)
inputG.update(Path(r['repository_source']) for r in rows(G/'Catalogue.tsv') if G not in Path(r['repository_source']).parents)
for j,p in enumerate(phases):
 src=[inputR,inputT,inputW,inputG,{W/'Manuscript.md'},{W/'Manuscript.md'},{F/'Claim_Index.tsv',D/'Opportunity_Set.tsv'}][j]
 for upstream in [[],[R],[R,T],[R,T,W],[W],[W,G,J],[R,T,W,G,J,K]][j]:src.update(files(upstream))
 src.add(F/'.gitattributes')
 src.update(f for f in files(p) if f.suffix in ['.py','.ps1','.mjs'])
 if p==W:src.update(paths(W,'metadata.json retry.json providers.tsv'))
 if p==G:src.add(G/'Readme.txt')
 if p==J:src.add(J/'Sources.tsv')
 if p==K:src.update(paths(K,'Cover_Letter.md Highlights.md'))
 command=['.venv/phase02/Scripts/python.exe -B -X utf8 '+(p/v).as_posix() for v in cmds[j].split()]
 if p==W:command=['python -B -X utf8 projects/SDR/phase06g_3/'+f+'.py' for f in ['records','retry']]+command
 if p==G:command+=['& ./projects/SDR/phase06g_4/workbook.ps1','.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06g_4/verify_evidence.py projects/SDR/phase06g_4/Derived_Evidence.zip projects/SDR/phase06g_4/Opportunity_Set.zip']
 if p==K:command=['& "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe" -B -X utf8 projects/SDR/phase06g_6/package.py','& ./projects/SDR/phase06g_6/export.ps1','Copy-Item projects/SDR/phase06g_4/Derived_Evidence.zip,projects/SDR/phase06g_4/Opportunity_Set.zip -Destination projects/SDR/phase06g_6 -Force']
 if p==H:command+=['.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06h/seal.py --build','.venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase06h/seal.py --verify --inputs']
 save(p/'run_manifest.json',json.dumps(dict(stage=p.name,review_date='2026-12-14',timezone='Asia/Shanghai',baseline=base,versions=versions,commands=command,log=log[j],historical_dates='沿用各来源原始记录'),ensure_ascii=False,indent=2))
 save(p/'Run_Log.md','# '+p.name+' 运行记录\n\n2026-12-14 · Asia/Shanghai · 基线 '+base+'\n\n'+log[j].replace('；','。')+'\n\n命令与版本见 run_manifest.json。存档的同阶段脚本、手工输入或网络返回值也登记为输入。完整性校验包含直接使用或核对的上游文件，未将每份文件视作独立证据。')
 tab(p/'input_manifest.tsv',record(src),'path bytes sha256')
 payload=files(p)-paths(p,'output_manifest.tsv sha256_manifest.tsv')
 if p==H:payload.add(report)
 result=record(payload)
 tab(p/'output_manifest.tsv',result,'path bytes sha256')
 tab(p/'sha256_manifest.tsv',result+record([p/'output_manifest.tsv']),'path bytes sha256')
 print(p.name,len(src),len(result))
