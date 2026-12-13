from inputs06 import *
from pypdf import PdfReader
import xml.etree.ElementTree as ET
from PIL import Image
def evaluate():
 tests=[]
 def test(name,condition):
  assert condition,name
  tests.append(dict(check=name,status='PASS'))
 def read(name):return rows(P/(name+'.tsv'))
 def idx(name):return {x['gene']:x for x in read(name)}
 test('本地远端基线及改动范围',baseline()['branch']=='main')
 for f in ('input_manifest.tsv','sha256_manifest.tsv'):
  check(A/f);test('06A '+f,True)
 test('运行清单对应输入',len(read('input_manifest'))==1482 and json.loads((P/'run_manifest.json').read_bytes())['input_manifest']==sha(P/'input_manifest.tsv'))
 check(P/'input_manifest.tsv');test('本轮全部输入指纹',True)
 test('冻结集合及家族分母',len(core)==393 and len(strict)==316 and len(allp)==2547 and sum(x['SDR_family']=='SDR368C' for x in strict)==18)
 test('38座名单和初始标签',len(pilot)==38 and set(cases)==set(pilot) and collections.Counter(x['status'] for x in pilot.values())=={'ANNOTATION_INCOMPLETE':5,'ASSEMBLY_UNCERTAIN':6,'UNRESOLVED':27})
 for name in ['Candidate_Locus_Registry','Evidence_Grade_Matrix','Assembly_Crosswalk','Annotation_Recovery_Classification','data/window_check']:
  test(name,len(read(name))==38 and set(idx(name))==set(pilot))
 iso=read('data/isoforms')
 test('139条编码异构体，19条主组',len(iso)==139 and sum(x['gene'] in main for x in iso)==19 and all(x['match_CDS']==x['phase_ok']=='True' for x in iso) and sum(x['match_aa']=='False' for x in iso)==3)
 test('33对双侧锚',len(read('data/anchors'))==33 and set(main)<=idx('data/anchors').keys())
 seq=fasta(P/'data/reconstructed.fna');w=fasta(C/'windows.fa');aa=fasta(P/'data/reconstructed.faa');t=idx('Independent_ORF_Validation')
 test('抽样和范围',set(seq)==set(main)|set(extra) and len(extra)==3)
 for k,y in seq.items():
  co=ast.literal_eval(t[k]['coords'])
  test(k+' 重拼、相位、翻译',parts(co)==co and y==cds(k,co,w[k]) and y.startswith('ATG') and trans(y)==aa[k]+'*' and not set(y)-set('ACGT') and '*' not in aa[k] and digest(y)==t[k]['sha256'])
  if k in main:test(k+' 与06A逐碱基及边界',y==fasta(A/'pilot/proposed.fna')[k] and t[k]['same_06A']=='True')
 test('v6 区间',len(read('data/AL8_v6'))==2 and all(x['cds_sha256']==digest(seq[x['gene']]) for x in read('data/AL8_v6')))
 z=read('data/nt_models');offset=read('data/offset_test')
 test('WEW_NT跨版分段及相位',len(z)==87 and len({x['gene'] for x in z})==36 and all(x['normalized_translation']==x['phase_ok']=='True' and x['nt']==x['expected'] for x in z) and sum(int(x['dots']) for x in z)==996)
 test('分段偏移反例保留',len(read('data/segment_offsets'))==448 and sum(x['exact_in_window']=='1' for x in read('data/segment_offsets'))==401 and collections.Counter(x['pass_mode'] for x in offset)=={'True':29,'False':5,'NA':2})
 libs=[x for x in read('data/samples') if int(x['actual_reads'])]
 test('文库及实读分母',len(libs)==19 and len({x['run_accession'] for x in libs})==14 and all(list(ast.literal_eval(x['lengths']))==[150] and int(x['control_reads'])>0 for x in libs) and sum(int(x['actual_reads']) for x in libs)==5610132)
 tx=idx('data/transcript_summary')
 test('RNA归座及缺证据',set(tx)==set(main) and [int(tx[k]['spot_ids']) for k in main]==[5,17,0,0,8,0] and all(x['grade']=='TRANSCRIPT_UNRESOLVED' for x in tx.values()))
 test('延长区及连接',tx['TRIDC2BG049700']['added_nt_covered']=='146' and [len(ast.literal_eval(tx['TRIDC2BG049700'][j])) for j in ['junction1_starts','junction2_starts']]==[2,1])
 test('延长区代表词全基因组',sorted(len(ast.literal_eval(x['hits'])) for x in read('data/genome_competitors'))==[0,1,1,1,1,1])
 rr=read('Frozen_Rule_Replay')
 test('重放替代模型和旧对照',len(rr)==18 and all((x['strict_pass']=='True' and x['family']==x['frozen_family']) if x['model']=='candidate' else x['frozen_exclusion']==x['exclusion'] for x in rr))
 test('规则门禁',all(x['official_change']=='False' for x in rr) and {x['gene'] for x in read('Evidence_Grade_Matrix') if x['assembly_scenario']=='True'}=={k for k in main if k.startswith('AET')})
 counts=read('Family_Count_Sensitivity')
 test('四情景数量与成员',[(int(x['SDR368C']),int(x['four_families']),int(x['occupied'])) for x in counts]==[(18,316,5),(26,393,7),(20,318,6),(24,322,7)] and all(len(set(x['members'].split(',')))==int(x['SDR368C']) for x in counts))
 ar=read('SDR460A_Architecture_Audit')
 test('架构规则',len(ar)==122 and [sum(x[k]=='True' for x in ar) for k in ['B32','A','B','C']]==[121,0,98,105] and collections.Counter(x['n'] for x in ar)=={'1':105,'2':14,'3':3})
 test('文献和面板',len(read('data/PIP_papers'))==6 and all(x['live_sequence_equal']=='True' for x in read('data/PIP_papers')) and len(read('data/architecture_panel'))==26)
 for i,n in enumerate([6,6,38,4,122],1):
  f=P/'figures'/f'F{i}'
  with Image.open(f.with_suffix('.png')) as im:im.verify()
  source=read(f'figures/F{i}_source')
  test('图件 '+str(i),len(PdfReader(f.with_suffix('.pdf')).pages)==1 and ET.parse(f.with_suffix('.svg')).getroot().tag.endswith('svg') and (len(source)==n if i>1 else {x['gene'] for x in source}==set(main)))
 for f in P.rglob('*.md'):
  if C in f.parents:continue
  for link in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf-8-sig')):
   if '--seal' in sys.argv and link in {'validation/checks.tsv','sha256_manifest.tsv'}:continue
   if not link.startswith('https:'):assert (f.parent/link).is_file(),(f,link)
 test('报告本地链接',True)
 return tests
if __name__=='__main__':
 results=evaluate()
 if '--seal' in sys.argv:
  save('validation/checks.tsv',results)
  files=[f for f in sorted(P.rglob('*')) if f.is_file() and C not in f.parents and '__pycache__' not in f.parts and f.name!='sha256_manifest.tsv']
  save('sha256_manifest.tsv',[info(f) for f in files])
 check(P/'sha256_manifest.tsv')
 assert rows(P/'validation/checks.tsv')==results
 print('校验通过',len(results),'项，输入',len(rows(P/'input_manifest.tsv')),'项，交付指纹',len(rows(P/'sha256_manifest.tsv')),'项')

