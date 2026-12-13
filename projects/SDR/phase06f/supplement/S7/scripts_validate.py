"""从交付文件逐项复核。默认只读。--seal 在完成全部检查后写入验收与指纹。"""
from base import *
from inputs import digest
import datetime,platform,importlib.metadata as meta
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
if not __debug__:raise RuntimeError('请启用断言')
def check(test,label,result):
 if not test:raise ValueError(label)
 checks.append(dict(item=label,result=result,status='PASS'))
def count(a,k):return Counter(x[k] for x in a)
def total(a,k):return sum(int(x[k]) for x in a)
def main_data():
 import numpy as np
 from Bio import Phylo
 from PIL import Image
 from pypdf import PdfReader
 import xml.etree.ElementTree as ET
 def read(n):return rows(P/(n+'.tsv'))
 genes=set();ranks=Counter();u={};pv=set()
 with open(P/'Opportunity_Set.tsv',encoding='utf-8-sig') as fh:
  for x in csv.DictReader(fh,delimiter='\t'):
   k=x['gene'];c=x['sp'],x['chr'];ranks[c]+=1
   assert k not in genes and ranks[c]==int(x['rank']) and int(x['quality'])>0
   genes.add(k)
   if x['strict']!='-':u[k]=x
   if x['provisional']!='-':pv.add(k)
 check(len(genes)==375806 and len(ranks)==77 and max(ranks.values())<99979,'机会集','77 条正式染色体，375806 个唯一编码座，秩连续')
 check(len(st)==316 and len(core)==393 and set(u)==genes&set(st) and pv==genes&set(core) and len(pv)==381 and len(u)==306 and {x['gene'] for x in read('data/unplaced')}==set(core)-pv,'冻结分母','严格 306/316，核心暂定 381/393，排除 ID 一致')
 ns=count(u.values(),'strict')
 check([ns[f] for f in families]==[110,134,44,18] and sum(core[k]['SDR_family']==families[0] for k in pv)==144,'四族严格可定位','110、134、44、18，114C 暂定 144')
 a=read('data/strata')
 check(len(a)==5509 and all(x['merge']=='0' and x['frozen']=='False' and int(x['n'])<int(x['m']) for x in a) and len(read('data/pilot'))==8,'分层','8 次试算，主检验及辅助共 5509 个占用层记录，无占满层')
 res=read('Spatial_Null_Model_Results');mt=read('Multiple_Testing_Results')
 draws=np.load(P/'data/main_draws.npz',allow_pickle=False)
 assert len(res)==len(mt)==len(draws.files)==32
 for f in families:
  v=[x for x in u.values() if x['strict']==f]
  e=[(x['gene'],y['gene']) for x,y in itertools.combinations(v,2) if (x['sp'],x['chr'])==(y['sp'],y['chr']) and abs(int(x['rank'])-int(y['rank']))<=10]
  partners=set(itertools.chain(*e))
  if f==families[0]:
   assert len(e)==79 and len(partners)==55 and total(cl[:3],'edges')==35 and len(cl)==17
   assert {tuple(sorted(p)) for p in e}=={tuple(sorted([x['first'].split('|')[1],x['second'].split('|')[1]])) for x in rows(A/'audits/local_recheck.tsv')}
  assert np.all(sum(draws[f+'A'+str(i)] for i in range(1,8))==len(v))
  for x in res:
   if x['family']!=f:continue
   k=x['stat'];z=draws[f+x['mode']+k];n=len(v)
   obs=len(partners) if k=='partner' else sum(r['group']==k for r in v)
   if k=='partner':assert int(x['edges'])==len(e)
   assert n==int(x['n']) and obs==int(x['num']) and len(z)==int(x['draws'])==99999 and int(x['exchangeable_labels'])>0
   assert np.sum(z>=obs)==int(x['exceed']) and float(x['p'])==(1+int(x['exceed']))/100000 and abs(float(x['mean'])-z.mean()/n)<1e-12
 adj=0
 for i,(x,y) in enumerate(zip(sorted(res,key=lambda t:float(t['p'])),mt)):
  adj=max(adj,min(1,(32-i)*float(x['p'])))
  assert all(x[k]==y[k] for k in ['family','mode','stat','p']) and abs(adj-float(y['holm']))<1e-12
 check(sum(float(x['holm'])<.05 for x in mt)==9 and max(abs(float(x['mc_z'])) for x in read('validation/analytical'))<3,'主检验','逐次计数复算 32 项均值、尾概率与 Holm，9 项通过，79 边与 06A 一致')
 rob=read('Robustness_Analysis');top=[x for x in rob if x['scenario'].startswith('top_')]
 check(len(rob)==82 and len(top)==12 and len(read('data/candidate_scenarios'))==16 and all(int(x['draws'])==9999 for x in rob) and all(x['n']=='94' and x['num']==('62' if x['mode']=='A' else '39') for x in top) and (top[1]['opportunities'],top[1]['edges'],top[1]['clusters'])==('375788','44','14'),'敏感性','41 情景双模型，6 种去前三簇组合，另 16 条候选比较')
 reg=read('Ancestral_Block_Registry');bb=read('data/block_bootstrap')
 for k,n in [('local',72),('same_lineage',43),('broad',14)]:
  subset=[x for x in reg if x['mapping']==k]
  assert len(subset)==n and total(subset,'n')==110
  for r in bb:
   if r['mapping']==k and r['stratum']=='ALL':assert (float(r['low'])<0<float(r['high']))==(k=='broad')
 check(len(bb)==36 and all(x['iterations']=='2000' for x in bb),'整块重采样','72、43、14 块，宽合并两项区间均跨零')
 j=read('data/junctions');order=read('data/order_pairs')
 check(len(j)==38 and sum(int(x['N'])>0 for x in j)==14 and len(read('Cluster_Locus_Registry'))==55 and len(read('Cluster_Microsynteny'))==853 and len(order)==8 and all(x['same_cluster']==x['concordant']=='True' for x in order),'邻域','55 座、38 接头、14 个含 N，8 个同序区段')
 t=P/'trees'
 for name,n in dict(main=78,codon=78,iso=116,extended=114,coverage=77,win0=78,win1=78,win2=78).items():
  tree=Phylo.read(t/(name+'.treefile'),'newick')
  seq=fasta(t/(name+('.fa' if name=='codon' else '.faa')))
  assert len(seq)==len(tree.get_terminals())==n and set(seq)=={v.name for v in tree.get_terminals()} and len(set(map(len,seq.values())))==1
 aa=fasta(t/'main.faa');nt=fasta(t/'codon.fa')
 check(all(len(s)==306 and str(Seq(nt[k]).translate(gap='-'))==s for k,s in aa.items()),'比对和树','8 棵树叶与输入对应，78 条主树 918 nt 逐条回译')
 rec=read('Gene_Tree_Reconciliation')
 check(len({(x['tree'],x['root'],x['topology']) for x in rec})==len(rec)==68 and [float(x['support']) for x in read('data/coverage_check')]==[100,99],'协调','2 树 × 17 根 × 2 拓扑，覆盖复核支持 100/99')
 jag=read('data/Jagger_DNA');ext=read('Independent_Material_Validation')
 check(len(jag)==7 and all(x['translation']==x['phase']=='True' and x['N']==x['internal_stop']=='0' and x['start']=='ATG' and x['end'] in ['TGA','TAA','TAG'] for x in jag) and len(ext)==4 and {(x['material'],x['distinct']) for x in ext}=={('long','3'),('jag','7')},'外部验证','2 份材料的 4 组比较，Jagger 7 条翻译核对')
 check(len(read('data/queries'))==24 and sum(x['status']=='exact' for x in read('data/legacy_ids'))==6,'查新','24 个有效返回，6 个旧 ID 全长同序')
 for i in range(1,6):
  f=P/'figures'/f'F{i}'
  with Image.open(f.with_suffix('.png')) as im:im.verify()
  assert ET.parse(f.with_suffix('.svg')).getroot().tag.endswith('svg')
  assert len(PdfReader(f.with_suffix('.pdf')).pages)==1 and rows(str(f)+'_source.tsv')
 check(True,'图件','5 组 PNG、SVG、单页 PDF 和源表均可读')
def supplemental():
 a=rows(Z/'Offset_Pattern_Recheck.tsv');b=rows(Z/'Independent_CDS_Extraction.tsv');s=rows(Z/'data/segments.tsv')
 check(len(a)==36 and len(b)==87 and len(s)==448 and count(s,'single')['True']==401 and total(a,'dedup_segments')==239 and total(b,'dots')==996 and all(x['translated_matches']==x['phase']=='True' for x in b),'发布模型','36 座、87 条、448 段、401 个唯一匹配，去重后 239，996 个点字符')
 check({x['gene']:x['pass_mode'] for x in a}=={x['gene']:x['pass_mode'] for x in rows(V/'data/offset_test.tsv')} and {(x['gene'],x['model']) for x in b}=={(x['gene'],x['new']) for x in rows(V/'data/nt_models.tsv')},'历史对账','逐座判定和全部模型 ID 与 06C 一致')
 check(count(a,'pass_mode')=={'True':29,'False':5,'NA':2} and all(x['pass_mode']==x['dedup_mode'] for x in a) and count(a,'right_end_mode')=={'True':32,'False':2,'NA':2} and count([x for x in a if x['same_direction_equal']=='True'],'pass_mode')=={'True':28},'端点与去重','左端及去重 29/5/2，右端 32/2/2，同向等距 28/28')
 co=rows(Z/'Independent_Control_Results.tsv')
 check(len(co)==16 and all(x['status']=='BLOCKED' for x in co) and all(x['matched_new_DNA']=='BLOCKED' for x in b) and count(rows(Z/'Assembly_File_Consistency.tsv'),'status')['MD5匹配']==4,'停止条件','4 包 MD5 相符，双提取和 16 类对照如实标注受阻')
 r=rows(Z/'Transcript_Followup.tsv');q=rows(Z/'data/RNA_segments.tsv')
 check(len(r)==10 and len(count(r,'run'))==8 and total(r,'screened')==2849511 and total(r,'first83')==total(r,'both')==0 and len(q)==30 and count(q,'specific')['True']==24,'RNA 分母','8 个 run，2849511 读端，30 条局部记录，24 条通过竞争筛查')
 check({x['p'] for x in q if x['J1']==x['specific']=='True'}=={'237','280'} and not any(x['J2']==x['specific']=='True' for x in q) and any('323373' in x['read'] and x['homoeolog_mismatch']=='1' and x['specific']=='False' for x in q),'同源竞争','第一连接保留两起点，第二连接无稳健唯一读段')
 logs=list((Z/'logs').glob('*.json'))
 check(len(logs)==6 and sum(json.loads(x.read_bytes())['limit'] for x in logs)<=3000000 and sum(f.stat().st_size for f in Z.rglob('*') if f.is_file())<2*10**9,'范围','6 次访问，未取整套新版组装，新增文件小于 2 GB')
def paths(d):
 return sorted(Path(f) for f in subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','--',d.as_posix()],encoding='utf8').splitlines() if Path(f)!=d/'sha256_manifest.tsv')
def validate(d):
 global checks
 checks=[];locked(d)
 h=['c59d8d48ca848cb86ffcf01e06f0e7cc674cc894ab4a804a3bd27f6a37786acc','6349db4261a5c32df7e52c4af35b9d39ed22157357d2147c506560e86cddb507','9cd896e0b3a757663f1348abcdc203b2ffd3797c86b89be7fb941f68058fafdb']
 check([sha(P/'Protocol.md'),sha(P/'config.json'),sha(Z/'Protocol.md')]==h,'协议','两阶段协议与 06D 配置锁定值相符')
 (main_data if d==P else supplemental)()
 for f in d.rglob('*.md'):
  if 'cache' in f.parts:continue
  for dest in re.findall(r'\]\(([^)\n]+)\)',f.read_text(encoding='utf-8-sig')):
   if not dest.startswith(('https:','http:','#')):assert (f.parent/dest.split('#')[0]).exists(),(f,dest)
 check(True,'本地引用','Markdown 本地链接均可达')
 inputs=rows(d/'input_manifest.tsv')
 def confirm(x):
  y=digest(Path(x['path']))
  assert y['sha256']==x['sha256'] and y['bytes']==int(x['bytes']),x['path']
 with ThreadPoolExecutor(3) as pool:list(pool.map(confirm,inputs))
 check(True,'输入重读',str(len(inputs))+' 条路径的 SHA-256 和大小相符')
 if '--seal' in sys.argv:
  assert subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()==cfg['baseline']
  save(d.resolve()/'validation/checks.tsv',checks)
  sys.path.insert(0,str(V/'cache/packages'))
  packages=['biopython','numpy','matplotlib','pyhmmer','pypdf','Pillow'] if d==P else ['biopython','pyahocorasick']
  versions={p:meta.version(p) for p in packages}
  versions.update(python=platform.python_version(),requests=subprocess.check_output(['python','-c','import requests;print(requests.__version__)'],text=True).strip())
  if d==P:versions.update(blast='2.17.0+',mafft='7.526',iqtree='2.4.0')
  record=dict(stage=d.name,baseline=cfg['baseline'],sealed=datetime.datetime.now().astimezone().isoformat(),platform=platform.system(),software=versions,protocol=sha(d/'Protocol.md'),configuration=cfg if d==P else dict(max_core_hours=4,max_bytes=2000000000,requests=6),commands='logs/commands.md',inputs=len(inputs),input_sha256=sha(d/'input_manifest.tsv'),checks=len(checks),status='交付完成，机制 PARTIAL，全群外部复验 BLOCKED' if d==P else '限定复核完成，原因 UNRESOLVED，同版 DNA 提取 BLOCKED',exclusions='本目录输出清单排除自身及 Git 忽略的缓存和临时文件')
  (d/'run_manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
  save(d.resolve()/'sha256_manifest.tsv',[digest(f) for f in paths(d)])
 manifest=rows(d/'sha256_manifest.tsv')
 assert [Path(x['path']) for x in manifest]==paths(d)
 for x in manifest:
  f=Path(x['path']);assert int(x['bytes'])==f.stat().st_size and sha(f)==x['sha256'],f
 assert rows(d/'validation/checks.tsv')==checks
 print(d.name,'PASS',len(checks),'检查',len(inputs),'输入',len(manifest),'输出',flush=True)
if __name__=='__main__':
 for d in [P,Z]:
  if not any(f.name in sys.argv for f in (P,Z)) or d.name in sys.argv:validate(d)
