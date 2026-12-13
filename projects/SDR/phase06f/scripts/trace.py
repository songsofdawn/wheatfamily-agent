from common import *
ms=(M/'manuscript.md').read_text(encoding='utf8')
ls=['']+ms.splitlines()
claims={r['claim_id']:r for r in rows(E/'Final_Claim_Traceability.tsv')}
keys="""genome_manifest: Ta,Td,Tdic,Tu,Aet,Hv,Sc × Table 1 accessions
panel_metrics: independent positives/negatives; family_calibration: B10,B12,B13,B27
strict_comparison_set and provisional_accepted_set: SDR_family in {SDR114C,SDR117E,SDR119C,SDR368C}, stable_locus_key
boundary_candidate_reassessment: 22 disputed loci, retained original IDs
tree_comparison: family × contrast; isoform_replacements: actual T vs evidence model
relationships_before_after: strict/core × bilateral and candidate; downgraded: unordered endpoints
candidate_independent_assembly_GFF: G04,G05,G07; rna_junction_by_run: locus × run
locus_features: gene_id × SDR_family; dual_domains: SDR117E × cohort
triad_crosswalk: Ta strict × exact group; slots: group × target locus
duplication_pair_registry: strict, exclude P1995,P2652 from local; Cluster_Locus_Registry: cluster × gene
rate_flow: priority and historical; family_rate_summary: group_median × family × omega
atlas_sensitivity: SDR117E × all/without_conflicts; expression_matrix: Ta × condition
intervals_1000 and intervals_2000: locus × start × end
Ta_GO: BP/MF/CC × family; enrichment_background_audit: cohort × reference
functional_reference_mapping: AMR68894.1; prior_FAR_mapping_summary: Ta_published_to_current
prior_FAR_mapping_summary: Shi_to_current; prior_FAR_gene_crosswalk: all 41 source names
SDR117E_Local_Synteny: Ta,Td,Tdic × 4A/7A × 50 genes/1 Mb; splits: 4A and 7A
Dvorak_S1: 3378,3379,3484; Zavitan_GFF: TRIDC4AG058480 gene; coordinates: .5
spel_reverse: 7D,4A,7A competing hits
Spatial_Null_Model_Results: main × four families × A × 1–7 (SDR114C × 2); unplaced: TuG1812S0002844800.01
Spatial_Null_Model_Results and Multiple_Testing_Results: four families × B × partner
Robustness_Analysis: top_1_2_3,top_1_*,omit_*,rank_5,rank_20,provisional × A/B
block_bootstrap: ALL × local,same_lineage,broad × A,B; effects: gene × block
logs/splits: main,codon,iso,extended × I,II; order_pairs: material × chrom (8)
Cluster_Microsynteny: Tu 4204/4205 × Ta 0902900; junctions: all 38; iso_pairs: T074,T074x1; reconciliation: all 68
holdout_members: long,jag × ref=Ta; Jagger_DNA: 7 distinct loci; Independent_Material_Validation: long/jag
Independent_ORF_Validation: gene ∈ ORF_check (TRIDC2AG047110,TRIDC2BG049700,TRIDC5AG001910,TRIDC5BG001660,AET2Gv20730300,AET5Gv20030600)
AL8_v6: AET2Gv20730300,AET5Gv20030600 × span; Evidence_Grade_Matrix: six focal genes × L2,L3,L5
Family_Count_Sensitivity: strict,provisional,assembly_supported,all_six_upper × members
RNA_segments: DRR842311.15584,DRR842316.377286,DRR842318.127828,DRR842311.323373 × R1; Transcript_Followup: 10 files
Offset_Pattern_Recheck: 36 × pass_mode,dedup_mode,right_end_mode
SDR460A_Architecture_Audit: 122 × A/B/C; architecture_panel: PIP × A/B""".splitlines()
assert len(keys)==32
for r,k in zip(claims.values(),keys):
 r['row_keys']=k
 for p in r['evidence'].split(';'):assert Path(p).exists(),p
tags={int(r['line']):r['ids'].split(',') for r in rows(L/'paragraphs.tsv')}
# Tighten links when one paragraph reports several endpoints.
extra={'calibration':[2],'TaFAR':[15],'Dvorak':[18],'4205':[25],'Zavitan resource':[31],'codon':[11],'primer':[30],'2A alternative':[30],'375,806':[20],'S1 documents':[2],'eligibility':[32],'284 residues':[27],'group 2 trees':[24],'Zavitan chromosome':[18],'BLASTP':[2]}
xref=defaultdict(set);track=[];parent='Title';part=''
for n,w in enumerate(ls):
 if w.startswith('## '):parent=w[3:];part=''
 if w.startswith('### '):part=w[4:]
 if n not in tags or '---|' in w or '| ---' in w:continue
 assert w
 for j,s in enumerate(re.split(r'(?<!Figure 1.)(?<!Figure 2.)(?<!Figure 3.)(?<!Figure 4.)(?<!Figure 5.)(?<!Figure 6.)(?<!Table 1.)(?<=[.?!])\s+(?=[A-Z])',w),1):
  q=tags[n][:]
  for word,more in extra.items():
   if word in s:q.extend('Q%02d'%x for x in more)
  q=list(dict.fromkeys(q))
  if s.startswith('!['):continue
  for k in q:xref[k].add(n)
  def gather(col):return ' | '.join(k+' '+claims[k][col] for k in q)
  cite=','.join(re.findall(r'\[([\d, ]+)\]',s))
  track.append(dict(section=parent,subsection=part,line=n,sentence=j,claim_id=','.join(q),english=s,ref=cite,source=gather('evidence'),row_keys=gather('row_keys'),grade=gather('grade'),denominator=gather('denominator'),limit=gather('prohibited'),checked='通过，等级限于对应证据轴'))
assert set(xref)==set(claims)
tab(F/'Final_Claim_Traceability.tsv',track)
def where(q):
 z=sorted(set().union(*(xref[k] for k in q.split(','))))
 assert z
 return ','.join(map(str,z))
tab(F/'Claim_Index.tsv',[dict(r,lines=where(k)) for k,r in claims.items()])
for src,dest,col in [('Historical_Claim_Reconciliation','Historical_Claim_Resolution','claim_ids'),('Review_Crosswalk','Review_Response_Crosswalk','claim_id'),('Remaining_Issue_Register','Issue_Disposition','claim_ids')]:
 data=[]
 for r in rows(E/(src+'.tsv')):
  q=r[col]
  answer='；'.join(claims[k]['allowed'] for k in q.split(','))
  if 'source_id' in r and r['source_id'] in ['L181','L300']:answer='删除重叠解释，采用已发表区块7和两套坐标。图6B取代原图。'
  if r.get('issue')=='R12':answer='移除项目管理编号，复现细节独立列出'
  data.append(dict(r,manuscript_lines=where(q),current_scope=answer,review='已限定或转补件，保留原证据限制'))
 tab(F/(dest+'.tsv'),data)
# Source number refers to the earlier inventory, never to the current citation number.
meta=json.loads((F/'references/crossref.json').read_text(encoding='utf8'))
oldchecks=read(A/'literature/evidence.tsv')
usage='SDR结构|命名|小麦组装|光学图谱|多倍体表达背景|原S1第3484项及左右锚|Svevo新版|TaFAR4酵母实验|比对|建树|模型选择|相似性检索|密码子模型|BH|发育表达背景|Kronos数据|基序库|版本63|PRJEB5314|通路来源|三条原构建体|植物分类先例|预印本41名，无逐座映射|节节麦FAR|仅TaFAR1实验及染色体臂|其他FAR实验|模块背景|育性背景|7BS历史|重排比较|不同材料组装|易位与倒位背景|复制背景|正文提及0903900，非因果|AL8/78 v6.0|Zavitan新版，非直接DNA|SAMC490532及GWHBFXT00000000.1|Jagger GCA_903993795.1及LR862511.1'.split('|')
refs=[]
for r in rows(F/'references/order.tsv'):
 i=int(r['source']);v=r['reference'];n=r['number'];assert ls.count(n+'. '+v)==1
 nums=[j for j,s in enumerate(ls) if any(n in z.split(', ') for z in re.findall(r'\[([0-9, ]+)\]',s))]
 assert nums
 x=meta.get(str(i));doi=re.findall(r'doi.org/([^)]+)',v)
 evidence='提供方登录号或资源记录'
 if x:
  assert doi[0].lower()==x['DOI'].lower()
  evidence='Crossref 元数据，期刊卷年优先'
 elif doi:evidence={6:'出版社及原始工作簿 aws2 第3486行',12:'Nature Methods 出版记录',25:'PubMed 26220905'}[i]
 if doi:
  for z in oldchecks:
   if z['doi'].lower()==doi[0].lower():evidence+=' / '+z['checked']
 if i==34:evidence+=' / PMC13746720 全文'
 refs.append(dict(r,doi=doi[0] if doi else 'NA',usage=usage[i-1],check=evidence,lines=','.join(map(str,nums)),scope='题录与引文用途，非逐篇全文复审'))
tab(F/'Reference_Validation.tsv',refs)
assert len(refs)==38
figdata=[]
for i in range(1,7):
 paths=sorted(P.glob(f'F{i}*.tsv'));leg=next(s for s in ls if s.startswith(f'**Figure {i}.'))
 for path in paths:
  figdata.append(dict(panel=path.stem,source=path.as_posix(),rows=len(read(path)),script='scripts/figures.py',legend=ls.index(leg),ids=','.join(tags[ls.index(leg)]),pdf=f'figures/main/Figure_{i}.pdf',svg=f'figures/main/Figure_{i}.svg',png=f'figures/main/Figure_{i}.png',dpi=360))
tab(F/'Figure_Index.tsv',figdata)
print(len(track),len(xref),len(refs),len(figdata))
