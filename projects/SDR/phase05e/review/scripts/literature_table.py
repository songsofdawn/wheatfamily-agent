from pathlib import Path
import csv,json,re
U=Path(__file__).resolve().parents[1]
data="""bc,c,aa,ak|植物 SDR 分类|十种植物基因组，含拟南芥与水稻|SDR 超家族，含本文四组|HMM、相似性搜索、谱系比较|家族谱和多样化随谱系变化，117E 已有 FAR 关联|命名、家族盘点、跨基因组比较|统一到指定麦族参考和不同模型角色|不能称首次划分四家族或发现 FAR 关联|摘要及家族表
g,o,p,al|普通小麦 FAR 清单|六倍体小麦，具体组装和全体 ID 待核|TaFAR|树、比对、保守基序、启动子与表达|报告 41 个基因、六类|与 Ta 的 41 个核心暂定 117E 数目相同，方法高度重合|严格 39 座、跨参考一致性与分支可追溯|未取得成员表，不能断言同一集合或排除已报焦点|预印本，Crossref 与 NDLI 所载摘要
k,ac,am|三种小麦构建体|普通小麦及异源体系|TaFAR2/3/4|克隆、酵母与植物异源检测|三者在相应酵母测定的主要醇分别为 C18、C28、C24|活性和产物谱完全来自已有实验|按完整翻译鉴别精确和近似对应|不能据此赋予两个焦点座底物偏好|原文结果与登录号
r,af|D 基因组祖先蜡代谢|Ae. tauschii 及小麦 D 相关材料|Ae. tauschii FAR|候选检索、组织与功能分析|报告十个候选并研究其中五个|Aet 候选与功能背景|本稿 AL8/78 9 严格、11 暂定及同源组|未作旧 ID 全量对账，数量差不能解释为生物学变化|PubMed 摘要
y,p|内质网定位与蜡醇|六倍体小麦与异源材料|TaFAR6/7/8|定位、表达和异源功能|三种 FAR 参与长链初级醇形成|既有 FAR 活性与组织背景|限定本稿三种构建体作为例证|本稿不能称已穷尽已验证 FAR|期刊结果片段
x,b|叶蜡与干旱|小麦种质和转基因材料|TaFAR5、TaFAR3|GWAS、变异和分子功能试验|等位及调节差异涉及蜡组分与干旱响应|功能及调控已有直接研究|区分构建体对应与数据库表达|不能把该通路转移到焦点座|PubMed 摘要
b|育性与氧化状态|小麦光温敏材料|TaFAR9、TaFAR10|转录组与功能试验|两基因与活性氧稳态和育性转换有关|说明小麦 FAR 功能语境不止叶蜡|避免用统一蜡表型概括 SDR117E|本稿没有对应座验证|PubMed 摘要，2024 在线
z|野生二粒染色体结构|Karaca Dağ 野生二粒材料与比较图谱|染色体层级|高密度遗传图谱与比较定位|重建野生二粒染色体结构和演化|四倍体结构背景|把候选基因定位于具体注释版本|图谱不证明本稿单基因事件|期刊正文片段
d,av,aw|4A、5A、7B 重排|野生二粒、节节麦等比较参照|染色体层级|序列共线、断点区间及图谱|4AL/7BS 区间以 TRIDC4AG056470 和 TRIDC4AG056510 为界|本稿 Tdic 对 Sc 行使用同一对边界基因|焦点座与已知区段距离、跨材料对应和模型敏感性|不是新区间，也未直接证明该基因的供体|Springer 正文，synteny block 7
ab,v,av|六倍体完整组装|CS-IAAS、Kariega 及多套小麦参考|染色体层级|T2T、跨组装微共线及断点验证|比较含 4AL/7BS 边界的区域|复杂重排已有更高分辨率研究|将同名染色体上的 SDR 位点逐一追踪|未把其边界转换至 Svevo Rel.2.0|期刊摘要与图注
ba|硬粒小麦参考更新|Svevo Rel.1.0 和 Rel.2.0|全基因组|长读长等组装与注释|提供同品种新版参考|本稿直接借用组装资源|检验两个具体基因及侧翼的跨版本稳定性|不构成独立材料复现|期刊摘要
bb|同源拷贝表达|六倍体小麦多组织|全基因组同源组|转录组和同源表达比较|同源成员的相对表达依组织而变|三元组表达模式已有系统研究|把限定家族的三边集合接回组定义|无新原始转录组或显著性证据|PubMed 摘要
aq,z|麦族祖先基因组重建|麦族和小麦谱系|染色体层级|祖先基因组与重排重建|指出四倍体 4AL/7BS 为双向交换|直接影响对重排替代解释的权重|检验这一框架能否解释现有拷贝邻域|未锁定具体 SDR 拷贝在交换中的路径|期刊和 PubMed 摘要
ao,aj|7BS 同源保留|普通小麦 7BS、7DS、4AL|染色体臂|染色体臂测序、共线比较|7DS 同源拷贝可在 7BS 或 4AL 找到|4A 上出现第七群对应物有明确先例|比较 4A、7A、7D 与二倍体对应物|不能由物理染色体号直接推断 A 来源|PubMed 摘要，2011 在线
ap,ax|普通小麦易位与倒位|普通小麦分选染色体臂|染色体层级|序列比较、定位断点|定位多处涉及 4A、5A、7B 的重排|同源与非同源染色体联合解释有先例|加上特定 SDR 模型与拷贝层次|未核到本稿四座的联合论证|PLOS 论文及摘要
am,at,au,ay|4AL 已报道 FAR|普通小麦、缺体四体与异源表达系统|TaFAR1|定位、单倍型和功能检测|已将 TaFAR1 定位到 4AL|直接限制染色体尺度新颖性|KF926683.1 与本稿 4A 模型全长不同|未证明是同一座，也不能因差异就证明此前无人研究该座|摘要、原文片段、ENA 记录"""
with (U/'Literature_Comparison.tsv').open('w',encoding='utf-8',newline='')as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow('id title authors year DOI link original_reference query_ids topic references_scope family methods previous_result overlap incremental_value unresolved source_depth'.split())
 for i,s in enumerate(data.splitlines(),1):
  k=f'L{i:02}';r=json.loads((U/'literature'/(k+'.json')).read_text(encoding='utf-8'))
  title=' '.join(re.sub('<[^>]+>',' ',r['title'][0]).split()).replace('( ','(').replace(' )',')').replace(' ‐ ','–')
  w.writerow([k,title,' | '.join(r['authors']),(r['published-print'] or r['issued'])['date-parts'][0][0],r['DOI'],'https://doi.org/'+r['DOI'],{3:8,9:6,11:7,12:5}.get(i,'未引'),*s.split('|')])
