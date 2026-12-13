from integrate import *
import os
def plan():
    claims={r['claim_id']:r for r in rows(E/'Final_Claim_Traceability.tsv')}
    def refs(ids):
        ids=['Q'+i for i in ids.split()]
        return [','.join(ids),';'.join(dict.fromkeys(p for i in ids for p in claims[i]['evidence'].split(';')))]
    def emit(name,header,template):
        table(name+'.tsv',header+' claim_ids evidence',[r[:-1]+refs(r[-1]) for r in parse(template)])
    emit('Final_Figure_Plan','figure english_title layout key_readout guard source_keys',"""
F1|Four families in seven reference assemblies|双栏。A按材料并列实心严格与空心暂定，B四族蛋白长度及外显子中位数，C代表域|111/142/45/18及145/171/51/26|不堆叠嵌套集，代表架构标E和选择条件|3B-1,3B-2,3B-S1|03 08 32
F2|Chromosome group and neighborhood enrichment|双栏。A第2群七材料原始坐标轨道，B四族×七群和伙伴热图，C突出两项倍率|78/110和55/110，18.08%和9.73%，两项校正P=0.00032|另注未定位10座，A不锁染色体、B锁定，32项完整展示|3B-3,D-1|20 21 10
F3|Cluster removal and shared ancestry|双栏。A标三簇35边，B去簇与留谱系，C两个并排森林图，零线与共同尺度|62/94和39/94；72/43/14块六个区间全部标数字|点范围与自举区间分行，宽界跨零同等醒目，非置换分位数|D-2,3B-3|22 23
F4|Local order of two SDR114C copy groups|双栏整页。A四区段方向箭头，B缩略无根分裂附四树支持，C其余四对顺序矩阵，D两材料局部证据|11与8叶，8/8，Hv反向，长穗3与Jagger 7|含N断线，线连组别，拒绝唯一正交图意，标B10与锚左右数|D-3,D-4,D-5|24 25 26
F5|Coding models and independent evidence at six loci|双栏。A六轨旧与候选等比例，B两个v6区间，C放大2B读段与2A竞争|2471/885 bp，首83 nt空白，J1两个起点，J2竞争|正负链、坐标原点、模型ID和证据层分开；新版GTF用虚线|C-1,C-2,CS-RNA|27 28 30
F6|Apparent absence under alternative inclusion rules|单栏。四行七列材料计数矩阵，右侧并列家族总量、四族数与占用数|18/316与26/393冻结，20/318与24/322反事实|分框无累计箭头，完整转录要求增量0，Td与Tu另两座标灰|C-4|29 30
""")
    emit('Supplementary_Material_Plan','bundle content figure_or_table unit checks',"""
S1|材料版本、全套ID主键、选择漏斗、模型及排除理由、460A架构面板|表及纳入图|材料×组装×座×异构体|E/R/T、结构门依赖和独立性|01 02 03 08 32
S2|四族完整无根树与模型替换|四页树及分裂表|叶、分裂|编号和高亮行复核，分离06D树|05
S3|04A/04D前后对照，槽位、三元组和局部边|表与染色体明细|无序对、组、目标|125拆123及2，重复目标显式保留|06 09 10
S4|密码子、dS截断、合格与失败对、Td 7A|表及过滤热图|组或关系内簇|浅分化不报正式比值|11 17
S5|表达矩阵及冲突、启动子、注释背景、FAR对应|表为主，保留组织热图|基因、条件、窗口、构建体|BH分组，Shi与独立来源分开|12 13 14 15 16
S6|4A/7A实际叶、组装投影、Dvorak坐标与竞争|双轨定位图及表|基因和转录本|区块7轨与断点夹区分开|17 18 19
S7|机会集、排除ID、抽样种子、32检验、41情景、整块映射与效应|表和可下载计数数组|机会座、配置、块|保存抽样复核脚本及完整尾频|20 21 22 23
S8|八区段、全树和比对、替换叶、窗口、含N接头、外部锚及反查|完整树、Newick与逐座表|叶、关系、区段|68种协调保留未定节点，外部材料不重复计|24 25 26
S9|六座编码模型、第二算法、反事实ID、RNA及38座筛查|分级表与区段表|座、读端及同源竞争|6主、3探索、29未重放，旧J2加降级列|27 28 29 30
S10|Zavitan发布文件与偏移反例|仅表|36座、87记录、448分段|主左端与右端诊断并列，未取同版DNA|31
""")
    emit('Section_Evidence_Map','section argument display constraint',"""
Abstract|提出一个问题并给两个定量回答|F2–6|同参考、宽界跨零、六座无全长|03 20 21 22 23 24 25 27 28 29 30
Introduction|植物分类与多倍体历史引出两个尺度|无|先例明确|03 16 18
Methods|从全异构体到座和可定位层，定义对照与冻结|S1–4|按组装和ID追溯|01 02 03 05 06 08 09 10 11 32
Methods-spatial|两类条件抽样、块估计对象、树及外部验证|S7–8|探索后锁定|20 21 22 23 24 25 26
Methods-models|候选选择、证据层、竞争及反事实|S9–10|逐座审查非普查|27 28 29 30 31
Methods-context|保留功能与同源辅助方法|S5–6|材料与对象一致|12 13 14 15 16 17 18 19
R1|条件样本和模型架构|F1 S1–2|严格零值留待R4|03 05 08
R2|两种偏离是否共存|F2 S3 S7|限定当前七参考|10 20 21
R3|去簇、祖源与保留解释|F3–4 S7–8|竞争、根和局部独立性|22 23 24 25 26
R4|从DNA到计数，不跨越转录缺口|F5–6 S9|J2降级，预测不能代替功能|27 28 29 30
R5|用4A/7A说明坐标与祖源的差别|S5–6|仅一小节|12 15 17 18
Discussion-1|聚集、祖源相关性和局部保留|F2–4 S4|不估真实复制事件数|10 11 20 21 23 24 25 26
Discussion-2|零值成因、范围偏差及染色体历史|F5–6 S1 S6 S10|不称修复或首报|03 08 16 18 19 27 28 29 30 31 32
Conclusion|空间组织有条件支持，零值不足判丢失|无|保留解释为假说|03 20 21 23 25 29 30
""")
    dest=parse("""
1|合并|F1|堆叠柱和每千座热图分母不同，仅取组成，密度移S1
2|合并|F1|保留外显子和长度及代表域，去冗余内含子分布
3|重绘|F2 S3|全染色体点图改第2群，槽位和局部边表移出
4|重绘|S6|叶侧保留，D面板分开断点与区块，.5与.4分列
5|转补充|S5|器官峰和轨迹限均值，压缩为矩阵附注
S1|合并|F1 S1|吸收纳入差额，排除重叠保留表
S2A|转补充|S2|全族114叶，不能替换第2群78叶
S2B|转补充|S2|145叶核对实际行51–52和55–58
S2C|直接复用|S2|48叶树及结构整页保留，更新外部图注
S2D|直接复用|S2|21叶严格树完整，候选不增叶
S3|转补充|S2|异构体极端值和组内变化留明细
S4|转补充|S2|保留拓扑敏感性，列占用矩阵可下载
S5|直接复用|S4|热图只反映固定dS下的轴，补全网格表
S6|转补充|S6|分离密度与断点投影，改用窗口表
S7|转补充|S5|均值和标准化矩阵留整页，标六冲突
S8|不再使用|S5|三元组堆叠图与主线远，仅交阈值与交集表
S9|不再使用|S5|位置轨道易混同独立元件，仅交区间表
S10|不再使用|S5|截选条目条图改全检验表与背景
""")
    mapping=[]
    def register(stage,num,q,src,script,action,target,note):
        assert all(x.is_file() for x in [q,src,script,q.with_suffix('.svg'),q.with_suffix('.png')])
        mapping.append([stage+'-'+num,stage,q.as_posix(),q.with_suffix('.png').as_posix(),q.with_suffix('.svg').as_posix(),src.as_posix(),script.as_posix(),action,target,note])
    for i,a,t,n in dest:
        r=next(x for x in rows(V/'figure_index_final.tsv') if x['figure']==i)
        src,script=[Path(os.path.normpath(V/r[k])) for k in ('evidence','drawing')]
        register('3B',i,V/r['PDF'],src,script,a,t,n)
        L=V.parent/'layout'
        same=sha(L/r['PNG'])==sha(V/r['PNG'])
        register('02',i,L/r['PDF'],L/f'figure_data/{i}.json',L/'scripts/figures.py','不再使用','3B-'+i,('与修订版同图，去重。' if same else '修订版替代，禁回退旧口径。')+n)
    for d,stage,script,dec in [(C,'C','figures',"""
1|重绘|F5|六座结构轨转英文，区别注释与DNA
2|重绘|F5|2/1旧计数不可直用，叠加06C-S竞争
3|转补充|S9|38行长表转机器可读，保留未测
4|重绘|F6|条形改材料矩阵并标冻结与假设
5|转补充|S1|拆开架构单门与全部要求，补PIP结果
"""),(D,'D','plots',"""
1|重绘|F2|保留4×8热图，增加原始坐标和校正值
2|重绘|F3|保留零线，六个块区间标数字，完整情景移S7
3|合并|F4|四轨保留Hv倒向和局部尺度，补其余四段
4|合并|F4 S8|78叶缩图难读，主图摘要，全树另页
5|合并|F4 S8|三行长穗为同材料，去重并分左右锚，解释移文字
""")]:
        for num,a,t,n in parse(dec):register(stage,num,d/f'figures/F{num}.pdf',d/f'figures/F{num}_source.tsv',d/f'scripts/{script}.py',a,t,n)
    assert not list(U.rglob('*.png')) and not list(U.rglob('*.pdf')) and not list(U.rglob('*.svg'))
    for num,src,t,n in [('RNA','Udata/RNA_segments.tsv UTranscript_Followup.tsv','F5','新增2B竞争标签'),('Offset','UOffset_Pattern_Recheck.tsv','S10','反例仅入表')]:
        mapping.append(['CS-'+num,'CS','NA','NA','NA',paths(src),'NA','无原图',t,n])
    table('Figure_Source_Mapping.tsv','key stage pdf png svg source script action destination decision',mapping)
if __name__=='__main__':plan()
