"""人工裁定与数据源合并。分隔符只在脚本内使用，输出均为仓库相对路径。"""
from check import *
aliases=dict(B=S/'phase05b/expansion',T=S/'phase05b/tree_sensitivity',P=S/'phase05c/full_analysis',X=S/'phase05d/final_analysis',Y=Y,A=A,C=C,U=U,D=D,V=V,G=S/'phase03b2',H=S/'phase04e',R=S/'phase05e/review',Z=Path('.'),S=S)
def paths(x):
    out=[]
    for z in x.split():
        q=aliases[z[0]]/z[1:]
        assert q.is_file(),q
        out.append(q.as_posix())
    return ';'.join(out)
def parse(s):return [l.split('|') for l in s.strip().splitlines()]
def data():
    records=parse("""
Q01|01|A|范围|Which genomes were comparable?|Seven Triticeae references were compared using matched release 63 assemblies and annotations.|9材料45核心压缩件及4补充，At/Os仅开发|Zdatabase/metadata/genome_manifest.tsv Zdatabase/metadata/cross_file_consistency.tsv Zdatabase/metadata/genome_catalog.json|同组装交叉QC|同一品种多版不增样本|七套正式参考齐备|每材料一个基线|倍性与注释史混杂|Ensembl Plants 63|参考范围内|种群频率|Methods S1
Q02|02–02C|B|范围|How were assignments evaluated?|Small validation panels support a provisional screen with uncertain family-specific sensitivity.|At/Os开发，严格对照10/10阳性、0/8阴性误纳|Sphase02c/reports/SDR_Identification_Protocol_v0.3.md Sphase02c/benchmark/panel_metrics.tsv Sphase02c/reports/HMM_Calibration_Report.md Gconfig/v03_execution_snapshot.yaml|HMM、相似性与架构分层|历史、重建和训练集不能充当独立阳性|冻结执行口径可复查|原始家族HMM缺口，B12开发仅2目标簇|训练近缘与阈值偏差|Moummou 2012|条件鉴定|统一灵敏度|Methods R1 S1
Q03|03A–03B2|A|范围|Which loci entered comparison?|Four families contributed 316 strict loci nested within 393 provisional loci.|5291→2547→393⊃316，114C/117E/119C/368C严格111/142/45/18，暂定145/171/51/26|Gintegration/Triticeae_SDR_gene_catalog.tsv Gdatasets/strict_comparison_set.tsv Gdatasets/provisional_accepted_set.tsv Aaudits/selection.tsv Yfamily_calibration.tsv|全异构体后按材料、组装、gene ID归并|同一队列嵌套|五族均有七材料高置信正式家族支持，合池严格非空留四族|460A严格0，部分材料缺严格368C|筛选偏好完整模型|Moummou 2012|四族条件样本|代表超家族或事前随机选择|Abstract Methods R1 Discussion Conclusion S1
Q04|03B21–23/04C|D|边界|Can borderline proteins be assigned?|Reference composition affected the SDR73C versus SDR7C assignments.|22座58异构体，19暂归73C、3未定|Sphase03b23/locus_adjudication_overlay.tsv Sphase04/04C/boundary_candidate_reassessment.tsv Sphase04d/05_transcripts/disputed_transcript_models.tsv|参考删减和分裂比较|同一批序列|部分支持73C侧|全长转录本不足|共享参考簇影响|冻结v0.3边界专题|归档|新增正式家族|Archive
Q05|03C/05B|B|范围|Are family trees stable?|Strong splits persisted unevenly after changing protein models.|15可估场景，严格四树114/145/48/21叶，56座T与E异序|Sphase03c/scenario_summary.tsv Ttree_comparison.tsv Tisoform_replacements.tsv Ysplits.tsv|无根ML，SH≥80且UF≥95，配对重比对|替换共享其余叶|114C/117E/119C保留58/68、90/99、15/26强分裂|119C RF 0.378，368C无替换|比对列与末端变化|IQ-TREE 2，旧稿9–11|模型敏感性|无根树判祖先方向|Methods R1 S2
Q06|04A/04D|B|同源|How did additional competitors affect pairing?|Additional competitors reduced candidate orthology counts without changing group membership within cohorts.|19847查询×库，严格1426→1445双侧、353→350候选，暂定2459→2487、537→533|Sphase04/04A/pairwise_evolutionary_evidence.tsv Sphase04d/01_methods/relationships_before_after.tsv Ydowngraded.tsv Pversion_sensitivity_summary.tsv|解除命中上限，无序对去重|04D主，04A同队列敏感性|7次降级为4对|启发式搜索仍可漏|多对多同源|DIAMOND，旧稿12|候选正交|一对一真值|Methods S3
Q07|04D/04E|D|注释|Do other gaps have local evidence?|Independent Svevo annotations support two candidates while full transcript structures remain unresolved.|11窗25投影合7区域，重点G04/05/07|Hcandidate_independent_assembly_GFF.tsv Hrna_junction_by_run.tsv Hcandidate_transcript_evidence.tsv Sphase04d/02_annotation/Report.md|同位、剪接与独立注释|Svevo同品种|G04、G05新版高可信，G04共享GT–AG|G05两模型无直接转录，G07有局部共享与末端线索|竞争剪接|Svevo Rel.2.0|另案归档|加入六座或计丢失|Archive
Q08|05B|B|范围|Which structural differences persist?|SDR117E had the longest median protein and SDR368C a single-exon median under both inclusion rules.|316座784模型，E外显子5/10/6/1，aa 308/498/351/290.5|Blocus_features.tsv Bchromosome_denominators.tsv Sphase05b/sensitivity/cohort_trait_statistics.tsv Ydual_domains.tsv Ydomain_exception.tsv|E逐座中位数，对照R/T和暂定|架构参与纳入|严格117E双域142/142|暂定171中157双命中仅156双覆盖|注释截短及门槛|Moummou 2012|条件架构|结构证明催化|R1 Discussion S1
Q09|05C|B|同源|Which copies are represented?|Complete subgenome representation and expression triads overlapped only partially.|187/227组，Ta严格完整12与15三边组交10，179槽位176座|Pcopy_retention_summary.tsv Pcopy_slot_detection_audit.tsv Yslots.tsv Ytriad_crosswalk.tsv|按组核槽，目标按组装去重|同座可跨组|143严格槽143座，36暂定独有槽33座|261已搜单元无确认|投影失败或旁系竞争|旧稿表S3–4|现存代表性|祖先剂量或缺失率|S3
Q10|05C/05E|B|空间|What is the unit of local clustering?|SDR114C contributed 79 of 123 local edges and involved 55 loci in 17 clusters.|125历史关系中40串联、83近端、2未定，123边117座44簇|Pduplication_pair_registry.tsv Yedge_interpretation.tsv DCluster_Locus_Registry.tsv|同染色体无序对，编码秩差1或2–10，连通分量|多边共享座|前三簇35/79|P1995、P2652跨染色体|重排或保留|麦族复制 10.1016/j.xplc.2021.100268|55/111参与，空间分母110|79次复制|R2 Discussion S3
Q11|05C|B|同源|Which rates were estimable?|Qualified priority pairs showed low median coding divergence ratios over aligned regions.|394→380→336→288，26组余19，族中位0.0677–0.1288；历史125→117→112→56|Ppairwise_rates.tsv Pfamily_rate_summary.tsv Prate_filter_sensitivity.tsv Yrate_flow.tsv Yedge_interpretation.tsv|CODEML ≥150密码子且覆盖≥80%，0.01≤dS<2，同义改变≥5，组内再组间|对共享组，局部按簇|54合格局部边31簇，另2未定|58高dS标记可重叠，浅分化被截断|缺口删除保守偏差|PAML，旧稿13|可比区段约束相容|强弱排名、定年|Discussion S4
Q12|05D|D|功能|What can expression resolve?|Spike was the most frequent peak organ for eligible SDR117E loci in Chinese Spring.|95×15均值，85达1 TPM，117E穗21/37，去6冲突后18/32|Xexpression_matrix.tsv Xfamily_expression_summary.tsv Yatlas_sensitivity.tsv Xkronos_focal_expression.tsv AExpression_Mappability_Feasibility.md|阶段均值、并列器官去重|PRJEB5314均值，Kronos另品种|去冲突广度2→3仍穗峰|Kronos两条目24样本零值，原生Svevo和PRJNA780107阻塞|多重比对、取样差异|WheatOmics 2.0，GSE216253|描述组织背景|差异表达或沉默|R5 S5
Q13|05D|D|功能|Do upstream matches imply regulation?|Upstream motif hits overlapped extensively.|311/316，2/1 kb命中8247/4489，去重6044/3445|Xpromoter_intervals.tsv Xcis_element_summary.tsv Yintervals_1000.tsv Yintervals_2000.tsv|805矩阵逐窗逐矩阵BH，按座和坐标合并|相邻矩阵与链重叠|有候选区间|5窗不可用|背景和边界依赖|JASPAR 2024|序列命中|调控验证|S5
Q14|05D|D|功能|How broad was functional coverage?|SDR117E accounted for all eligible Chinese Spring biological-process targets.|GO 283/316，Ta BP 39/56664、MF 95/69910、CC 21/49754为目标/背景数，KEGG通路Ta 51、Hv 29|Xenrichment_background_audit.tsv YTa_GO.tsv YGO_tails.tsv YKEGG_tails.tsv|单侧超几何，按材料队列及域BH|注释传播与分类同源|蜡相关通路27/51和18/29|五材料无合格KEGG映射|覆盖偏倚|BioMart 63、KEGG|合格子集|独立功能验证|S5
Q15|05D/06A|B|功能|Which published proteins match exactly?|TaFAR4 matched exactly in the original three-construct comparison. The wider eight-sequence panel also matched TaFAR5.|3中1，Ta 8中2全同唯一，Aet 10中3|Xfunctional_reference_mapping.tsv Apilot/legacy_summary.tsv Aprior_FAR_mapping_summary.tsv|整蛋白全同及竞争|原三条与扩展重叠|AMR68894.1→TraesCS5A03G1240000.1.CDS，AID81988.1→TraesCS4D03G0014500.1.CDS|TaFAR2、3仅近似|近缘底物分化|Wang 2017、Chai 2018|构建体对应|推断焦点内源产物|R5 S5
Q16|06A|E|原创性|Can old FAR members be reconciled?|All 41 published names were recovered but none had a traceable source sequence in the retrieved material.|41/41名称、0/41序列，Ta严格39暂定41|Aprior_FAR_gene_crosswalk.tsv Aprior_FAR_mapping_summary.tsv Aprior_FAR_source_manifest.tsv|图名顺序与双向逐名台账|独立八条不能代替旧表|旧图可读|缺版本化Table 1或FASTA|名称重用|Shi 2018 10.1101/424739|成员关系BLOCKED|逐基因查重完成或发现新基因|Introduction Discussion S5
Q17|04E/05B/06A|B|同源|Which SDR117E positions coexist?|Both configurations occur in extant tetraploid wheat materials with unequal model support.|七树4A两叶、7A四叶，±50锚Ta 20/18、Td 12/12、Tdic 12/10|Ysplits.tsv HSDR117E_Local_Synteny.tsv Aaudits/focus.tsv YIndependent_Locus_Models.tsv Pfocal_Td7A_common_codon_audit.tsv|无根分裂及双翼顺序|Svevo两版同品种|Ta与Td两侧均有，Tdic严格7A及暂定4A|Tdic ±1 Mb仅0/4，Td7A .1/.8在478密码子差1同义位|移动或差异保留|Dvorak 2018|现生共存相容|排他Ta–Td 7A姐妹或定年|R5 S6
Q18|06A|A|同源|Where is the Zavitan locus?|The published block 7 assignment includes TRIDC4AG058480.5 distal to the breakpoint interval.|右锚至基因起点9880673 bp，S1编号3484|Aliterature/Dvorak_S1.tsv Aliterature/coordinates.tsv Aaudits/Zavitan_GFF.tsv Aaudits/projections.tsv|1基闭区间，gene与转录本分列|原表已有|.5区块7，冻结证据.4|远端边界未定，11/14各端点非连续接头|区块历史不唯一限定单基因|Dvorak 10.1007/s00122-018-3165-8|已有区块归属|焦点重叠断点或首次归属|R5 Discussion S6
Q19|06A|C|同源|Does relocation explain the pair?|Retention on a translocated segment is compatible with the observed neighborhoods.|6查询对37567蛋白，反查7D/4A/7A为985/983/981 bits|Apilot/spel_reverse.tsv Apilot/spel_hits.tsv HSDR117E_Evolutionary_Models.md|双向候选比较|单个B近缘材料|首位共享|拓扑未定根，竞争接近|古复制、差异保留或转换|Dvorak 2018|仅备选解释|特定供体、方向、祖先状态|Discussion S6
Q20|06A/06D|B|空间|Is group 2 enriched?|Group 2 carried 78 of 110 placed SDR114C loci against a matched expectation of 18.08%.|111中110可定位，375806机会，70.91%，3.92倍，Holm P=0.00032|DOpportunity_Set.tsv Ddata/unplaced.tsv DSpatial_Null_Model_Results.tsv DMultiple_Testing_Results.tsv Ddata/main_draws.npz DProtocol.md|A分层99999次无放回配置，单侧加一，32项Holm|探索后原七参考锁定|零次达观察值|119C亦显著17/44，P=0.0105|共享祖源和未测可调用性|Moummou 2012，Zhu 2026|当前参考富集|独有、独立确认|Abstract R2 Discussion Conclusion S7
Q21|06D|B|空间|Is local proximity enriched within chromosomes?|Half of the placed SDR114C loci had a local partner against an expectation of 9.73%.|55/110，5.14倍，Holm P=0.00032|DSpatial_Null_Model_Results.tsv Ddata/strata.tsv DMultiple_Testing_Results.tsv Ddata/secondary.tsv|B另固定染色体，秩差1–10，99999次|同一机会池，伙伴非独立|局部偏离超出染色体组成|117E 43/134、119C 14/44也显著|注释密度、祖源|麦族复制研究2021|局部邻近|复制率或独立谱系重复|Abstract R2 Discussion Conclusion S7
Q22|06D|B|空间|Do three clusters dominate?|Removing the three largest edge contributors left 62 of 94 loci on group 2 and 39 with partners.|41情景×A/B，去18机会后375788，余44边14簇|DRobustness_Analysis.tsv Ddata/scenario_strata.tsv Ddata/candidate_scenarios.tsv|原秩，去闭区间，9999次|敏感性未入主Holm|六种并列组合相同|前三贡献35边|其余区段仍相关|06A固定次序|去簇后仍偏离|额外独立主检验|Abstract R3 S7
Q23|06D|B|空间|How does weighting affect inference?|Both block-weighted intervals included zero under the broadest linkage scenario.|110座→72/43/14块，最大宽块42座|DAncestral_Block_Registry.tsv Ddata/effects.tsv Ddata/block_bootstrap.tsv DCluster_Microsynteny.tsv|逐座差块内均值后块等权，2000次整块自举|853关系有多对多连接|较窄两情景区间为正|宽A 17.81 [−3.46,44.59]、B 10.76 [−0.96,25.66]百分点|宽合并亦可能过度连接|06D协议敏感性|估计对象改变|祖源已完全控制或14个独立祖先|Abstract R3 Discussion Conclusion S7
Q24|06D|B|保留|Which copy groups persist?|Two cross-lineage splits were recovered with concordant local order in all eight informative segments.|组I 11座A/B/D/H/R，组II 8座A/B/H/R|Dtrees/main.treefile Dtrees/codon.treefile Dtrees/iso.treefile Dtrees/extended.treefile Dtrees/tips.tsv Ddata/copy_order.tsv Ddata/order_pairs.tsv Ddata/projected_clades.tsv|共同叶投影，无根UF支持|四树共享78主叶|100/100/100/100与99/100/100/99|II未见D，Hv须反向|取样及组装缺口|06D Novelty_Audit，Zhu 2026|八段相对顺序|D谱系已丢失|Abstract R3 S8
Q25|06D|C|保留|What explains conserved order?|The splits and local order support retention of ancestral neighboring copies.|19座中16座同段成对，38接头14含N、55跨度5含N|DCluster_Microsynteny.tsv Ddata/junctions.tsv DCluster_Locus_Registry.tsv Ddata/split_audit.tsv DGene_Tree_Reconciliation.tsv Ddata/iso_pairs.tsv Ddata/coverage_check.tsv Dtrees/main.treefile Dtrees/codon.treefile Dtrees/iso.treefile Dtrees/extended.treefile Dtrees/QC.tsv Dtrees/subgenomes.nwk Ddata/windows.tsv|分裂和顺序交叉核，17根×2拓扑×2树|按Tu与A/H/R选分裂，探索性|77叶复核100/99|竞争同源、浅枝低支持、异构体改变差异|独立局部变化、差异保留、转换|麦族复制研究2021|支持保留解释|祖先整簇、精确拷贝数、复制次数或转换断点|Abstract R3 Discussion Conclusion S8
Q26|06D|B|保留|What recurs in extra material?|Additional materials supported local SDR114C-like neighborhoods.|长穗37152蛋白10座7在Chr02局部3，Jagger 7座左右13/18锚|DIndependent_Material_Validation.tsv Ddata/long_hmm.tsv Ddata/holdout_members.tsv Ddata/holdout_anchors.tsv Dinput_manifest.tsv Ddata/Jagger_DNA.tsv|B10双阈值与反查，Jagger逐座相位及翻译|长穗三参照仅一材料，Jagger同种|7/7翻译相符|无全群机会匹配|投影注释或共享单倍型|GWHBFXT00000000.1，GCA_903993795.1|局部复现|完整严格鉴定或全群独立确认|R3 Discussion S8
Q27|06A/06C|B|表观缺失|Is coding potential present?|Six provisional SDR368C loci contained complete candidate open reading frames.|38定向窗口中6主候选，Zavitan四座与AL8/78两座|AAnnotation_Recovery_Pilot.tsv CCandidate_Locus_Registry.tsv CIndependent_ORF_Validation.tsv CFrozen_Rule_Replay.tsv Cdata/isoforms.tsv Cdata/old_cdna.tsv CAnnotation_Recovery_Classification.tsv|局部动态规划与06A比坐标和CDS指纹，相关规则重放|两算法共享Ta引导与旧DNA|6/6一致，无N或内部终止|2A旧短模型自带起止，其他起点未证|异构体或非典型起始|Yi 2026，AL8/78 v6|候选ORF|六个功能基因恢复|Abstract R4 Discussion S9
Q28|06C|B|表观缺失|Which candidates have independent DNA support?|Both AL8/78 intervals matched the v6 assembly exactly.|AET2Gv20730300 2471 bp，AET5Gv20030600 885 bp|Cdata/AL8_v6.tsv CAssembly_Crosswalk.tsv CEvidence_Grade_Matrix.tsv Cdata/anchors.tsv|区间含内含子及两侧各100 bp另查|同材料不同组装|局部同序同序向|四Zavitan缺同版独立DNA，Dryad模型未核|局部同序不能确定起始|10.1093/g3journal/jkaf042|编码区有跨版支持|官方模型完整|Abstract R4 Discussion S9
Q29|06C|A|表观缺失|How much do counts depend on inclusion?|Adding only assembly-supported candidates would change SDR368C from 18 to 20 loci and occupancy from five to six references.|冻结18/316、26/393，反事实20/318、24/322|CFamily_Count_Sensitivity.tsv CEvidence_Grade_Matrix.tsv CFrozen_Rule_Replay.tsv CProtocol.md|按原ID集合并集，L1/L2/L4加算法一致|六座已在核心暂定|5/7→6/7，上界7/7|要求完整L3则零增量|严格零值可来自模型过滤|既有组装与本项目重放|条件计数，严格零不足判丢失|修改正式名单或向393加六|Abstract R4 Discussion Conclusion S9
Q30|06C-S|E|表观缺失|What RNA support survives competition?|Local reads support the added 2B segment and first junction. The second junction remains ambiguous.|8 run 10前缀2849511端，30局部24无该竞争|UTranscript_Followup.tsv Udata/RNA_segments.tsv Cdata/transcript_summary.tsv CEvidence_Grade_Matrix.tsv|连续≥60 nt、Q20、≤1错配竞争|缓存重查无新材料|[83,184)及J1两个起点|首83 nt未覆盖，J2有2A竞争，六座无全长无特异功能|同源错配及不完整注释|ENA DRR842311/316/318|完整结构未解析|两个连接均特异或拼成全长|Abstract R4 Discussion Conclusion S9
Q31|06C-S|D|表观缺失|What does the offset pattern establish?|A recurring offset in released segments had counterexamples and an unresolved cause.|36座87记录448段，401唯一，去重239，29/5/2|UOffset_Pattern_Recheck.tsv UIndependent_CDS_Extraction.tsv UAssembly_File_Consistency.tsv UIndependent_Control_Results.tsv Udata/segments.tsv|左端投影众数，右端诊断|独立实现共享发布文件|同向等距28/28，996点为发布CDS终止三联体|五反例两未定，缺同版DNA和索引|坐标、索引、跨版插缺或版本混用|Yi 10.1038/s41588-026-02808-3|UNRESOLVED|全基因组异常或按22修序列|Discussion S10
Q32|04E/06C|D|边界|How does architecture affect eligibility?|Alternative architecture filters changed eligibility among provisional SDR460A loci.|122座A/B/C为0/98/105，六PIP单门0/6及6/6|CSDR460A_Architecture_Audit.tsv Cdata/architecture_panel.tsv Cdata/PIP_papers.tsv Harchitecture_confusion_matrix.tsv|B32与PF05368 GA覆盖≥60%，C去门|阳性有开发近缘|B单门106座，合并其他要求98|两个未标记IFR-like也过，近缘阴性不足|域与家族分数相关|PIP原文见逐序列表|独立校准BLOCKED|B正式改进或第五家族|Methods S1
""")
    claims=[];state=[]
    for id,stage,level,q,question,en,n,src,method,ind,sup,against,alt,lit,allow,ban,place in records:
        src=paths(src)
        claims.append([id,en,q,level,n,src,method,ind,sup,against,alt,lit,allow,ban,place,question])
        state.append([stage,id,q+' · '+question,level,n,method,sup,against,alt,allow,ban,place,src])
    table('Final_Claim_Traceability.tsv','claim_id proposed_english topic grade denominator evidence method independence support contrary alternatives precedent allowed prohibited placement question',claims)
    return claims,state

def reconcile(claims,state):
    by={r[0]:r for r in claims}
    out=[]
    decisions=parse("""
KEEP|01 03 16 18|保留分类史，补充旧名与已报道区块
UPDATE|03 27 29|保留嵌套数，零值拆成冻结与两个独立情景
KEEP|08|每千编码座与原始总数分开，排序移补充
KEEP|08|保留E中位数，R和T另列
KEEP|08 32|区分157双命中和156过覆盖，披露纳入依赖
UPDATE|05 24|全族树作背景，新增第2群共同叶分裂
UPDATE|20 21|保留五个并列九座，更新为匹配零模型
KEEP|06|04D主，7记录去重4对，旧04A作对照
KEEP|09|12个完整组与15组三元组交10
KEEP|09|179槽位176座，未核验不计缺失
UPDATE|10 22 23|保留125与123之别，加入大簇移除和块权重
KEEP|11|保留288对19组，移表不比家族强弱
KEEP|11|54局部合格边和两未定边分列
KEEP|11|留组范围及高dS标志重叠入补充
UPDATE|17 18 19|拆分既有区块、基因位置及起源假说，见L181专项
KEEP|17 11|.1与.8分开，低dS不合格
KEEP|12|冲突敏感性保留，均值仅描述
KEEP|09 12|225总值中117达标，不作重复
KEEP|12|Kronos零值不移植到Svevo
KEEP|13|保留重叠命中及去重区间
KEEP|14|BP全为117E，不能独立验证
KEEP|14|仅Ta和Hv，KO与通路分母区分
UPDATE|15|三构建体与八条Ta扩展对照分列
KEEP|07|Svevo G05独立模型单列
KEEP|07|G05剪接仍待全长
KEEP|07|G04跨版证据归档
KEEP|07|共享连接不裁决特有转录本
KEEP|07|G07竞争模型归档
KEEP|07|局部读段不足定功能
UPDATE|32|补A/B/C全条件
UPDATE|32|PIP仅比较架构一门
KEEP|32|独立负例仍不足
KEEP|04|参考依赖归档
KEEP|04|争议转录本不提级
UPDATE|16|41名可追，0条可归属
UPDATE|02 03 32|写明先按可用证据选族及B12限制
UPDATE|01 03|重建06F发布指纹，旧修订提交不能替代
""")
    def add(key,loc,old,act,ids,note):
        targets=[by['Q'+x] for x in ids.split()]
        out.append([key,loc,old,act,','.join(t[0] for t in targets),note,' '.join(t[1] for t in targets),';'.join(dict.fromkeys(p for t in targets for p in t[5].split(';')))])
    prior=read(V/'Revised_Claim_Traceability.tsv')
    assert [r['claim_id'] for r in prior]==[f'E{i:02}' for i in range(1,24)]+['A-C'+str(i) for i in [12,13,14,15,16,17,21,22,23,24,25]]+['R-N01','R-G03','R-S08']
    for r,(act,ids,note) in zip(prior,decisions,strict=True):add(r['claim_id'],r['lines'],r['unit'],act,ids,note)
    manuscript=(V/'manuscript/manuscript_revised.md').read_text(encoding='utf8').splitlines()
    for line,act,ids,note in parse("""
1|UPDATE|20 29|标题改双主线
7|UPDATE|20 21 23 25 28 29 30|删除旧摘要中FAR主位，加入跨零和无全长
19|UPDATE|03 23 29|改为统一问题，说明探索在先
53|UPDATE|18|区分基因与转录本坐标
65|UPDATE|15 16|扩面板另列，保留未取得旧表
88|UPDATE|27 28 29|零值后加两个情景，禁止计入正式名单
104|UPDATE|10 20 21|参与率55/111与空间55/110并列
133|KEEP|17|保留完整叶集合和较大侧低支持
137|UPDATE|18|90 bp来自.2与gene起点，距离数正确
139|KEEP|17 18|投影端点不是断点实测
159|UPDATE|15|唯一匹配限三构建体
169|UPDATE|16|图名恢复，旧序列仍不可归属
173|DOWNGRADE|23 25|把重复集中改为参考内观察，宽界跨零
179|KEEP|17|现存四倍体共存不用于定年
181|REMOVE|18 19|删除首句overlap，区块内、断点外
183|UPDATE|19|七参考无直接供体，另有B近缘探索未分辨
195|UPDATE|20 23 25 29 30|结论回到空间和模型，移出构建体
300|UPDATE|18|旧图4D改成区块和断点双轨
"""):
        add('L'+line,line,manuscript[int(line)-1],act,ids,note)
    for id in '20 21 22 23 24 25 26 27 28 29 30 31 32'.split():add('NEW'+id,'—','旧稿无此完整检验或证据层','NEW',id,'仅按对应等级写入')
    add('06C-J2','06C图2','精确匹配规则下第二连接有1起点','DOWNGRADE','30','旧稿后新增的冲突，06C-S优先，保留历史计数及2A竞争')
    table('Historical_Claim_Reconciliation.tsv','source_id lines prior_scope_or_text action claim_ids decision revised_english sources',out)
    issues=read(S/'phase05e/review/Review_Issue_Register.tsv')
    answers={r['id']:r for r in rows(V/'Review_Response_Register.tsv')}
    assert len(issues)==len(answers)==25
    ids='10 17 03 29 17 17 20 08 09 06 09 11 12 13 14 03 22 16 18 15 17 20 14 24 08'.split()
    ledger=[]
    for r in issues:
        x=r['id'];a=answers[x]
        cid='Q'+ids['G01 G02 G03 G04 G05 G06 G07 G08 S01 S02 S03 S04 S05 S06 S07 S08 S09 N01 N02 N03 W01 W02 W03 W04 W05'.split().index(x)]
        assert a['result']==('通过，旧表映射未决' if x=='N01' else '通过')
        ledger.append([x,r['priority'],r['problem'],a['action'],a['remaining_limit'],cid,by[cid][14]])
    responses=parse("""
19|近缘反查冲突保留，删除供体结论|未定根，不启动06B
18|焦点在断点以远，S1已有归属|区块远端未定
03|列五族条件和严格零|样本非随机
02|披露B12只有两个目标簇|独立校准仍阻塞
16|41名与0可归属分列|缺旧表，未完成逐基因排重
23|同参考探索与额外材料局部分开|祖源无法完全控制
29|逐座叠加，双情景分开|转录结构仍未定
25|已去大簇并核八段，额外材料限局部|无全群同口径盲验
11|给出筛选漏斗与重叠标记|不外推选择强弱
12|仅描述均值和冲突敏感性|无重复层归座审查
15|构建体与内源证据分列|内源产物未证
03|正文直称队列与模型|06F校样查阶段号
24|见六幅主图与图源表，含尺度和不确定性|06F查缩印稿
18|已有区块、定量增量及假说分列|有限查新不称首报
""")
    for r,(i,action,limit) in zip(rows(A/'Reviewer_Issue_Matrix.tsv'),responses,strict=True):
        ledger.append([r['编号'],r['严重度'],r['问题'],action,limit,'Q'+i,by['Q'+i][14]])
    table('Review_Crosswalk.tsv','issue priority problem response_or_limit remaining claim_id placement',ledger)
    changes={
    '02':'原始HMM和独立近缘校准不足','04':'独立参考及全长不足','07':'缺完整分子','12':'原生Svevo及PRJNA780107受阻','14':'五材料无同版KEGG映射','16':'需Shi原表或版本化序列','18':'精确远端未定','19':'缺可定向证据','23':'无全机会祖源映射','25':'缺连续接头与定根证据','26':'缺全群同口径独立背景','28':'缺Zavitan同版DNA及v6注释核对','30':'无可归座全长分子','31':'同版DNA及索引缺失','32':'缺独立近缘对照'}
    for r in state:
        r.extend([changes.get(r[1][1:],'本项限定结论无新增外部依赖'),','.join(x[0]+' '+x[3] for x in out if r[1] in x[4].split(',')) or '沿用历史边界'])
    for stage,id,grade,name,n,method,finding,limit,alt,allow,ban,place,src,block,update in parse("""
05A|H01|A|规划|覆盖审计|分层主张|划分结构、复制及表达任务|历史待办已过期|参考快照滞后|仅作路线依据|作为最新结论|Archive|Sphase05a/Analysis_Coverage_Audit.tsv|无|05B–D接替
05E-1/2|H02|A|组版|5主图10组补图|历史登记|英文初稿和版式|存在旧关系标签|图文版本不同|作源文件|当最终稿|Archive|Sphase05e/layout/figure_index_final.tsv|无|3B取代
05E-3A/3B|H03|A|模拟评审|4视角25项，12项P1|逐条复核|6项P1解决6项限制|非外部评议|审查后新增证据|保留审稿链|称已外审|Archive|RReview_Issue_Register.tsv VReview_Response_Register.tsv VRevised_Claim_Traceability.tsv|无|见Review_Crosswalk
06A|H04|D|选题|同七参考999次|简单配置|定位两重点|不可独立确认|选择偏倚|披露探索史|伪称预注册|Methods|ASDR114C_Cluster_Analysis_Design.md|无|06D主结果替换
06A|H05|F|焦点重叠断点|L181|原表核位|断点外且block 7已有记录|不能推供体|区块与断点混用|删除overlap|首次定位|Remove|Aliterature/Dvorak_S1.tsv Aaudits/manuscript_sentences.tsv|无|REMOVE Q18
06C-S|H06|F|2B第二连接唯一|1起点|1错配竞争|精确命中仍在|归座不稳|2A近缘|降级|两连接均排他|R4|Udata/RNA_segments.tsv|缺全长|DOWNGRADE Q30
06D|H07|E|全群外验|两额外材料|局部锚|局部可判|全群BLOCKED|同种共享|限局部|独立全群确认|Discussion|DIndependent_Material_Validation.tsv|全基因组匹配背景未建|Q26限定
"""):state.append([stage,id,name,grade,n,method,finding,limit,alt,allow,ban,place,paths(src),block,update])
    table('Final_Scientific_State.tsv','stage id question grade scope method resolved unresolved alternative allowed prohibited paper sources external_limit revision',state)
if __name__=='__main__':reconcile(*data())


