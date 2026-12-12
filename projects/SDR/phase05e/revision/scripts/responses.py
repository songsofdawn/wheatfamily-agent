from pathlib import Path
import csv
U=Path(__file__).resolve().parents[1];A=U.parent/'review';O=U/'supplement/revision'
def read(p):
 with p.open(encoding='utf-8-sig')as h:return list(csv.DictReader(h,delimiter='\t'))
def write(p,t):p.write_text(t.strip()+'\n',encoding='utf8',newline='\n')
def table(k,cols,data):
 with (U/(k+'.tsv')).open('w',encoding='utf8',newline='')as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(data)
# ID / manuscript / concrete change / trace / computational scope / residual limit
notes="""G01|41,104,129,141,179–183,296|逐边保留 P1995、P2652 原标签，改为两条跨染色体未定关系。并列 125 边涉及 121 座与 123 局部边涉及 117 座，54 条合格局部边仍在 31 簇中。|edge_interpretation edge_counts|逐边重计|材料内比值不解决旁系身份或祖源
G02|35,53,133,300；图4A、S2B、S4|按完整树分别给 L014/L055 和 L026/L064/L091/L080。诱导四元关系单独表述。七场景 SH 为 99.5–100 和 98.2–99.9，UF 均 100。|leaf_key splits|重读树叶和情景表|无根树不能定方向，7A 无排他两叶支持
G03|25–29,92,167|补入五家族到四家族的实际资格筛选及三批材料出处。460A 暂定 122、严格 0。B10/B12/B13/B27 的开发目标簇为 11/2/4/3。通用核心域或 FAR 双域是纳入条件之一。|family_entry family_calibration|重计目录|117E 校准不足，严格集架构受选择影响，不能推及全超家族
G04|73–90,167；图1、S1|按七材料列严格与核心分母。Tdic 29/65 对 Sc 41/41，36 个增量来自 Tdic，保留排除条件可重叠的说明。|cohort|沿用复核汇总|每材料一套主参考，检出率不同不能当物种缺失率
G05|49,133,141,300|区分 Td 7A 历史配对和树 .1 与 E 结构和主速率 .8。共有 478 密码子中第 32 位 GTG/GTC 不同，原比较 dS 两者均小于 0.01。|edge_interpretation leaf_key @supplement/S6/09_focal_Td7A_common_codon_audit.tsv|核对模型联接|不定年，未声称全面重判同源图
G06|135–139；图4C、S6|给出两个新版官方 ID、34 和 22 个侧翼锚，Tdic 固定物理窗为 0/4。14 行中 11 行双端可投影，9 行只对应三个近邻坐标，独立 G 模型另列。|Independent_Locus_Models Independent_Flank_Summary Breakpoint_Evidence anchors|原表交叉核对|Svevo 两版属于同一品种，未直接跨接断点
G07|102；图3A|补列 Td 2A 及 Hv 2H，五项并列九座，逐项给对应编码分母。|chromosome_peaks|筛选并列项|仅为计数集中
G08|25,92|区分 157 个双域 GA 命中与 156 个双域通过覆盖门。列出 TRITD3Av1G001870.1 的 PF07993 覆盖 49.225%。|dual_domains domain_exception|重计双域|边界模型保持原分类
S01|41–43,112,296；图3B|拆分 179 次检测与 176 座，严格 143/143、暂定独有 36/33。附 3 个目标的 6 条复用记录。|slots repeated_targets|按目标 ID 去重|未检出没有转换为缺失
S02|39,43,108；图S6B|核心双侧 2459→2487，严格 1426→1445。三条严格降级包含于四条核心降级，列四个不同对和七条队列记录。|downgraded|跨队列重计|搜索对竞争者敏感
S03|43,110,149；图S8|列明 10/12 和 10/15 两个交集比例的分母。图中十行加星，交集共享峰 6/10，全体 8/15。|triad_crosswalk|沿用逐座交集|五组三元组各跨三个严格组
S04|47–53,116–129,175；表2、图S5|并列 394/380/336/288 与 125/117/112/56，19 个保留组，58 个高 dS 标记按 52/5/1 分解。逐组剔除范围独立于重采样区间。|rates rate_flow edge_counts|重计筛选并引用剔除诊断|保留组少，未进行家族间显著性检验
S05|57,67,145–149,187|逐项列三例方向差、三例未定位命名差和译本证据。剔除后 117E 广度 2 变 3，穗峰 21/37 变 18/32。|conflicts atlas_sensitivity|复核冲突记录与敏感性|不能从均值和提供方 SD 还原独立重复检验
S06|59,67,151,191；图S9|改为模型、链及位置命中。按座和两端去重，2 kb 为 8247/6044，1 kb 为 4489/3445。标明 1610 个分检验族。|motifs intervals_2000 intervals_1000|重计保留区间|重叠区间仍相关，不能证明调控
S07|63,155–157,191；图S10|区分研究和背景有效集。117E 占 BP 39/39、MF 39/95、CC 0/21。按基因去重解释 IBA、IEA，另列 51 个通路座。|Ta_GO GO_tails KEGG_tails|按家族复核有效集|分类与注释依赖相似证据
S08|199–203；发布指纹、验证报告|标注三个提交层级与本地修订版。两份独立检出各验证 842 项，二进制 191 项按原字节。文本和 PDF 各两次改动均拒绝，恢复后通过。|@scripts/release_test.py @qa/release_test.tsv @release_fingerprints.tsv|工程实测|验证范围为清单，外部原始数据仍须另取
S09|104,173；图3C|114C 为 55/111 座，Tu 2、Sc 2R、Ta 2A 三簇占 15、10、10 边，共 35/79。|edge_interpretation @supplement/S4/06_duplication_cluster_summary.tsv|复核局部簇|聚集关系不能确定事件数
N01|13–19,67,169；文献22–25|补旧调查和 TaFAR1。对比 Ta 41 与 39/41、Aet 10 与 9/11。检索补充入口后以当前座为行，全部旧表字段保留未知，撤除任何新增成员推断。|Ta117E @references/README.md @references/shi_access.tsv @references/search_log.json|定向查新和当前队列核对|未取得旧表，跨版、全同、近似各层映射均 unresolved
N02|17,137–139,179–183；图4D、S6D|标注 [6,29–32] 的历史先例。两锚相同，左锚起点差 90 bp。焦点距右锚 9880673 bp。按组装分开，讨论易位保留。|published_interval Breakpoint_Evidence @references/added.tsv|对读文献及坐标表|已知交换不能裁定特定基因供体、路径及事件次数
N03|15,65,159–161,189；文献8、21、24–28|给三个版本化 ENA 链接。TaFAR4 唯一全同，TaFAR2/3 只有近似匹配。两个焦点均全覆盖匹配 TaFAR2，一致度 95.951% 与 95.344%。|FAR_peptides @references/bibliography.md|引用已核对翻译与匹配|异源构建体产物不外推至其他座
W01|7,131–141,179–183,195,300；图4|重构为叶集、模型、材料和已发表坐标四面板。概括为与四倍体谱系共存相容，未画供体箭头。|@figures/main/Figure_4.pdf leaf_key anchors published_interval|图件重组|现生材料不是祖先样本
W02|1–19,69–195|重构问题、比较性结果标题和讨论。项目批次号集中于方法，表达缺口按实际可观察范围表述。|@manuscript/manuscript_revised.md @qa/pages_overview.jpg|写作与组版|作者声明等需确认
W03|155–157；图S10B–C及图注|说明先取显著项源序前三与关注集并集，按 q 排序取六。GO:0102965 按 q 第三但未入展示，另列完整显著项索引。|GO_selection @figure_legends_final.md|复核展示集合|保留旧选项，不代表 q 前六
W04|图1–3、S2B、S7；图4A|保留通栏和矢量大图。按原树核正 0 基次序到 1 基行号，着色标出 51–52、55–58，附逐叶表与灰度样张。|leaf_key @qa/gray.jpg @qa/tree_detail.jpg|图件定位复测|密集内容须查大图，未模拟特定期刊印刷
W05|304；图S2–S4、S7–S9图注|补 E/R/T、A1/A3/A4、Zadoks、SD、灰格及重叠提示。未改合格图形的数值编码。|@figure_legends_final.md @supplement/README.md|图例修订|精确读数查表"""

issues={x['id']:x for x in read(A/'Review_Issue_Register.tsv')}
resolved=[];chang=[];resp=['# Phase 05E-3B 逐条审稿回复','感谢四个审查视角指出比较范围与解释问题。本回复针对内部模拟评审。L 指新版 Markdown 的 1 基行号。所有修订均保留历史统计来源。通过限定处理的条目只消除了对应文字或解释风险。原科学问题是否可判定另列。']
scope={'G01','G03','N01','N02','S07','W01'}
for line in notes.splitlines():
 k,loc,act,files,new,lim=line.split('|');old=issues[k]
 paths=[y[1:]if y.startswith('@')else 'supplement/revision/'+y+'.tsv'for y in files.split()]
 assert all((U/x).is_file() for x in paths),k
 status='已明确限制并降级'if k in scope else '已修订解决'
 chk='通过，旧表映射未决'if k=='N01'else '通过'
 code='scripts/figures.py' if k in ['W01','W04'] else 'scripts/release_test.py' if k=='S08'else 'scripts/search.py'if k=='N01'else 'scripts/manuscript.py' if k in ('W05','W02')else 'scripts/tables.py'
 paths.append(code)
 if k in ('S03','S04','S05','S07','G06','S01'):paths.append('../review/scripts/recheck.py')
 if k=='N03':paths.extend(['../review/scripts/far_check.py','../review/scripts/context_checks.py'])
 paths=list(dict.fromkeys(paths))
 loc=('L'if loc[0].isdigit()else '')+loc
 resolved.append([k,old['reviewer'],old['priority'],old['location'],old['problem'],act,loc,';'.join(paths),new,status,lim,old['acceptance'],chk])
 resp+=['## '+k+' · '+old['reviewer']+' · '+old['priority'],'**原意见**　'+old['problem']+'。','**回复**　'+act,'**修订位置**　'+loc,'**证据与操作**　'+new+'。'+' · '.join('['+Path(x).name+']('+x+')'for x in paths),'**现有边界**　'+lim+'。','**验收**　'+status+'。'+chk+'。']
 chang.append('### '+k+'　'+old['location']+' → '+loc+'\n\n'+act+'\n\n依据见 '+'、'.join(paths)+'。')
assert set(issues)=={x[0] for x in resolved}
table('Review_Response_Register','id reviewer priority original_location original_problem action revised_location evidence_and_code new_work status remaining_limit acceptance_criterion result',resolved)
write(U/'Response_to_Reviewers.md','\n\n'.join(resp))
write(U/'Scientific_Change_Log.md','# 科学修订记录\n\n旧行号以组版稿为准，新行号见 manuscript/manuscript_revised.md。原树表 y_order 从零开始，03A 审查所用的 50–51、54–57 属于零基次序，图中应使用 51–52、55–58。此处更正的是展示定位，未改变分割。'.replace('03A 审查','05E-3A 审查')+'\n\n'+'\n\n'.join(chang))
m=(U/'manuscript/manuscript_revised.md').read_text(encoding='utf8').splitlines()
locs=['13 15 17','73 86','73 88','90','92','96 98','102','108','110','112','104','116 125 127','129 141','127 129','133 135 137 139 179 181 183','141','145 147','149','149','151','155','157','159 161 189']
units=['四家族及先例','5291→2547→393→316','每千同版编码座','316 座，784 模型','严格 142，核心 171','无根内部边和 56 个换蛋白座','306 定位，10 未定位','嵌套队列分开，无序对去重','完整组与三边组三座集合','槽位与去重目标','局部 123，未定 2','394 对中 288 对，26 组中 19 组','54 局部边，31 簇，另 2 对','有估计与合格分开','四位置模型、同品种新版和暂定叠加','跨材料共同 478 密码子','95 座，1425 均值','15 组三元组，117/225 达标','2 条目各 24 个样本','311 座可用，按窗和区间','283/316，BP/MF/CC 分母独立','Ta 51、Hv 29 通路座','3 构建体，仅 1 精确']
out=[]
for i,x in enumerate(read(A/'Claim_Evidence_Audit.tsv')):
 ids=x['issue_ids'].split()
 if i>=23:
  out.append([x['claim_id'],'NA','历史附层或归档，未纳入正文',x['unit_and_denominator'],x['sources'],'NA','NA','仅保留索引']);continue
 lns=locs[i].split()
 extra='G01 G02 N02 G05 G06 W01'if i==14 else ' '.join(ids)
 paths=sorted({p for r in resolved if r[0]in extra.split()for p in r[7].split(';')})
 out.append([x['claim_id'],','.join(lns),' '.join(m[int(j)-1]for j in lns),units[i],x['sources'],';'.join(paths),extra,'修订后逐项核对'])
for k,ls,unit in [('N01','15 169','旧文献计数与当前座，成员未决'),('G03','27 29','五家族资格与四个标定集'),('S08','199 203','分析、组版、审查与修订区分')]:
 r=next(x for x in resolved if x[0]==k)
 out.append(['R-'+k,ls.replace(' ',','),' '.join(m[int(j)-1]for j in ls.split()),unit,r[7],r[7],k,r[9]])
table('Revised_Claim_Traceability','claim_id lines revised_text unit historical_source supporting_paths issue_ids disposition',out)
