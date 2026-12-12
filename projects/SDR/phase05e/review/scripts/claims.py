from pathlib import Path
import csv
u=Path(__file__).resolve().parents[1]
audit="""E01|14–18|文献对照|背景成立，需补植物 SDR、既往 FAR 清单及四家族选取理由|Literature_Comparison.tsv L01–L04 L09–L16|G03 N01 N02
E02|24,62|重计|原目录 5291，暂定 2547；核心四家族嵌套 393，严格 111+142+45+18=316|context.txt、cohort.tsv|G03
E03|62|重计|严格 Sc 最高，核心 Hv 最高；Tdic 和 Aet 的 368C 从零到 4 和 2，限定为纳入差异|cohort.tsv|G04
E04|79|重计|784 模型；严格 E 外显子中位数 5/10/6/1，蛋白长度 308/498/351/290.5|counts.json E|G03
E05|79|需限定|双 GA 为 142/142、157/171，两域各达覆盖阈值才有 156/171；辅因子样模式 107/0/33/0|context.txt；05B sensitivity/domain_hits.tsv|G08 G03
E06|30,81|重计及对表|严格树联合支持 67/99/26/6，分母为非平凡内边；树蛋白改变 22+24+10，RF 依历史匹配对照|counts.json T、focal_branches.tsv；S2|G02 G05
E07|85|漏列并列项|306 定位，10 未定位中 8 个 117E。114C 九座并列最高还包括 Td 2A 和 Hv 2H|context.txt|G07
E08|85|须更正单位|2459→2487 属于核心暂定，严格 1426→1445；七条降级记录为四个不同对，组成员集合未变|context.txt|S02
E09|87|重计及对表|Ta 严格/暂定 12/15，Td 7/12 和 Tdic 5/15 据 S3；15 个严格三元组只有 10 个与严格完整组的 Ta 端相同|triad_crosswalk.tsv、S3|S03
E10|87|须注明复用|3939→2946 据 S4；179 个检测折为 176 座，261 未确认不可解释为缺失|repeated_targets.tsv、counts.json slots|S01
E11|91|计数成立，关系待定|40+83+2=125 边，121 座；仅局部为 123 边、117 座、44 簇|counts.json edges、context.txt|G01 S09
E12|93–102|重计|394 对 26 组至 288 对 19 组；组中位数再取中位 0.0677–0.1288，限定为可比较编码区|rates.tsv|S04
E13|104|重计|56 合格含 54 局部及两条关系待定，16 与 23 个簇合并去重为 31|counts.json local rates|S04 G01
E14|106|部分重计|优先组排除与保留身份中位 99.3% 对 95.2%，不适用于复制分支；方法及网格为 S5 原结果|counts.json retention、filter B；S5|S04
E15|110,146,257|支持有限推断|两位置可信，7A 为四叶侧，祖先共存是推断；已知 4AL/7BS 区间重合，不能独立定起源|Focal_4A7A_Evidence_Audit.tsv F01–F08|G01 G02 G06 N02 W01
E16|112|对表及重计|4A 相同区段比值未定义；7A 两种均低于 dS 下限，共有区只变一个同义密码子|context.txt；F09；S5–6|G05
E17|116|重计|95×15，409 零，85 个峰达标；剔除带冲突标记者后 117E 广度变化|atlas_sensitivity.tsv、counts.json atlas|S05
E18|118|重计|8/15，共同集合 6/10；117/225 总量达标；焦点峰不同仅为均值观察|counts.json triad_summary、triad_crosswalk.tsv|S03
E19|118|对表|Kronos 两条目各 24 个观测汇总为零；另两路无可复核表达值，维持 BLOCKED|context.txt；S7|S05
E20|120|须更正单位|311 窗可用，8247/4489 命中覆盖 301/288 座，区间去重 6044/3445|counts.json motif|S06
E21|124|对表及复算|总覆盖 283/316；Ta MF 39/95，背景 45/69910，q 1.3142e−106，均源于 117E|GO_tails.tsv、counts.json GO；S9|S07 W03
E22|126|复算|Ta 27/51 对 131/13087，Hv 18/29 对 46/4828，条件背景成立，未映射五套不视为零|KEGG_tails.tsv|S07
E23|128|直接翻译核对|TaFAR4 唯一全同，2/3 无全同，构建体证据不外推至同家族|FAR_peptides.tsv、context.txt、L03|N03"""
rows={x.split('|')[0]:x.split('|')[1:]for x in audit.splitlines()}
with (u.parent/'claim_traceability.tsv').open(encoding='utf-8-sig') as f: src=list(csv.DictReader(f,delimiter='\t'))
assert set(rows)=={x['claim_id'] for x in src if x['claim_id'].startswith('E')}
with (u/'Claim_Evidence_Audit.tsv').open('w',encoding='utf-8',newline='')as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 cols='claim_id manuscript_section scientific_claim unit_and_denominator sources'.split()
 w.writerow(cols+' review_lines scope_or_verdict independent_finding check_or_table issue_ids'.split())
 for x in src:
  w.writerow([x[k]for k in cols]+rows.get(x['claim_id'],['NA','仅核索引边界','历史叠加或归档，不纳入四家族主推断，未独立重判','05E-1 claim_traceability.tsv','NA']))
