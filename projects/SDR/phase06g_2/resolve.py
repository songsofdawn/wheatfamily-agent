from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
leaves=next(v for v in rows(R/'splits.tsv') if v['tree']=='extended' and v['copy']=='II')['extra'].split(',')
g=next(r for r in rows(D/'trees/extended_tips.tsv') if r['tip']=='P93')
assert 'P93' in leaves and g['source']=='provisional'
pair=[r for r in rows(D/'Opportunity_Set.tsv') if r['gene'] in [g['gene'],'TRIDC2BG056480']]
assert len(pair)==2 and int(pair[1]['rank'])==1+int(pair[0]['rank']) and pair[1]['strict']=='-'
tab(T/'additional_tip.tsv',pair)
if not (R/'Full_Issue_Register.tsv').exists():sys.exit(0)
issues=read(R/'Full_Issue_Register.tsv')
responses=['严格八段有序，另列 P93 的非严格邻座，不能推完整祖簇','双端局部单候选剩 117 条、28 块，作为事后敏感性','只作外部局部参照，非全群验证','保留已发表区块及基因和转录本的两个距离','两种期望独立解析，与缓存抽样一致','保留三种主块及跨零反证，禁止把整块重采样当系统发育校正','说明种子派生、秩定义、质量与层内抽样','局部 123 边和跨染色体 2 对分列，速率限可估者','独立复取两段 DNA，六座均不作功能认定','直接读端重核，2A 一位差异仍按竞争处理','严格、两种情景和暂定分开，左端反例与右端诊断并列','保留 SDR460A 校准限制','构建体和旧名分列，表达仅描述','精简衍生数据，按哈希去重并排除第三方原序列','重绘，提供完整叶与基因对照','按官方投稿规范调整并标注待作者确认项','使用两个家族编号及结构摘要']
tab(T/'Resolution.tsv',[dict(r,resolution=s,scope='限域后可纳入' if r['priority']=='P1' else '改稿落实') for r,s in zip(issues,responses)])
