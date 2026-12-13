from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *

src=load(K/'Manuscript_Submission.md').splitlines()
line=read(W/'line_map.tsv');claims={r['claim_id']:r for r in rows(F/'Claim_Index.tsv')}
audit={r['claim']:r for r in rows(R/'Claim_Level_Review.tsv')}
assert len(line)==94 and len(claims)==32
extra={3:'S1/Members.tsv',8:'S1/F1B.tsv',10:'S3/edge_interpretation.tsv',17:'S6/F6B.tsv',18:'S6/F6B.tsv',19:'S6/F6B.tsv',20:'S7/F2C.tsv, S7/expectations.tsv',21:'S7/F2C.tsv, S7/expectations.tsv',22:'S7/F3A.tsv',23:'S7/F3B.tsv, S7/unique_blocks.tsv, S7/unique_members.tsv',24:'S8/projected_splits.tsv, S8/order_pairs.tsv, S8/additional_tip.tsv',25:'S8/additional_tip.tsv, S8/projected_splits.tsv',26:'S8/F4C.tsv',27:'S9/loci.tsv, S9/F5A.tsv',28:'S9/loci.tsv, S9/AL8_v6.tsv',29:'S9/Family_Count_Sensitivity.tsv',30:'S9/competition.tsv, S9/F5B.tsv, S9/Transcript_Followup.tsv',31:'S10/Offset_Pattern_Recheck.tsv'}
idx={r['file'] for r in rows(G/'Catalogue.tsv')}
assert all(i in idx for x in extra.values() for i in x.split(', '))
out=[]
for id,v in claims.items():
 lines=[int(r['line']) for r in line if id in r['ids'].split(',')]
 out.append(dict(claim=id,scope=v['topic'],md_lines=','.join(map(str,lines)) or '本稿未直接引用',grade=v['grade'],denominator=v['denominator'],evidence=v['evidence'],keys=v['row_keys'],additional_file_3=extra.get(int(id[1:]),''),counter=audit[id]['challenge'],limit=v['prohibited']))
tab(H/'Claim_Traceability.tsv',out)
tab(H/'Passages.tsv',[[v['line'],v['ids'],src[int(v['line'])-1]] for v in line],'md_line claims passage')
targets={'E1':'152,154,156,158,160,352','E2':'73,148,150','E3':'81,162','E4':'178,180,216','S1':'65,142','S2':'63,71,148,150','S3':'59,61,65','S4':'53,55,132,138','A1':'85,87,166,168,170','A2':'89,172,354','A3':'87,170,174','A4':'39,41,130','A5':'99,101,103,182,184','D1':'39,360,362,364,366','D2':'352,354','D3':'39,228,346','D4':'1,13,15,17'}
issues=read(T/'Resolution.tsv');assert len(issues)==17 and {r['id'] for r in issues}==set(targets)
for v in issues:
 v['md_lines']=targets[v['id']]
 assert all(src[int(n)-1] for n in v['md_lines'].split(','))
 v['final']='已落实，保留科学限制' if v['id'][0]!='D' else '已落实，作者声明待签认' if v['id']=='D3' else '已落实'
tab(H/'Issue_Closure.tsv',issues)
print('主张',len(out),'无正文直引',[r['claim'] for r in out if not r['md_lines'][0].isdigit()])
