from base import *
from pypdf import PdfReader
from xml.etree import ElementTree as et
from PIL import Image
import openpyxl,unicodedata
assert git('rev-parse',base)==base
m=F/'manuscript';md=load(m/'manuscript.md')
for r in rows(F/'sha256_manifest.tsv'):assert sha(Path(r['path']))==r['sha256']
for r in rows(F/'input_manifest.tsv'):assert sha(Path(r['path']))==r['sha256']
def norm(t):return re.sub(r'\s+','',unicodedata.normalize('NFKC',t))
src=norm(''.join(re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',s.lstrip('#')).replace('|','').replace('*','').replace(chr(96),'') for s in md.splitlines() if not s.startswith(('![','| ---'))))
doc=zipfile.ZipFile(m/'manuscript.docx')
assert src==norm(''.join(n.text or '' for n in et.fromstring(doc.read('word/document.xml')).iter() if n.tag.endswith('}t')))
assert src==''.join(norm(p.extract_text()).removeprefix('TRITICEAE/SDRFAMILYEVOLUTIONREVIEWCOPY•'+str(i)) for i,p in enumerate(PdfReader(m/'manuscript.pdf').pages,1))
pages=PdfReader(F/'figures/supplementary/Figures.pdf').pages
assert len(pages)==13 and all(p.extract_text() for p in pages)
for i in range(1,7):
 a=F/f'figures/main/Figure_{i}'
 assert len(PdfReader(a.with_suffix('.pdf')).pages)==1 and '<text' in load(a.with_suffix('.svg'))
 Image.open(a.with_suffix('.png')).verify()
for r in rows(F/'Final_Claim_Traceability.tsv'):assert r['english'] in md.splitlines()[int(r['line'])-1]
files=read(F/'supplement/catalogue.tsv')
fields=defaultdict(list)
for r in rows(F/'supplement/dictionary.tsv'):fields[r['file']].append(r['field'])
hashes=defaultdict(list)
for r in files:
 name=r['file'];p=F/'supplement'/name;hashes[sha(p)].append(name)
 if '.tsv' in name:
  with (gzip.open if name.endswith('.gz') else open)(p,'rt',encoding='utf-8-sig',newline='') as h:
   t=csv.reader(h,delimiter='\t');head=next(t)
   assert head==fields[name]
   n=sum(1 for v in t if v)
   assert n==int(r['records']),(name,n,r['records'])
wb=openpyxl.load_workbook(F/'supplement/Tables.xlsx',read_only=True)
assert len(wb.worksheets)==10
for s,spec in zip(wb,json.loads(load(F/'logs/workbook.json'))):
 assert [list(t[1:]) for t in list(s.values)[5:]]==[spec['header']]+spec['data']
print('十个阅读表的逐单元格对照通过')
tab(R/'duplicates.tsv',[[k,*[len(v),'|'.join(v)]] for k,v in hashes.items() if len(v)>1],'sha256 n paths')
print('文件与去重',len(files),len(hashes))
issues=[
('E1','P1','Q24,Q25','方向与分裂来自选定种子，不能按八次独立保留计算','给出配对和未配对 ID，限定祖先解释，列替代机制'),
('E2','P1','Q23,Q25','853 条关系允许竞争端点，整块合并可能贯穿不同历史','补双端单候选的连接敏感性，保留宽合并'),
('E3','P2','Q26','Jagger 局部筛查与严格集不等价','报告七座和两处暂定成员，限制外推'),
('E4','P2','Q17,Q18,Q19','重排属于已发表背景，不能由位置推转移方向','缩短正文并区分两类起点'),
('S1','P1','Q20,Q21','B 的边际概率受层内无放回和层间交界影响','独立计算精确条件期望，校验两个模型'),
('S2','P1','Q22,Q23','块估计改变估计对象，区间易被读作系统发育校正','明确典型块、零线、观察后选题及过度合并'),
('S3','P2','Q20,Q21,Q22','相对位置匹配不能吸收全部染色体差异','明确放回层次、随机种子、编码秩及质量定义'),
('S4','P2','Q10,Q11','125 关系混入 2 个未定对且比值存在截断','保留局部与跨染色体拆分，移速率详表'),
('A1','P1','Q27,Q28','同引导算法与跨版 DNA 容易被读成独立样本','逐座复取，区分技术一致、同材料版本及生物学独立'),
('A2','P1','Q30','旧摘要和 RNA 片段中的 J2 可被误当排他证据','取实际读端核对，补最终裁定且剔除过时视图'),
('A3','P2','Q29,Q31','目标上界不是家族全集，上游偏移存在反例','列集合差与偏移两端结果，不修正坐标'),
('A4','P2','Q02,Q03,Q08,Q32','选族与结构门相互依赖','解释开发范围，保留第五家族作为规则敏感性'),
('A5','P2','Q12,Q13,Q14,Q15,Q16','表达、构建体和旧名称的证据不等价','聚焦精确构建体，旧名单仍未解'),
('D1','P2','Q01,Q03','旧补件编号、重复文件和第三方序列妨碍审读','提供去重、可分发的派生资料与回源索引'),
('D2','P2','Q24,Q30','图4组内身份、图5短读和完整坐标需并置','改图、树和完整 ID 对照表'),
('D3','P2','Q01,Q18','旧稿引文简写及期刊声明不完整','核实题录，按文章类型重排并保留未确认事项'),
('D4','P3','Q01,Q20','标题抽象，摘要未突出问题与量级','用具体编号及材料数，采用结构摘要')]
tab(R/'Full_Issue_Register.tsv',issues,'id priority claims problem remedy')
review=[]
for v in rows(F/'Claim_Index.tsv'):
 k=v['claim_id'];q=[r[0] for r in issues if k in r[2].split(',')]
 review.append(dict(claim=k,statement=v['proposed_english'],grade=v['grade'],denominator=v['denominator'],challenge=v['contrary'],issue=','.join(q) or 'S1–S4 补充范围',decision='补件保留' if k in ['Q04','Q05','Q07','Q09','Q11','Q13','Q14','Q31'] else '限定证据轴',limit=v['prohibited'],keys=v['row_keys']))
tab(R/'Claim_Level_Review.tsv',review)
for r in rows(F/'references/bibliography.tsv'):
 assert re.search(r'^'+r['number']+r'\. ',md,re.M)
 if r['doi']!='NA':assert r['doi'].lower() in md.lower()
print('三版全文一致，38 题录在稿，32 主张已登记')
