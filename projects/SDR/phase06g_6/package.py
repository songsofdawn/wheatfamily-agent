from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
from docx import Document
from docx.shared import Pt,Mm,RGBColor
from docx.oxml import OxmlElement as el
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.enum.text import WD_ALIGN_PARAGRAPH as align
main=load(W/'Manuscript.md')
save(K/'Manuscript_Submission.md',main)
save(K/'Title_Page.md',main.split('## Abstract')[0]+'\n\n'+next(s for s in main.splitlines() if s.startswith('**Keywords')))
save(K/'Statements.md','## AI usage\n\n'+main.split('### Use of generative artificial intelligence')[1].split('## Results')[0].strip()+'\n\n## Declarations'+main.split('## Declarations')[1].split('## References')[0])
save(K/'Figure_Legends.md','## Figure legends'+main.split('## Figure legends')[1].split('## Additional files')[0])
save(K/'Abstract.md','## Abstract'+main.split('## Abstract')[1].split('## Background')[0])
for p in ['Supplementary_Tables.xlsx','Supplementary_Figures.pdf','Derived_Evidence.zip','Opportunity_Set.zip']:shutil.copyfile(G/p,K/p)
(K/'Figures').mkdir(exist_ok=True)
for p in (G/'Figures').glob('*.pdf'):shutil.copyfile(p,K/'Figures'/p.name)
def field(p,name):
 a=el('w:fldSimple');a.set(qn('w:instr'),name);p._p.append(a)
def style(r,sz=12,b=False,it=False,blue=False):
 r.font.name='Times New Roman';r.font.size=Pt(sz);r.bold=b;r.italic=it
 r.font.color.rgb=RGBColor.from_string('164E62' if blue else '141B1F')
def inline(p,v,sz=12,b=False):
 for w in re.split(r'(\*\*.+?\*\*|\*[^*]+?\*|https?://\S+)',v.replace(chr(96),'')):
  if not w:continue
  url=w.startswith('http')
  t=w.rstrip('.') if url else w.strip('*')
  run=p.add_run(t);strong=w.startswith('**')
  style(run,sz,strong or b,w.startswith('*') and not strong,url)
  if url:
   e=el('w:hyperlink');e.set(qn('r:id'),p.part.relate_to(t,RT.HYPERLINK,is_external=True));e.append(run._r);p._p.append(e)
   if w.endswith('.'):style(p.add_run('.'),sz)
def make(name):
 ismain=name=='Manuscript_Submission';doc=Document();s=doc.sections[0];s.page_width=Mm(210);s.page_height=Mm(297)
 s.left_margin=Mm(27 if ismain else 24);s.right_margin=Mm(21 if ismain else 24);s.top_margin=Mm(21);s.bottom_margin=Mm(21)
 s.header_distance=Mm(10);s.footer_distance=Mm(11)
 if ismain:
  x=el('w:lnNumType');x.set(qn('w:countBy'),'1');x.set(qn('w:restart'),'continuous');x.set(qn('w:distance'),'310')
  s._sectPr.insert_element_before(x,'w:cols','w:docGrid')
 doc.core_properties.author='';doc.core_properties.title=main.splitlines()[0][2:] if ismain else name.replace('_',' ')
 p=s.footer.paragraphs[0];p.alignment=align.RIGHT;style(p.add_run('Triticeae SDR families     /     '),9,False,False,True);field(p,'PAGE')
 for j,st in enumerate(['Normal','Heading 1','Heading 2','Heading 3']):
  q=doc.styles[st];q.font.name='Times New Roman';q.font.color.rgb=RGBColor.from_string('141B1F');q.font.size=Pt([12,17,15,13][j]);q.font.italic=False;q.font.bold=bool(j)
  fmt=q.paragraph_format;fmt.line_spacing=2 if ismain else 1.12;fmt.space_before=Pt(5 if j else 0);fmt.space_after=Pt(3 if ismain else 8);fmt.widow_control=True
 section='';ls=load(K/(name+'.md')).splitlines()
 for i,w in enumerate(ls):
  if not w:continue
  if w.startswith('#'):
   k,v=w.split(' ',1);p=doc.add_heading('',len(k));style(p.add_run(v),[0,17,15,13][len(k)],True)
   if k=='##':section=v
   continue
  if w.startswith('|'):
   if ls[i-1].startswith('|'):continue
   rr=[[x.strip() for x in v.strip('|').split('|')] for v in itertools.takewhile(lambda v:v.startswith('|'),ls[i:]) if '---' not in v]
   a=doc.add_table(rows=len(rr),cols=7);a.autofit=False
   for j,width in enumerate([72,13,13,13,13,14,24]):a.columns[j].width=Mm(width)
   for u,row in enumerate(rr):
    tr=a.rows[u]._tr.get_or_add_trPr();tr.append(el('w:cantSplit'))
    if not u:tr.append(el('w:tblHeader'))
    for j,v in enumerate(row):
     cell=a.cell(u,j);cell.width=a.columns[j].width;cell.vertical_alignment=1
     p=cell.paragraphs[0];p.alignment=2 if j else 0;fmt=p.paragraph_format;fmt.line_spacing=1.1;fmt.space_before=fmt.space_after=Pt(3);fmt.keep_with_next=u<len(rr)-1
     borders=el('w:tcBorders')
     for side in ['top','bottom']:
      line=el('w:'+side);line.set(qn('w:val'),'single');line.set(qn('w:sz'),'6' if u in (0,len(rr)-1) else '3');line.set(qn('w:color'),'657780' if u in (0,len(rr)-1) else 'D0D9DA');borders.append(line)
     cell._tc.get_or_add_tcPr().append(borders)
     inline(p,v,10,not u)
   continue
  p=doc.add_paragraph();fmt=p.paragraph_format
  if w.startswith('**Table'):fmt.keep_with_next=True
  if w.startswith('- '):p.style='List Bullet';w=w[2:]
  if section=='References':fmt.left_indent=Mm(8);fmt.first_line_indent=Mm(-8);fmt.keep_together=True
  if section in ['Figure legends','Additional files'] or w.startswith('**Keywords'):fmt.keep_together=True
  inline(p,w,11 if section=='References' or name=='Cover_Letter' else 12)
 doc.save(K/(name+'.docx'))
for n in ['Manuscript_Submission','Cover_Letter','Title_Page','Highlights']:make(n)
