from common import *
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement as el
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
doc=Document();s=doc.sections[0];s.page_width=Inches(8.5);s.page_height=Inches(11)
s.left_margin=s.right_margin=Inches(.92);s.top_margin=s.bottom_margin=Inches(.85)
s.header_distance=s.footer_distance=Inches(.44)
ls=(M/'manuscript.md').read_text(encoding='utf8').splitlines()
doc.core_properties.title=ls[0][2:];doc.core_properties.author=''
for n,size in zip(['Normal','Heading 1','Heading 2','Heading 3'],[12,19,15,13]):
 stl=doc.styles[n];stl.font.name='Times New Roman';stl.font.size=Pt(size);stl.font.color.rgb=RGBColor.from_string('151B20')
 stl.font.bold=n!='Normal';stl.font.italic=False
 fmt=stl.paragraph_format;fmt.space_before=Pt(0 if n=='Normal' else 8);fmt.space_after=Pt(6);fmt.line_spacing=1.17;fmt.widow_control=True
for p,v in [(s.header.paragraphs[0],'TRITICEAE    /    SDR FAMILY EVOLUTION'),(s.footer.paragraphs[0],'REVIEW COPY      •      ')]:
 r=p.add_run(v);r.font.name='Arial';r.font.size=Pt(9);r.font.color.rgb=RGBColor.from_string('3B5966')
p.alignment=2
a=el('w:fldSimple');a.set(qn('w:instr'),'PAGE');p._p.append(a)
def inline(p,v,sz=12,b=False):
 for w in re.split(r'(\*\*.+?\*\*|\*[^*]+?\*|\[[^\]]+\]\([^)]+\))',v.replace(chr(96),'')):
  if not w:continue
  link=re.match(r'\[(.+)\]\((.+)\)',w)
  r=p.add_run(link[1] if link else w.strip('*'))
  r.bold=b or w.startswith('**');r.italic=w.startswith('*') and not r.bold
  r.font.name='Times New Roman';r.font.size=Pt(sz)
  if link:
   e=el('w:hyperlink');e.set(qn('r:id'),p.part.relate_to(link[2],RT.HYPERLINK,is_external=True))
   r.font.color.rgb=RGBColor.from_string('005E67');r.underline=True;e.append(r._r);p._p.append(e)
sec='';fig=0
for i,w in enumerate(ls):
 if not w:continue
 if w.startswith('#'):
  k,v=w.split(' ',1);p=doc.add_heading(v,len(k))
  if len(k)==2:sec=v
  if v in ['Introduction','References','Figure Legends','Supplementary Material Index']:p.paragraph_format.page_break_before=True
  continue
 if w.startswith('|'):
  if ls[i-1].startswith('|'):continue
  rr=[[x.strip() for x in v.strip('|').split('|')] for v in itertools.takewhile(lambda v:v.startswith('|'),ls[i:]) if '---' not in v]
  tab1=doc.add_table(rows=len(rr),cols=7);tab1.autofit=False
  for j,ww in enumerate([3.04,.55,.55,.55,.55,.55,.87]):tab1.columns[j].width=Inches(ww)
  for u,row in enumerate(rr):
   tr=tab1.rows[u]._tr.get_or_add_trPr();tr.append(el('w:cantSplit'))
   if not u:tr.append(el('w:tblHeader'))
   for j,v in enumerate(row):
    cell=tab1.cell(u,j);cell.width=tab1.columns[j].width;cell.vertical_alignment=1
    p=cell.paragraphs[0];p.alignment=2 if j else 0
    fmt=p.paragraph_format;fmt.line_spacing=1;fmt.space_before=fmt.space_after=Pt(4);fmt.keep_with_next=u<len(rr)-1
    if not u or u%2==0:
     sh=el('w:shd');sh.set(qn('w:fill'),'DAE9E8' if u in (0,len(rr)-1) else 'F1F5F6');cell._tc.get_or_add_tcPr().append(sh)
    inline(p,v,10,not u)
  continue
 p=doc.add_paragraph();fmt=p.paragraph_format
 if w.startswith('!['):
  if fig:fmt.page_break_before=True
  fig+=1;p.alignment=1;fmt.keep_with_next=True;fmt.line_spacing=1
  p.add_run().add_picture(str(G/f'Figure_{fig}.png'),width=Inches(6.6));continue
 sz=12
 if w.startswith('**Table'):
  fmt.keep_with_next=True;sz=11
 if sec=='References':
  fmt.left_indent=Inches(.27);fmt.first_line_indent=Inches(-.27);fmt.keep_together=True;fmt.line_spacing=1.04;sz=11
 if sec=='Figure Legends' or sec=='Supplementary Material Index':
  fmt.keep_together=True;fmt.line_spacing=1.06;sz=11.5
 inline(p,w,sz)
doc.save(M/'manuscript.docx')
save(F/'Figure_Legends.md','# Figure legends\n\n'+'\n\n'.join(w for w in ls if w.startswith('**Figure')))
