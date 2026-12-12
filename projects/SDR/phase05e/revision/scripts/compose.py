from pathlib import Path
import csv,re
from docx import Document
from docx.shared import Pt,Mm,RGBColor
from docx.oxml import OxmlElement as O
from docx.oxml.ns import qn
from pypdf import PdfWriter
L=Path(__file__).resolve().parents[1];E=L.parent;M=L/'manuscript';M.mkdir(exist_ok=True)
B=L/'figures/supplementary'
pdf=PdfWriter()
for c in 'ABCD':pdf.append(B/f'Figure_S2{c}.pdf')
pdf.write(B/'Figure_S2.pdf');pdf.close()
t=(M/'manuscript_revised.md').read_text(encoding='utf8')
doc=Document();sec=doc.sections[0];sec.page_height=Mm(297);sec.page_width=Mm(210);sec.left_margin=sec.right_margin=Mm(15);sec.top_margin=Mm(19);sec.bottom_margin=Mm(18);sec.header_distance=sec.footer_distance=Mm(9)
doc.core_properties.author='';doc.core_properties.title=t.splitlines()[0][2:];doc.core_properties.comments=''
color=RGBColor.from_string
ink='19354A';accent='006C72'
for style,fs in [('Normal',12),('Title',20),('Heading 1',15),('Heading 2',13)]:
 s=doc.styles[style];s.font.name='Times New Roman';s.font.size=Pt(fs);s.font.color.rgb=color('172937' if style=='Normal'else accent if style=='Heading 1'else ink)
 s.font.bold=style!='Normal';pf=s.paragraph_format;pf.space_after=Pt(6);pf.line_spacing=1.09;pf.space_before=Pt(0 if style=='Normal'else 7);pf.widow_control=True
def label(p,txt):
 r=p.add_run(txt);r.font.name='Arial';r.font.size=Pt(8.5);r.font.color.rgb=color(accent);r.bold=True
label(sec.header.paragraphs[0],'TRITICEAE    /    COMPARATIVE GENOMICS                                        SDR FAMILIES     /     REVISION')
p=sec.footer.paragraphs[0];p.alignment=2;label(p,'MANUSCRIPT     /     ');f=O('w:fldSimple');f.set(qn('w:instr'),'PAGE');p._p.append(f)
doc.settings.element.append(O('w:doNotAutoCompressPictures'))
def fmt(p,s,sz=None):
 match=re.search(r'\[([^\]]+)\]\((https?://[^)]+)\)',s)
 if match:
  from docx.opc.constants import RELATIONSHIP_TYPE as RT
  fmt(p,s[:match.start()],sz)
  link=O('w:hyperlink');link.set(qn('r:id'),p.part.relate_to(match[2],RT.HYPERLINK,is_external=True))
  r=p.add_run(match[2] if match[1] in ['Provider','DOI'] else match[1])
  r.font.color.rgb=color(accent)
  if sz:r.font.size=Pt(sz)
  link.append(r._r);p._p.append(link)
  if match[1]=='WheatFamily-Agent repository':fmt(p,' ('+match[2]+')',sz)
  fmt(p,s[match.end():],sz)
  return
 s=re.sub(r'\[([^\]]+)\]\(([^)]+)\)',lambda m:(m[2] if m[2].startswith('http') and m[1] in ['DOI','Provider']else m[1]+' ('+m[2]+')' if m[2].startswith('http') else m[1]),s)
 for part in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\x60[^\x60]+\x60|[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+|ᵢ)',s):
  if not part:continue
  r=p.add_run(part.strip('*\x60').translate(str.maketrans('⁻⁰¹²³⁴⁵⁶⁷⁸⁹ᵢ','−0123456789i')))
  if sz:r.font.size=Pt(sz)
  if part.startswith('**'):r.bold=True;r.font.color.rgb=color(ink)
  elif part.startswith('*'):r.italic=True
  elif part.startswith('\x60'):r.font.name='Consolas';r.font.size=Pt(10)
  elif part[0] in '⁻⁰¹²³⁴⁵⁶⁷⁸⁹':r.font.superscript=True
  elif part=='ᵢ':r.font.subscript=True
def table(rows):
 widths=[71,18,18,18,18,14,23] if len(rows)>7 else [26,30,19,20,20,19,46]
 tab=doc.add_table(rows=0,cols=7);tab.autofit=False
 for col,width in zip(tab.columns,widths):col.width=Mm(width)
 for i,ln in enumerate(rows):
  row=tab.add_row();pr=row._tr.get_or_add_trPr();pr.append(O('w:cantSplit'))
  if i==0:pr.append(O('w:tblHeader'))
  for j,(cell,txt) in enumerate(zip(row.cells,ln.strip('|').split('|'))):
   cell.width=Mm(widths[j]);cell.vertical_alignment=1
   sh=O('w:shd');sh.set(qn('w:fill'),ink if not i else 'ECF3F5'if i%2 else 'F9FBFC');cell._tc.get_or_add_tcPr().append(sh)
   mg=O('w:tcMar')
   for side in ['left','right']:
    x=O('w:'+side);x.set(qn('w:type'),'dxa');x.set(qn('w:w'),'45');mg.append(x)
   cell._tc.get_or_add_tcPr().append(mg)
   p=cell.paragraphs[0];p.alignment=1 if j else 0;pf=p.paragraph_format;pf.line_spacing=1.02;pf.space_before=pf.space_after=Pt(3);pf.keep_with_next=i<len(rows)-1
   fmt(p,txt.strip(),9.5 if len(rows)>7 else 10)
   if not i:
    for r in p.runs:r.bold=True;r.font.color.rgb=color('FFFFFF')
lines=[x.strip() for x in t.splitlines() if x.strip()];i=0;refs=False
while i<len(lines):
 l=lines[i];i+=1
 if l.startswith('#'):
  lv=l.index(' ');refs=l=='## References';p=doc.add_heading(l[lv+1:],level=lv-1)
 elif l.startswith('|'):
  rows=[l];i+=1
  while i<len(lines)and lines[i].startswith('|'):rows.append(lines[i]);i+=1
  table(rows)
 elif l.startswith('!['):
  p=doc.add_paragraph();p.paragraph_format.page_break_before=True;p.alignment=1;p.paragraph_format.line_spacing=1
  p.add_run().add_picture(str(M/l.split('(')[1][:-1]),width=Mm(179))
  p=doc.add_paragraph();fmt(p,lines[i],10.5);p.paragraph_format.line_spacing=1.07;i+=1
 else:
  p=doc.add_paragraph();fmt(p,l,10 if refs else 10.5 if l.startswith(('**Table','*Review')) else None)
  if l.startswith('**Table'):p.paragraph_format.keep_with_next=True;p.paragraph_format.keep_together=True
  if l.startswith('Figure S') or l.startswith('Table S'):
   p.paragraph_format.space_after=Pt(2)
   for run in p.runs:run.font.size=Pt(10.5)
  if refs:
   pf=p.paragraph_format;pf.keep_together=True;pf.left_indent=Mm(7);pf.first_line_indent=Mm(-7);pf.line_spacing=1.01;pf.space_after=Pt(2)
doc.save(M/'manuscript_revised.docx')


pdf=PdfWriter()
for j in range(1,11):
 pdf.append(B/f'Figure_S{j}.pdf',outline_item=f'Figure S{j}')
pdf.write(L/'supplement/Figures_S1-S10.pdf')
pdf.close()
