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
leg=[x for x in (E/'figure_legends.md').read_text(encoding='utf-8').splitlines() if x.startswith('**Figure')]
assert len(leg)==15
leg[0]+=' Bars follow legend order from bottom to top. Matched denominators appear below the heat map.'
leg[1]=leg[1].replace('Protein and CDS','CDS and protein').replace('and individual points show distributions','. Whiskers extend to observations within 1.5 interquartile ranges. Points show all observations').replace('quartiles .','quartiles.').replace('See Figure S2','Bars show domain spans, triangles mark cofactor-like matches and ticks mark YxxxK-like motifs. See Figure S2')
leg[2]=leg[2].replace('within each family and material','within each family across all materials').replace('These are extant','Complete Ta groups require all three lineages. The 15 expression triads separately require all three pairwise edges. These are extant')
leg[3]=leg[3].split('Points summarize')[0]+'Points show pairs or within-unit medians. A cluster can contribute to both local classes. (B) Chinese Spring and Svevo v1 E-model exons from 5′ to 3′. (C) Same-chromosome SH-aLRT and UFBoot support (%) across seven scenarios, ordered flanking anchors and within-reference rates. The between-reference 4A and 7A comparisons do not meet the dS floor. Both configurations coexisted by the AABB stage. Direction, donor and origin remain unresolved.'
leg[4]=leg[4].replace('Fraction','Percentage').replace('(B) Mean','Breadth boxes and points follow Figure 2. (B) Mean')
leg[5]+=' Panel B shows core minus strict abundance. Panel D counts 11 descriptive claims by sensitivity class.'
leg[6]+=' Panels A–D follow family order. Filled circles denote joint support (≥80 and ≥95%, respectively), open circles denote lower support and NA marks unreported support. Each span indexes all descendant rows of one split. The asterisk flags T/E transcript differences. Reference rows have no cereal structure track.'
leg[7]+=' Panel B counts R transcript, protein sequence, exon count and T transcript changes relative to E. Panel D includes groups with measurable protein length ranges. Box conventions follow Figure 2.'
leg[8]+=' Full contrasts use realigned controls versus E replacements. Repeat, single and mask compare archive/A1, control/A3 and A4_control/A4_single, respectively. Topo. counts retained topologies among initially high splits and Dual requires joint support in both. White space lies beyond an alignment.'
leg[9]+=' Panel A counts pairs and B counts groups. Gold outlines mark the primary settings.'
leg[10]=leg[10].replace('coding or length denominators','coding denominators').replace('Historical Phase 04A phylogeny–collinearity summary, retained with the capped-search version explicitly marked.','Strict pair classifications from the capped historical 04A screen and primary 04D replay.').replace('Projection evidence','Each D row is a source and target-lineage comparison. Unpaired marks indicate one mapped endpoint, blank rows neither. E labels show supported junctions over total junctions. Projection evidence')
leg[11]+=' SG denotes subgenome. NA denotes unassigned origin.'
leg[13]+=' Coincident positions may overplot. Table S8 lists each occurrence.'
leg[14]+=' BP, MF and CC denote biological process, molecular function and cellular component.'
(L/'figure_legends_final.md').write_text('# Figure legends\n\n'+'\n\n'.join(leg)+'\n',encoding='utf-8')
with (E/'figure_index.tsv').open(encoding='utf-8-sig') as fh,(L/'figure_index_final.tsv').open('w',encoding='utf-8',newline='') as out:
 rd=csv.DictReader(fh,delimiter='\t');w=csv.writer(out,delimiter='\t',lineterminator='\n')
 w.writerow(['final_figure','final_panel','PDF','SVG','PNG','source_register','script','use']+[('legacy_'+t if not t.startswith('legacy_') else t) for t in rd.fieldnames])
 for r in rd:
  p=r['panel_id'];k=r['figure_id'];pn={'S10':'S9C','S9C':'S10ABC','4B':'4BC','S5':'S5AB','S8':'S8A'}.get(p,p)
  k={'S10':'S9','S9C':'S10'}.get(p,k);f=p if k=='S2'else k
  path='figures/'+('supplementary' if k.startswith('S')else 'main')+'/Figure_'+f
  arr=[path+'.'+ext for ext in ['pdf','svg','png']]+[f'figure_data/{f}.json','scripts/figures.py','redrawn'] if k!='ARCHIVE' else ['']*5+['archive only']
  w.writerow([k,pn]+arr+list(r.values()))
t=(E/'manuscript.md').read_text(encoding='utf-8').split('## Supplementary Materials Index')[0].strip()
t=t.replace('points [16].','points [16] (Table S7).').replace('](../../../database','](../../../../../database').replace('](supplement/','](../supplement/').replace('](input_manifest.tsv)','](../../input_manifest.tsv)').replace('](run_manifest.json)','](../../run_manifest.json)').replace('The reference repository revision for this draft is','The analysis baseline is')
t=t.replace('## Abstract','*Review copy. Author names, affiliations, corresponding author, contributions, funding and competing interests await author confirmation.*\n\n## Abstract')
t+='\n\n## Supplementary Materials Index\n\n[Figures S1–S10 and Tables S1–S9](../supplement/README.md) include searchable data, field definitions and full test results. See also the [figure legends](../figure_legends_final.md), [panel index](../figure_index_final.tsv), [claim register](../../claim_traceability.tsv) and [layout manifest](../run_manifest.json).'
t+='\n\n### Supplementary figures\n\nThe supplemental PDF files are in figures/supplementary. Figure S2 spans four full-size tree sheets.\n'
for line in leg[5:]:t+='\n'+line.split('**')[1].replace('. ','**  ',1).join(['**',''])+'\n'
t+='\n### Supplementary tables\n\nUse supplement/Tables_S1-S9.xlsx for selected columns and supplement/index.tsv for the complete files.\n'
for row in csv.DictReader((E/'supplement/sources.tsv').open(encoding='utf-8-sig'),delimiter='\t'):t+='\n**Table '+row['table_id']+'.**  '+row['title']+'.\n'
for k,c in enumerate(leg[:5],1):t+=f'\n\n![Figure {k}](../figures/main/Figure_{k}.png)\n\n'+c
(M/'manuscript_review.md').write_text(t+'\n',encoding='utf-8')

doc=Document();sec=doc.sections[0];sec.page_height=Mm(297);sec.page_width=Mm(210);sec.left_margin=sec.right_margin=Mm(15);sec.top_margin=Mm(19);sec.bottom_margin=Mm(18);sec.header_distance=sec.footer_distance=Mm(9)
doc.core_properties.author='';doc.core_properties.title=t.splitlines()[0][2:];doc.core_properties.comments=''
color=RGBColor.from_string
ink='19354A';accent='006C72'
for style,fs in [('Normal',12),('Title',20),('Heading 1',15),('Heading 2',13)]:
 s=doc.styles[style];s.font.name='Times New Roman';s.font.size=Pt(fs);s.font.color.rgb=color('172937' if style=='Normal'else accent if style=='Heading 1'else ink)
 s.font.bold=style!='Normal';pf=s.paragraph_format;pf.space_after=Pt(6);pf.line_spacing=1.09;pf.space_before=Pt(0 if style=='Normal'else 7);pf.widow_control=True
def label(p,txt):
 r=p.add_run(txt);r.font.name='Arial';r.font.size=Pt(8.5);r.font.color.rgb=color(accent);r.bold=True
label(sec.header.paragraphs[0],'TRITICEAE    /    COMPARATIVE GENOMICS                                        SDR FAMILIES     •     REVIEW COPY')
p=sec.footer.paragraphs[0];p.alignment=2;label(p,'MANUSCRIPT     /     ');f=O('w:fldSimple');f.set(qn('w:instr'),'PAGE');p._p.append(f)
doc.settings.element.append(O('w:doNotAutoCompressPictures'))
def fmt(p,s,sz=None):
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
  p=doc.add_paragraph();fmt(p,l,10.5 if refs or l.startswith(('**Table','*Review')) else None)
  if l.startswith('**Table'):p.paragraph_format.keep_with_next=True;p.paragraph_format.keep_together=True
  if refs:
   pf=p.paragraph_format;pf.keep_together=True;pf.left_indent=Mm(7);pf.first_line_indent=Mm(-7);pf.line_spacing=1.01;pf.space_after=Pt(4)
doc.save(M/'manuscript_review.docx')

