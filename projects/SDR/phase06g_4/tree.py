from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
out=G
L=F/'logs'
V=S/'phase05e/revision';families=fam
import matplotlib.pyplot as plt
from Bio import Phylo
from pypdf import PdfReader,PdfWriter
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
out=G
tree=Phylo.read(D/'trees/main.treefile','newick')
tips={r['tip']:r['gene'] for r in rows(D/'trees/tips.tsv')}
pos={c:j for j,c in enumerate(tree.get_terminals())}
dep=tree.depths();mx=max(dep.values())
groups={k:r['copy'] for r in read(L/'splits.tsv')[:2] for k in r['strict_tips'].split(',')}
fig=plt.figure(figsize=(11,17))
a=fig.add_axes([.05,.045,.92,.86],xlim=(-.01*mx,2.05*mx),ylim=(79,-1));a.axis('off')
def draw(c):
 if c.is_terminal():
  y=pos[c];group=groups.get(c.name,'')
  a.text(mx*1.04,y,f'{c.name}   {group:<3} {tips[c.name]}',fontsize=10,family='DejaVu Sans Mono',va='center',color={'I':'#006e6c','II':'#aa4020','':'#243747'}[group],weight='bold' if group else 'normal')
  a.plot([dep[c],1.02*mx],[y,y],lw=.4,c='#bed2d9',ls=':')
 else:
  ys=[draw(k) for k in c.clades];y=(ys[0]+ys[-1])/2
  a.plot([dep[c]]*2,[ys[0],ys[-1]],c='#425764',lw=.8)
  for k,yy in zip(c.clades,ys):a.plot([dep[c],dep[k]],[yy,yy],c='#425764',lw=.8)
 return y
draw(tree.root)
fig.text(.05,.917,'Ultrafast bootstrap (%)     I   100 / 100 / 100 / 100        II   99 / 100 / 100 / 99       (protein / nucleotide / isoform / expanded)',size=10)
a.plot([0,.1],[78,78],color='black')
a.text(0,78.6,'0.1 substitutions per site',ha='left',va='top',fontsize=9)
fig.text(.05,.963,'S8   /   SDR114C on homoeologous group 2',size=18,weight='bold')
fig.text(.05,.939,'All 78 strict proteins   •   JTT+G4   •   unrooted tree displayed at the input node   •   I and II identify focal splits',size=11)
fig.savefig(out/'Group2.pdf')
w=PdfWriter()
reg=[]
for k,b,caption in [('Group2',8,'Focal tree with all strict tips. Support and additional tips are given in S8.'),('1',1,'Sensitivity to membership and coding denominators.'),*[(f'2{c}',2,f'{f} family tree, actual tree models and reference tips.') for c,f in zip('ABCD',families)],('3',2,'Model-specific structural comparisons.'),('4',2,'Split retention under alternative isoform choices.'),('5',4,'Sensitivity of rate estimates to eligibility filters.'),('7',5,'Chinese Spring developmental profiles, descriptive condition means.'),('8',5,'Triad contributions conditional on sufficient combined expression.'),('9',5,'Upstream sequence availability and profile matches.'),]:
 path=out/'Group2.pdf' if k=='Group2' else V/f'figures/supplementary/Figure_S{k}.pdf'
 start=len(w.pages)+1
 w.append(str(path),outline_item='S%d  |  '%b+caption)
 reg.append([start,len(w.pages),'S'+str(b),caption,path.as_posix(),sha(path)])
w.write(out/'Supplementary_Figures.pdf')
tab(out/'Supplementary_Figures.tsv',reg,'start end bundle caption source sha256')
print(len(w.pages))
