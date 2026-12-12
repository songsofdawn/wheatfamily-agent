"""Render archived observations, with no sequence inference or rate fitting."""
from pathlib import Path
from collections import Counter
import csv, shutil,sys,json,os
import numpy as np
L=Path(__file__).resolve().parents[1]; E=L.parent; R=E.parents[2]; D=E.parent
Q=L/'qa'; FD=L/'figure_data'
for p in (Q,FD):p.mkdir(exist_ok=True)
os.environ['MPLCONFIGDIR']=str(Q/'mpl')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from PIL import Image
from Bio import Phylo
def read(p):
 with open(p,encoding='utf-8-sig') as h:return list(csv.DictReader(h,delimiter='\t'))
idx={x['panel_id']:x for x in read(E/'figure_index.tsv')}
def src(p):
 p=Path(p); key=p.relative_to(D).as_posix()
 dst=FD/key;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 sources[key]=p.relative_to(R).as_posix()
 return dst
def get(k,i=0):return read(src(R/idx[k]['data_paths'].split(';')[i]))
def ext(p):return read(src(D/p))
def sub(rows,**kw):return [r for r in rows if all(r[k]==v for k,v in kw.items())]
def uniq(a):return list(dict.fromkeys(a))
F=['SDR114C','SDR117E','SDR119C','SDR368C']; S='Ta Td Tdic Tu Aet Hv Sc'.split()
C=['#17659b','#c24e12','#00836c','#875395']; M='os^D'
navy='#19354a'; teal='#007b80'; muted='#52697a'; pale='#eaf1f4'; silver='#bacad4'
A=['#226ab0','#d48713','#704785'];dup=['#187c86','#53638c','#a13d68']
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.labelcolor':navy,'text.color':navy,'axes.edgecolor':muted,'axes.linewidth':.65,'axes.spines.right':False,'axes.spines.top':False,'xtick.color':navy,'ytick.color':navy,'xtick.major.size':2,'ytick.major.size':2,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'SDR','hatch.linewidth':.6})
def start(h,w=7.085):
 global fig,W,H,sources,rng
 W,H=w,h;sources={};rng=np.random.default_rng(501)
 fig=plt.figure(figsize=(w,h))
def ax(x,y,w,h,grid='y'):
 a=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H]);a.set_axisbelow(True)
 if grid:a.grid(axis=grid,color='#dfe8ed',lw=.55)
 return a
def note(x,y,t,size=8.5,c=navy,b=False,ha='left'):
 return fig.text(x/W,1-y/H,t,fontsize=size,ha=ha,va='center',color=c,weight='bold' if b else 'normal')
def title(y,l,t,x=.08):
 note(x,y,l,12,teal,True);note(x+.29,y,t,10,navy,True)
def key(y,counts=None):
 for j,f in enumerate(F):
  x=.34+j*1.71
  fig.add_artist(Line2D([x/W],[1-y/H],marker=M[j],color=C[j],ms=6,transform=fig.transFigure))
  note(x+.14,y,f+(f'  ({counts[j]})' if counts is not None else ''),8.5,navy,True)
def save(k):
 out=L/'figures'/('supplementary' if k.startswith('S') else 'main');out.mkdir(parents=True,exist_ok=True)
 stem=out/('Figure_'+k)
 fig.canvas.draw();rend=fig.canvas.get_renderer()
 seen=[];hidden=set()
 for axis in fig.axes:
  for ticks,limits in [(axis.xaxis.get_major_ticks(),axis.get_xlim()),(axis.yaxis.get_major_ticks(),axis.get_ylim())]:
   for tick in ticks:
    if not min(limits)-1e-8<=tick.get_loc()<=max(limits)+1e-8:hidden.update([tick.label1,tick.label2])
 for t in fig.findobj(mpl.text.Text):
  if t in hidden or not t.get_visible() or not t.get_text() or not t.get_window_extent(rend).width:continue
  z=t.get_window_extent(rend)
  for prev,box in seen:
   if min(z.x1,box.x1)-max(z.x0,box.x0)>1.2 and min(z.y1,box.y1)-max(z.y0,box.y0)>1.2:print('OVERLAP',k,t.get_text(),prev)
  seen.append((t.get_text(),z))
  if z.x0< -1 or z.y0< -1 or z.x1>fig.bbox.x1+1 or z.y1>fig.bbox.y1+1:print('CHECK',k,t.get_text()[:50])
 if os.getenv('SDR_BOUNDS'):
  print(k,'标签数',len(seen));plt.close(fig);return
 for fmt in ['pdf','svg','png']:fig.savefig(stem.with_suffix('.'+fmt),dpi=320 if not k.startswith('S') else 300,metadata={'Date':None} if fmt=='svg' else None)
 plt.close(fig)
 with Image.open(stem.with_suffix('.png')) as im:
  im.thumbnail((990,1600));im.convert('RGB').save(Q/(k+'.jpg'),quality=93)
 (FD/(k+'.json')).write_text(json.dumps(dict(width_in=W,height_in=H,sources=sources),indent=2)+'\n')
 print(k,len(sources),flush=True)
def heat(a,m,xt,yt,fmt='.0f',vmax=None,cmap='Blues',vmin=0,rot=0,fs=8.5):
 m=np.array(m,float);vmax=vmax or np.nanmax(m)
 a.pcolormesh(m,cmap=cmap,vmin=vmin,vmax=vmax,edgecolor='white',lw=.7)
 a.invert_yaxis();a.set_xticks(np.arange(len(xt))+.5,xt,rotation=rot);a.set_yticks(np.arange(len(yt))+.5,yt);a.tick_params(length=0)
 a.spines[:].set_visible(False)
 for (j,i),v in np.ndenumerate(m):
  a.text(i+.5,j+.5,format(v,fmt) if np.isfinite(v) else 'NA',color='white' if v>.61*vmax else navy,ha='center',va='center',size=fs)
def dist(a,vals,labels=F,cols=C):
 for j,l in enumerate(vals):
  a.scatter(rng.uniform(j-.23,j+.23,len(l)),l,s=7,color=cols[j],alpha=.46,lw=0)
  a.boxplot(l,positions=[j],widths=.48,showfliers=False,medianprops=dict(color=navy,lw=1.6),boxprops=dict(color=navy),whiskerprops=dict(color=navy),capprops=dict(color=navy))
 a.set_xticks(range(len(vals)),labels,fontsize=8)
def f1():
 start(5.45);d=get('1A');d2=get('1B')
 m=np.array([[int(sub(d,species_id=s,family=f)[0]['frozen_loci']) for s in S] for f in F])
 den=np.array([int(sub(d,species_id=s)[0]['coding_denominator']) for s in S])
 z=np.array([[float(sub(d2,species_id=s,family=f)[0]['strict_per_1000_coding']) for s in S] for f in F])
 assert m.sum(1).tolist()==[111,142,45,18] and np.allclose(m*1000/den,z)
 title(.17,'A','Strict loci across seven reference assemblies');key(.49,m.sum(1))
 a=ax(.72,.74,6.22,1.67);v=np.zeros(7)
 for j,l in enumerate(m):
  a.bar(S,l,bottom=v,color=C[j],width=.63,edgecolor='white',linewidth=.55)
  for i,n in enumerate(l):
   if n>=9:a.text(i,v[i]+n/2,str(n),ha='center',va='center',color='white',size=8)
  v+=l
 for i,n in enumerate(v):a.text(i,n+2,str(int(n)),ha='center',weight='bold')
 a.set_ylim(0,112);a.set_ylabel('Loci per reference')
 title(2.95,'B','Abundance per 1,000 coding loci');a=ax(1.09,3.26,5.86,1.45,None)
 heat(a,z,S,F,'.3f')
 for t,c in zip(a.get_yticklabels(),C):t.set_color(c);t.set_weight('bold')
 note(.11,5.15,'Coding loci',8,muted)
 for i,n in enumerate(den):note(1.09+(i+.5)*5.86/7,5.15,f'{n:,}',8,muted,ha='center')
 save('1')
def f2():
 start(7.3);title(.17,'A','Exon and intron counts');title(.17,'B','Coding and protein lengths',3.62)
 for j,(id,field,lab) in enumerate([('2A','exon_count','Exons'),('2A','intron_count','Introns'),('2B','cds_nt','CDS (nt)'),('2B','protein_aa','Protein (aa)')]):
  a=ax(.59+(j//2)*3.62,.56+j%2*1.77,2.79,1.24);d=get(id);dist(a,[[int(x[field]) for x in sub(d,SDR_family=f)]for f in F]);a.set_title(lab,fontsize=9,pad=4)
  if id=='2A':a.yaxis.set_major_locator(mpl.ticker.MaxNLocator(integer=True,nbins=5))
 title(4.1,'C','E-model proteins at the lower median length rank')
 d=get('2C');a=ax(2.29,4.43,4.62,2.15,'x')
 for i,r in enumerate(sub(d,record='selected_example')):
  y=3-i;tx=r['transcript_id'];c=C[i];a.hlines(y,1,int(r['protein_aa']),color=navy,lw=1.2)
  note(.11,4.43+(i+.39)*2.15/4,F[i]+'   '+r['protein_aa']+' aa',8.3,c,True);note(.11,4.43+(i+.71)*2.15/4,tx,8)
  for j,e in enumerate(sub(d,record='GA_domain',transcript_id=tx)):
   st,en=int(e['start']),int(e['end']);a.barh(y-.17*j-.11,en-st+1,left=st,height=.144,color=c,alpha=1-.2*j)
   a.text(en+4,y-.17*j-.11,e['pfam_version'].split('.')[0],va='center',size=7.25)
  for e in sub(d,record='motif',transcript_id=tx):
   u=e['pattern']=='cofactor_like';a.plot((int(e['start'])+int(e['end']))/2,y+.13,'v' if u else '|',ms=6,color=teal if u else navy)
 a.set(xlim=(0,590),ylim=(-.62,3.38),yticks=[],xlabel='Residue position (aa)');a.spines['left'].set_visible(False)
 note(.12,6.88,'▼   Cofactor-like',8,teal);note(.12,7.1,'|    YxxxK-like',8);note(4.6,7.12,'Bars show Pfam GA hits',8,muted)
 save('2')


def f3():
 start(8.03);title(.18,'A','Chromosome positions of 306 strict loci');key(.47)
 d=get('3A');a=ax(.7,.74,6.26,2.09)
 n=0
 for s in S:
  cs=sub(d,species_id=s,record='chromosome')
  a.text(n+(len(cs)-1)/2,1.02,s,transform=a.get_xaxis_transform(),ha='center',weight='bold')
  for r in cs:
   ch=r['chromosome'];a.vlines(n,0,int(r['span_bp'])/1e6,color=silver,lw=2)
   for x in sub(d,species_id=s,record='locus',chromosome=ch):
    j=F.index(x['family']);a.plot(n+(j-1.5)*.13,int(x['start'])/1e6,M[j],ms=3.2,color=C[j],mew=.22,mec='white')
   a.text(n,-.024-.084*(cs.index(r)%2),ch,ha='center',va='top',rotation=90,transform=a.get_xaxis_transform(),fontsize=7)
   n+=1
  n+=1.35
 a.set(xticks=[],xlim=(-1,n-1.35),ylim=(0,1000),ylabel='Position (Mb)')
 note(.28,3.3,'Unplaced (10)     Ta  3      Td  4      Tdic  0      Tu  3      Aet  0      Hv  0      Sc  0',8.5,muted)
 title(3.61,'B','Complete groups');title(3.61,'','179 slots, 176 distinct targets',3.21)
 a=ax(.48,3.98,2.43,1.05);d=get('3B')
 for j,co in enumerate(['strict','provisional']):
  rows=sub(d,cohort=co);bars=a.bar(np.arange(3)+(j-.5)*.36,[int(x['with_all_target_lineages'])for x in rows],.34,color=navy if not j else 'white',edgecolor=navy,hatch='///' if j else None)
  a.bar_label(bars,fontsize=8)
 a.set(xticks=range(3),xticklabels=['Ta ABD','Td AB','Tdic AB'],ylim=(0,19))
 note(.4,3.81,'Solid  strict /187     Hatched  core /227',8)
 a=ax(3.79,3.98,3.13,1.05);v=np.zeros(7)
 for j,k in enumerate(['strict_detected','provisional_only_detected']):
  z=[int(sub(d,target_species=s)[0][k])for s in S];a.bar(S,z,bottom=v,color='white' if j else navy,edgecolor=navy,hatch='///' if j else None);v+=z
 a.set_ylim(0,60);note(3.55,3.81,'Strict 143 / 143 loci    Core only 36 / 33 loci',8)
 note(.34,5.49,'10 of 12 complete strict Ta sets match 10 of 15 three-edge triads (Fig. S8).',8.5,muted)
 title(5.83,'C','Historical edges, incident loci and local clusters')
 rows=sub(get('3C'),species='all')
 for j,(x,h) in enumerate(zip([.55,1.82,2.78,3.76,4.61,5.52,6.56],['Family','Tandem','Proximal','Unresolved','Edges','Loci / total','Clusters'])):
  note(x,6.15,h,8.3,dup[j-1]if 1<=j<=3 else navy,True,'center')
  for i,r in enumerate(rows):
   v=r[['family','tandem_paralog_candidate','proximal_paralog_candidate','segmental_paralog_candidate','candidate_pairs','unique_participating_loci','local_clusters'][j]]
   if v=='NA':v='0'
   if j==5:v+=' / '+r['strict_denominator']
   note(x,6.42+i*.249,v,8.5,C[i] if not j and i<4 else navy,i==4 or not j,'center')
 note(.16,7.71,'123 local edges link 117 loci. Two cross-chromosome pairs have unresolved ancestry.',8.3,muted)
 save('3')
def f4():
 start(7.53)
 d=ext('phase05b/tree_sensitivity/figure_data/01_focal_support.tsv')
 tips=ext('phase05b/expansion/figure_data/08_tree_structure_SDR117E.tsv')
 anchors=ext('phase05e/review/checks/anchors.tsv')
 coords=ext('phase05e/review/checks/published_interval.tsv')
 ext('phase04e/SDR117E_Independent_Locus_Models.tsv')
 title(.18,'A','Supported leaf sets in the unrooted SDR117E tree')
 note(.17,.45,'Each row is one leaf. Brackets indicate membership only. Support refers to the full tree.',8.4,muted)
 for left,ch,color,ids,names in [(.18,'4A',teal,['L014','L055'],['Ta','Td']), (3.64,'7A',C[1],['L026','L064','L091','L080'],['Ta','Td','Tu','Tdic'])]:
  z=sub(d,focus='Ta_Td_'+ch)
  assert len(z)==7 and all(set(r['supported_side'].split(';'))==set(ids) and float(r['ufboot'])==100 for r in z)
  sh=[float(r['sh_alrt'])for r in z]
  note(left,.78,ch+'    SH '+f'{min(sh):g}–{max(sh):g}%   ·   UF 100%',9.4,color,True)
  for j,(tip,name)in enumerate(zip(ids,names)):
   y=1.09+.226*j
   r,=sub(tips,tip_id=tip)
   note(left+.11,y,str(1+int(r['y_order']))+'   '+tip,8.4,color,True)
   note(left+.96,y,name,8.4,navy,True)
   note(left+1.38,y,r['tree_transcript_id'],7.9)
  fig.add_artist(Line2D([(left+.04)/W,left/W,left/W,(left+.04)/W],[1-.99/H,1-.99/H,1-(y+.09)/H,1-(y+.09)/H],lw=1.6,color=color,transform=fig.transFigure))
 note(.29,1.69,'S2B rows 51–52 and 55–58',8.4,muted)
 note(.29,1.91,'Seven model and alignment scenarios',8.4,muted)
 title(2.25,'B','Exons in the four evidence models, oriented 5′ to 3′')
 d=get('4B');z=sub(d,panel='structure');loc=uniq(x['locus'] for x in z);a=ax(2.66,2.5,4.15,1.16,'x')
 for i,j in enumerate([0,2,1,3]):
  rr=sub(z,locus=loc[j]);st=min(int(x['exon_start']) for x in rr);en=max(int(x['exon_end'])for x in rr)
  color=teal if i<2 else C[1]
  a.hlines(i,0,(en-st+1)/1000,color=muted,lw=.9,zorder=.8)
  for r in rr:
   l,h=int(r['exon_start']),int(r['exon_end']);a.barh(i,(h-l+1)/1000,left=((l-st) if r['strand']=='+' else en-h)/1000,height=.43,color=color)
  note(.13,2.5+(i+.5)*1.16/4,['Ta  4A','Td  4A','Ta  7A','Td  7A'][i],8,color,True);note(.76,2.5+(i+.5)*1.16/4,rr[0]['transcript'],8)
 a.set(yticks=[],ylim=(3.5,-.5),xlim=(0,3.3),xlabel='Distance from transcript start (kb)');a.spines['left'].set_visible(False)
 note(.16,3.94,'Td 7A     Tree .1    /    Evidence .8',8,muted)
 title(4.35,'C','Corresponding sites and ordered anchors within each reference')
 for i,row in enumerate([['Reference','4A locus','7A locus','Left / right'],['Ta','TraesCS4A03G0970700','TraesCS7A03G0214000'],['Td v1','TRITD4Av1G234280','TRITD7Av1G026230'],['Tdic','TRIDC4AG058480 *','TRIDC7AG010200'],['Td Rel.2.0','TrturSVE4A02G01089160','TrturSVE7A02G01874580','—']]):
  if 1<=i<=3:
   r,=sub(anchors,ref=['Ta','Td','Tdic'][i-1],scale='50genes');row.append(r['left']+' / '+r['right'])
  for x,t in zip([.18,1.39,3.8,6.06],row):note(x,4.65+.235*i,t,8.1 if i else 8.5,navy if i else teal,i==0)
 note(.17,5.88,'* Provisional model. Counts use ±50 genes. Both Td assemblies represent the same cultivar.',8,muted)
 title(6.2,'D','Zavitan 4A   /   Published 4AL–7BS interval and the focal locus')
 left,right,f=[int(r['start_1based']) for r in coords]
 assert f-right==9880673
 a=ax(.27,6.43,6.55,.42,None);a.set(xlim=(639900000,651400000),ylim=(0,1));a.axis('off')
 a.hlines(.5,left,f,color=silver,lw=2);a.axvspan(left,right,.12,.88,color='#edbb72');a.scatter([left,right,f],[.5]*3,s=[20,20,50],color=[navy,navy,teal],zorder=5)
 note(3.5,6.49,'9.881 Mb from right anchor',8.5,navy,True,'center')
 note(.17,7,'TRIDC4AG056470 / 056510',8.4,navy,True);note(.17,7.23,'640.594–640.878 Mb   (Dvorak et al., 2018)',8,muted)
 note(6.88,7,'TRIDC4AG058480',8.4,teal,True,'right');note(6.88,7.23,'650.759 Mb   •   release 63',8,muted,False,'right')
 save('4')

def f5():
 start(7.3);title(.17,'A','Peak organ among 85 expressed loci');title(.17,'','Breadth across 95 loci',4.15)
 d=get('5A');e=get('5A',1);org=['root','stem','leaf','spike','grain'];v=[int(sub(d,family=f)[0]['peak_ge1'])for f in F]
 heat(ax(1.42,.53,2.63,1.49,None),[[int(sub(d,family=f,organ=o)[0]['peak_organ_ge1_n'])*100/n for o in org] for f,n in zip(F,v)],org,[f+' ('+str(n)+')'for f,n in zip(F,v)],'.0f',100)
 a=ax(4.62,.53,2.31,1.49);dist(a,[[int(x['stages_ge1'])for x in sub(e,family=f)]for f in F],[x[3:] for x in F]);a.set_yticks([0,5,10,15])
 note(1.4,2.46,'Loci by peak organ (%)',8.5);note(4.45,2.46,'Conditions at ≥1 TPM by SDR family',8)
 title(2.88,'B','Chinese Spring expression by organ and stage')
 note(.15,3.13,'Mean TPM ± provider SD   •   Independent vertical scales',8.5,muted)
 d=get('5B')+get('5B',1)
 for j,g in enumerate(uniq(x['gene_id']for x in d)):
  a=ax(.76,3.48+1.12*j,6.17,.82);rows=sub(d,gene_id=g)
  for i in [1,3]:a.axvspan(3*i-.5,3*i+2.5,color=pale,zorder=-3)
  y=np.array([float(x['mean_TPM'])for x in rows]);sd=np.array([float(x['provider_SD']) for x in rows])
  a.bar(range(15),y,.58,color=C[1],yerr=sd,error_kw=dict(elinewidth=.9,capsize=2,ecolor=navy))
  a.set_xlim(-.5,14.5);a.set_ylabel('TPM');a.locator_params(axis='y',nbins=3);a.set_title(['4A','7A','TaFAR4 match'][j]+'   ·   '+g,loc='left',size=8.5,pad=3)
  if j==2:
   a.set_xticks(range(15),[x['organ_stage'].split('_')[1]for x in rows],size=8)
   for i,o in enumerate(org):a.text(3*i+1,-.55,o,transform=a.get_xaxis_transform(),ha='center',weight='bold')
  else:a.set_xticks([])
 save('5')


def fS1():
 start(7.3);title(.17,'A','Strict and core provisional counts by reference');d=get('S1A');z=get('S1B')
 a=ax(.67,.76,6.22,1.8);key(.47)
 for j,co in enumerate(['S','P']):
  v=np.zeros(7);pos=np.arange(7)+(j-.5)*.38
  for i,f in enumerate(F):
   l=[int(sub(d,species_id=s,cohort=co,family=f)[0]['loci_in_group'])for s in S]
   a.bar(pos,l,.36,bottom=v,color='white' if j else C[i],hatch='////' if j else None,edgecolor=C[i],linewidth=.6);v+=l
  assert sum(v)==[316,393][j]
  for x,n in zip(pos,v):a.text(x,n+3,str(int(n)),ha='center',size=8)
 a.set(ylim=(0,131),xticks=range(7),xticklabels=S,ylabel='Loci')
 note(.68,3,'Solid   strict (316)       Hatched   core provisional (393, including strict)',8.5)
 title(3.39,'B','Additional loci per 1,000 coding loci in the core provisional set')
 heat(ax(1.07,3.69,5.83,1.31,None),[[float(sub(z,species_id=s,family=f,cohort='P')[0]['delta_per_1000_from_S']) for s in S] for f in F],S,F,'.3f')
 title(5.55,'C','Overlapping exclusions');title(5.55,'D','Trait sensitivity',4.46)
 d=get('S1C');heat(ax(1.92,5.86,2.29,1.08,None),[[int(sub(d,species=s,reason=r)[0]['n'])for s in S]for r in uniq(x['reason'] for x in d)],S,['Identity','Family evidence','Core / FAR match','Incomplete model','Integrity warning'],fs=8)
 d=get('S1D');v=Counter(x['status']for x in d)
 for i,(k,t) in enumerate(zip(['两个队列均支持','方向一致但幅度敏感','对队列定义明显敏感'],['Supported in both','Magnitude sensitive','Cohort sensitive'])):
  note(4.6,6.03+.34*i,str(v[k]),11,teal,True);note(4.91,6.03+.34*i,t)
 save('S1')
def fS2():
 for j,f in enumerate(F):
  k='S2'+'ABCD'[j];n=[114,145,48,21][j];h=n*.189;start(h+1.46,14)
  d=get(k);tips={x['tip_id']:x for x in d}
  tree=Phylo.read(src(D/f'phase03c/{f}/strict/ml.treefile'),'newick')
  branch=ext(f'phase03c/{f}/strict/branch_support.tsv')
  leaves=tree.get_terminals();assert len(tips)==len(leaves)==n and set(tips)=={l.name for l in leaves}
  xs=tree.depths();ys={l:i for i,l in enumerate(leaves)};mx=max(xs.values())
  title(.19,k[-1],f'{f}    |    {n-3} strict loci and three reference sequences     ·     '+['JTT+I+G4','JTT+R4','JTT+R2','WAG+G4'][j])
  note(.14,.45,'Unrooted ML   /   filled nodes meet 80% SH-aLRT and 95% UFBoot. Support is listed by descendant row span.   *   T differs from E.   Grey exons contain colored CDS segments.',9)
  if j==1:note(8.32,.19,'4A    51–52 (Ta, Td)         7A    55–58 (Ta, Td, Tu, Tdic)',10,teal,True)
  a=ax(.29,.93,4.43,h,None);b=ax(9.98,.93,3.82,h,'x')
  for x in [a,b]:x.set(ylim=(n-.5,-.5),yticks=[]);x.spines['left'].set_visible(False)
  a.set(xlim=(-mx*.01,mx*1.02),xlabel='Substitutions per site');b.set_xlabel('Distance from 5′ end (kb)')
  for x,t in zip([.29,4.85,5.28,5.91,6.4,8.42,9.12,9.98],['Protein tree','Row','Tip','Ref.','T transcript or reference ID','Span','SH / UF','Exon and CDS architecture']):note(x,.75,t,8.5,navy,True)
  for l,i in [(l,ys[l])for l in leaves]:
   r=tips[l.name];ref=r['role']=='reference';y=.93+(i+.5)*.189
   if i%2==0:
    for x in [a,b]:x.axhspan(i-.5,i+.5,color='#f2f6f8',zorder=-4)
    fig.add_artist(Rectangle((4.77/W,1-(y+.094)/H),5.19/W,.188/H,fc='#f2f6f8',ec='none',zorder=-3,transform=fig.transFigure))
   if j==1 and i in (50,51,54,55,56,57):
    assert int(r['y_order'])==i
    fig.add_artist(Rectangle((4.77/W,1-(y+.094)/H),5.19/W,.188/H,fc='#c5e9e6' if i<52 else '#ffe2c8',ec='none',zorder=-2,transform=fig.transFigure))
   a.hlines(i,xs[l],mx*1.02,lw=.4,ls=':',color=silver)
   lab=r['tree_protein_id'] if ref else r['tree_transcript_id']
   diff=r['tree_transcript_id']!=r['evidence_transcript_id']
   for x,t in zip([4.85,5.28,5.91,6.4],[f'{i+1:03}',l.name,'ref' if ref else r['stable_locus_key'].split('|')[0],lab+(' *'if diff else '')]):note(x,y,t,8,muted if ref else navy)
   if ref:continue
   st,en=int(r['tx_start']),int(r['tx_end']);b.plot([0,(en-st+1)/1000],[i,i],color=muted,lw=.7,zorder=1)
   for field,col,ht in [('exon_coordinates',silver,.71),('cds_coordinates_phase',C[j],.43)]:
    for seg in r[field].split(';'):
     lo,hi=map(int,seg.split(':')[0].split('-'));assert st<=lo<=hi<=en
     b.barh(i,(hi-lo+1)/1000,left=((lo-st) if r['strand']=='+'else en-hi)/1000,color=col,height=ht,zorder=2)
  used=set();cnt=0
  for p in tree.get_nonterminals(order='postorder'):
   v=[ys[ch]for ch in p.clades];ys[p]=(min(v)+max(v))/2
   a.vlines(xs[p],min(v),max(v),color=navy,lw=.63)
   for ch in p.clades:a.hlines(ys[ch],xs[p],xs[ch],color=navy,lw=.63)
   if p==tree.root:continue
   rows=[ys[t] for t in p.get_terminals()];iy=max(ys[t] for t in p.clades[0].get_terminals())
   assert iy not in used;used.add(iy);y=.93+(iy+.5)*.189
   high=False
   if p.name:
    sh,uf=map(float,p.name.split('/'));high=sh>=80 and uf>=95;cnt+=1
    names={l.name for l in p.get_terminals()}
    assert any((set(r['side_a'].split('|'))==names or set(r['side_b'].split('|'))==names) and float(r['sh_alrt'])==sh and float(r['ufboot'])==uf for r in branch)
    a.plot(xs[p],ys[p],'o',color=navy,mfc=navy if high else 'white',ms=3.8,mew=.55)
   note(8.42,y,f'{min(rows)+1}–{max(rows)+1}',7.7,muted)
   note(9.12,y,p.name or 'NA',7.7,navy if high else muted,high)
  assert cnt==sum(x['sh_alrt']!='NA'for x in branch);print(f,cnt,len(branch));b.set_xlim(left=-.01);save(k)
def fS3():
 start(8.5);title(.17,'A','E proteins by cohort');title(.17,'B','Model changes in strict loci',3.35)
 d=get('S3A');a=ax(.66,.61,2.56,1.92)
 for i,f in enumerate(F):
  for j,co in enumerate(['True',None]):
   v=[int(r['protein_aa']) for r in sub(d,SDR_family=f) if (not co or r['in_S']==co) and r['protein_aa']!='NA']
   a.scatter(rng.uniform(i-.32+j*.35,i-.04+j*.35,len(v)),v,facecolors=C[i] if not j else 'none',edgecolors=C[i],lw=.6,s=9,alpha=.6)
 a.set_xticks(range(4),[x[3:]for x in F]);a.set_ylabel('Length (aa)');note(.59,2.97,'Filled  strict    Open  core provisional',8)
 d=get('S3B');e=get('S3E')
 mat=[[sum(r[k]=='True' for r in sub(d,SDR_family=f)) for k in ['id_changed','protein_sequence_changed','exon_count_changed']]+[sum(r['tree_transcript_id']!=r['evidence_transcript_id'] for r in sub(e,SDR_family=f))]for f in F]
 heat(ax(4.43,.61,2.43,1.92,None),mat,['R ID','R aa','R exons','T ID'],F);note(3.68,2.97,'Counts relative to the E model',8)
 title(3.39,'C','Reviewed extreme models');title(3.39,'D','Within-group ranges',4.04)
 d=get('S3C');a=ax(2.13,3.88,1.67,1.55,'x')
 for i,r in enumerate(d):
  v=[int(r[k+'_protein_aa']) for k in ('left','right')];a.plot(v,[i,i],color=silver);a.scatter(v,[i,i],color=[navy,teal],s=24)
 a.set_yticks(range(6),[r['gene_id']+'  '+r['contrast'] for r in d],size=8);a.invert_yaxis();a.set_xlabel('Protein (aa)')
 d=get('S3D');a=ax(4.81,3.88,2.05,1.55);z=[[int(r['protein_aa_range'])for r in sub(d,cohort=co)if r['protein_aa_range']!='NA'] for co in ['strict','provisional']]
 dist(a,z,[f'{t} ({len(v)})'for t,v in zip(['Strict','Core'],z)],[navy,muted]);a.set_ylabel('Range (aa)')
 note(.23,5.92,'Navy  E    Teal  R or T',8);title(6.27,'E','Paired R − E');title(6.27,'F','SDR117E focal models',3.34)
 a=ax(.74,6.74,2.53,1.18);dist(a,[[int(x['representative_minus_evidence_protein_aa'])for x in sub(e,SDR_family=f)]for f in F],[f[3:]for f in F]);a.set_ylabel('Difference (aa)')
 d=sub(get('S3F'),record='model');a=ax(5.57,6.74,1.29,1.18,'x')
 a.barh(range(5),[int(x['protein_aa'])for x in d],color=C[1],height=.6)
 a.set_yticks(range(5),[x['transcript_id']+'  '+''.join(l for l,v in zip('ERT',['is_evidence','is_representative','is_tree_input'])if x[v]=='True') for x in d],fontsize=8);a.invert_yaxis();a.set_xlabel('Protein (aa)')
 save('S3')


def fS4():
 start(7.77);title(.18,'A','SDR117E split support (%)');title(.18,'B','Topological sensitivity',3.44)
 d=get('S4A');sc=uniq(r['scenario']for r in d)
 a=ax(1.21,.67,2.1,2.32,None)
 m=[[float(sub(d,scenario=s,focus='Ta_Td_'+ch)[0]['sh_alrt']) for ch in ['4A','7A']]+[100]for s in sc]
 heat(a,m,['4A SH','7A SH','Both UF'],sc,'.1f',100,vmin=98)
 for t,v in zip(a.texts,np.ravel(m)):t.set_color(navy if v<99.3 else 'white')
 d=get('S4B');a=ax(4.85,.67,2.05,2.32,None)
 heat(a,[[float(r[k])for k in ['RF_normalized','high_topology_retention','high_dual_retention']]for r in d],['RF','Topo.','Dual'],['114C  full','117E  full','119C  full','117E  repeat','117E  single','117E  mask'],'.3f',1,fs=8)
 note(.22,3.47,'SH = SH-aLRT    UF = UFBoot      RF = normalized distance    Topo. / Dual = retained fractions',8)
 title(3.86,'C','SDR117E alignment occupancy by scenario')
 d=get('S4C');a=ax(1.19,4.27,5.32,2.02,None);m=np.full((7,900),np.nan)
 for i,s in enumerate(sc):
  z=sub(d,scenario=s);m[i,:len(z)]=[float(x['occupancy']) for x in z]
 a.pcolormesh(m,vmin=0,vmax=1,cmap='viridis');a.set_yticks(np.arange(7)+.5,sc);a.invert_yaxis();a.set_xlabel('Column in each alignment');a.spines[:].set_visible(False)
 fig.colorbar(a.collections[0],cax=ax(6.57,4.27,.1,2.02,None),ticks=[0,.5,1]).solids.set_rasterized(False)
 note(.16,7.02,'4A   L014 / L055  (rows 51–52)      7A   L026 / L064 / L091 / L080  (rows 55–58)',8.4,teal,True)
 note(.16,7.31,'A1   repeat      A3   single replacement      A4   paired mask      •      Row numbers refer to S2B.',8)
 note(.16,7.56,'7A includes Ta, Td, Tu and Tdic. Support is for the four-leaf side in the full tree.',8)
 save('S4')
def fS5():
 start(4.1);d=get('S5');title(.2,'A','Qualified priority pairs');title(.2,'B','Contributing groups',3.52)
 for j,k in enumerate(['rates','groups']):
  a=ax(.78+j*3.53,.65,2.49,2.47,None)
  heat(a,[[int(sub(d,min_coverage=c,min_codons=n)[0][k])for c in ['0.7','0.8','0.9']]for n in ['100','150','200']],['70%','80%','90%'],['100','150','200'],vmax=[394,26][j])
  a.set_xlabel('Minimum coverage of both models');a.set_ylabel('Minimum codons')
  a.add_patch(Rectangle((1.03,1.03),.94,.94,fill=False,edgecolor='#ffc342',lw=2.4))
 note(.34,3.86,'Gold outline   primary filter      •      0.01 ≤ dS < 2      •      394 priority pairs across 26 groups',8.5)
 save('S5')
def fS6():
 start(11.57,9.7);title(.2,'A','Placed loci per 1,000 coding loci')
 d=get('S6A');gr=sub(d,group_type='subgenome');keys=uniq((x['species_id'],x['subgenome']) for x in gr)
 mat=[]
 for s,g in keys:
  z=sub(d,species_id=s,subgenome=g)
  mat.append([sum(float(x['strict_per_1000_coding']) for x in z if x['group_id'].startswith(str(i))) for i in range(1,8)]+[sum(float(x['strict_per_1000_coding']) for x in sub(z,group_type='subgenome'))])
 assert sum(int(x['strict_loci_in_group'])for x in gr)==306
 a=ax(1.04,.58,4.41,3.01,None);heat(a,mat,list('1234567')+['All'],[s+' '+g for s,g in keys],'.2f',fs=8)
 title(.21,'B','Strict pairs',5.8);old=get('S6B');new=ext('phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv')
 z=[Counter(x['relationship'] for x in sub(ds,cohort='strict'))for ds in [old,new]]
 labs=['Tree review','Orthology','Multicopy','Hom. collinear','Hom. 03A','Proximal','Tandem','Unresolved']
 a=ax(7.37,.58,2.06,3.01,None);heat(a,[[c[r] for c in z]for r in ['collinear_tree_discordance_review','collinear_orthology_candidate','collinear_multicopy_review','homeolog_collinear_candidate','homeolog_phase03a_supported','proximal_paralog_candidate','tandem_paralog_candidate','segmental_paralog_candidate']],['04A','04D'],labs)
 note(5.98,4,'04A capped archive   /   04D uncapped replay',8.5)
 title(4.4,'C','Ordered local anchors around SDR117E in matched references (±50 genes)')
 d=get('S6C')
 for j,s in enumerate(S[:3]):
  a=ax(.69+3.15*j,4.97,2.42,1.62)
  v=[x for x in d if x['scale']=='50genes'and x['source'].startswith(s+'|')and x['target'].startswith(s+'|') and '4A'in x['source']and '7A'in x['target']]
  for high in ['False','True']:
   rows=sub(v,in_longest_collinear_chain=high);a.scatter([int(x['source_rank_offset'])for x in rows],[int(x['target_rank_offset'])for x in rows],s=13,color=teal if high=='True' else silver,marker='o' if high=='True' else 'x')
  a.set(xlim=(-52,52),ylim=(-52,52),xlabel='4A rank offset');a.set_title(f'{s}   ·   {len(rows)} ordered anchors',size=9)
  if not j:a.set_ylabel('7A rank offset')
  a.axvline(0,color=silver,lw=.6)
 note(.63,7.28,'Circles   longest ordered chain      ×   other matches     |     Ranks are relative to the focal genes.',8.5)
 note(.21,7.54,'Circle   left anchor end     |   right anchor start                                  Junctions with fragments / total',8,muted)
 title(7.81,'D','Candidate anchor projections');title(7.81,'E','External G models',5.73)
 d=get('S6D');a=ax(1.18,8.07,4.16,2.05,'x')
 for i,r in enumerate(d):
  ends=[r['independent_'+x]for x in ['left_anchor_end','right_anchor_start']]
  if 'NA'not in ends:a.hlines(i,*[float(x)/1e6 for x in ends],color=silver)
  for j,x in enumerate(ends):
   if x!='NA':a.plot(float(x)/1e6,i,['o','|'][j],color=[navy,teal][j],ms=[4,8][j])
 a.set_yticks(range(len(d)),[r['source'].split('|')[0]+' / '+r['target_lineage'] for r in d],size=8);a.invert_yaxis();a.set_xlabel('Independent Svevo Rel.2.0, Chr4A (Mb)')
 d=get('S6E');a=ax(7.12,8.07,2.25,2.05,'x')
 a.barh(range(len(d)),[int(r['amino_acids'])for r in d],height=.58,color=muted)
 for i,r in enumerate(d):a.text(int(r['amino_acids'])+10,i,r['junctions_with_independent_fragments']+'/'+r['junction_count'],va='center',size=8)
 a.set_yticks(range(len(d)),[r['model_id']for r in d],size=8);a.invert_yaxis();a.set(xlim=(0,660),xlabel='Protein (aa)')
 note(.22,10.85,'D    Separate endpoints mapped for 11/14 comparisons. Nine rows near 655.906 Mb reuse three positions.',9,teal,True)
 note(.22,11.13,'Zavitan versus rye recovers the published TRIDC4AG056470 and TRIDC4AG056510 bounds (Dvorak et al., 2018).',9)
 note(.22,11.38,'These are genomic anchors. The focal gene lies 9.881 Mb beyond the right anchor in Zavitan. Panel E is a separate model check.',8.6,muted)
 save('S6')
def fS7():
 start(17.3,10.6);d=get('S7A');z=get('S7B');assert [r['gene_id']for r in d]==[r['gene_id']for r in z]
 for j,(rows,cap) in enumerate(zip([d,z],['log₂(mean TPM + 1)','Within-gene Z score'])):
  x=3.48+3.56*j;title(.18,'AB'[j],cap,x)
  a=ax(x,1.33,3.3,15.78,None);cols=list(d[0])[5:];m=np.array([[float(v[k])if v[k]!='NA'else np.nan for k in cols]for v in rows])
  assert m.shape==(95,15)
  a.set_facecolor(silver);im=a.pcolormesh(m,cmap='viridis' if not j else 'RdBu_r',vmin=0 if not j else -3,vmax=np.nanmax(m) if not j else 3)
  a.invert_yaxis();a.set_xticks(np.arange(15)+.5,[c.split('_')[1]for c in cols],rotation=90,fontsize=8);a.xaxis.tick_top();a.tick_params(length=0)
  a.set_yticks([])
  for i,r in enumerate(d):
   if i and d[i-1]['family']!=r['family']:a.axhline(i,color='white',lw=1.1)
   if not j:
    y=1.33+(i+.5)*15.78/95;note(.08,y,r['family'],8,C[F.index(r['family'])],True)
    note(.82,y,r['subgenome'],8,dict(zip('ABD',A)).get(r['subgenome'],muted),True);note(1.11,y,r['gene_id'],8)
  for i,org in enumerate(['root','stem','leaf','spike','grain']):
   note(x+.33+.66*i,.86,org,8,ha='center')
   if i:a.axvline(3*i,color='white',lw=.8)
  fig.colorbar(im,cax=ax(x+.1,.4,3.08,.096,None),orientation='horizontal').solids.set_rasterized(False)
 note(.09,1.07,'Family       SG    Chinese Spring gene ID',8.5,navy,True)
 save('S7')
def fS8():
 start(7.98,8.8);title(.19,'A','Relative contribution to the sum of three mean TPM values')
 d=get('S8');grp=uniq(x['group_id'] for x in d);st=uniq(x['organ_stage'] for x in d)
 for j,c in enumerate(A):note(2.57+j*.73,.54,'■  '+'ABD'[j],10,c,True)
 note(4.98,.54,'Grey   total <1 TPM (108 of 225)',8.5,muted)
 matches={r['triad'] for r in ext('phase05e/review/checks/triad_crosswalk.tsv') if r['same_set']=='True'};assert len(matches & set(grp))==10
 a=ax(2.33,1.24,6.32,5.99,None)
 for j,g in enumerate(grp):
  for i,k in enumerate(st):
   r,=sub(d,group_id=g,organ_stage=k);v=j
   if r['eligibility']=='descriptive':
    for u,c in zip('ABD',A):
     t=float(r[u+'_share']);a.add_patch(Rectangle((i+.08,v),.84,t*.9,fc=c));v+=t*.9
    assert abs(v-j-.9)<1e-6
   else:a.add_patch(Rectangle((i+.08,j),.84,.9,fc='#e0e6ea'))
 a.set(xlim=(0,15),ylim=(15,0));a.set_yticks(np.arange(15)+.45,[('* ' if x in matches else '')+x for x in grp],fontsize=8.5);a.set_xticks(np.arange(15)+.5,[s.split('_')[1]for s in st],size=8);a.xaxis.tick_top();a.tick_params(length=0);a.spines[:].set_visible(False)
 for i,t in enumerate(['root','stem','leaf','spike','grain']):
  note(2.33+6.32*(i+.5)/5,.84,t,9,navy,True,'center')
  if i:a.axvline(3*i,color=silver,lw=.7)
 note(.15,7.41,'Each colored column spans 100% within a triad and condition. Segments run from A at the top to D at the bottom.',8)
 note(.15,7.73,'*   The three Ta genes match a complete strict group (10 of 15 triads). Six of these ten share a peak organ.',9,teal,True)
 save('S8')
def fS9():
 start(7.63,8.5);title(.18,'A','Retained upstream bases');title(.18,'B','Candidate hits per kb of ACGT',3.43)
 d=get('S9AB');a=ax(.78,.65,2.36,2.48)
 for i,v in enumerate(['1000','2000']):
  l=[int(x['clipped_bp'])for x in sub(d,window_bp=v)];assert len(l)==316 and l.count(0)==5
  a.scatter(rng.uniform(i-.22,i+.22,len(l)),l,color=muted,s=6,alpha=.4,lw=0);a.boxplot(l,positions=[i],widths=.56,whis=(0,100),medianprops=dict(color=teal,lw=2))
 a.set_xticks([0,1],['1 kb','2 kb']);a.set(ylabel='Retained length (bp)',xlabel='Nominal window')
 d=sub(get('S9AB',1),window_bp='2000');classes=uniq(r['tf_class'] for r in d)
 heat(ax(5,.65,3.3,2.48,None),[[float(sub(d,family=f,tf_class=t)[0]['hits_per_kb'])for f in F] for t in classes],F,['Other C4 zinc','AP2/EREBP','BBR/BPC','CPP','C2H2 zinc','bZIP','Other profiles'],'.2f')
 title(4,'C','SDR117E model hits   ·   2 kb upstream of the annotated E start')
 d=get('S10');wins=sub(get('S10',1),window_bp='2000');a=ax(2.47,4.6,5.8,1.75,'x');lab=[]
 for i,r in enumerate(wins):
  lab.append(r['gene_id']);a.hlines(i,-int(r['clipped_bp']),0,lw=2,color=silver)
  for j,strand in enumerate('+-'):
   for x in sub(d,gene_id=r['gene_id'],relative_strand=strand):
    a.plot(int(x['distal_offset_bp']),i+[-.12,.12][j],['^','v'][j],ms=4,color=[navy,teal][j])
 a.set_yticks(range(4),lab);a.set(xlim=(-2020,20),ylim=(3.45,-.45),xlabel='Distal offset relative to the E-model 5′ end (bp)')
 note(2.42,4.34,'▲  Same strand       ▼  Opposite strand       Grey line  retained interval',8.5,muted)
 note(.19,6.95,'JASPAR 2024   /   p ≤ 10⁻⁴, BH q ≤ 0.05 within matrix and window. Sequence matches alone do not establish regulation.',8)
 note(.19,7.22,'Model / strand / position hits and distinct intervals      2 kb   8,247 / 6,044        1 kb   4,489 / 3,445',9,teal,True)
 note(.19,7.45,'Intervals collapse identical locus and genomic endpoints. Overlapping hits can obscure one another.',8)
 save('S9')
def fS10():
 import textwrap
 start(9.11,8.55);title(.2,'A','BioMart GO coverage among strict loci (283 / 316)')
 d=get('S9C');a=ax(.8,.56,7.47,1.29);bars=a.bar(S,[100*int(x['GO_loci'])/int(x['loci'])for x in d],width=.68,color=navy)
 a.bar_label(bars,[r['GO_loci']+' / '+r['loci']for r in d],label_type='center',color='white',fontsize=8);a.set(ylabel='Coverage (%)',ylim=(0,103))
 d=get('S9C',1)
 for i,y in enumerate([2.38,5.28]):
  title(y,'BC'[i],['Chinese Spring GO terms   ·   domain-specific backgrounds','Chinese Spring KEGG pathways   ·   51 study and 13,087 background loci'][i])
  rows=[r for r in d if (r['domain']=='pathway')==bool(i)];a=ax(4.35,y+.39,3.95,1.84,'x')
  v=[-np.log10(float(r['BH_FDR']))for r in rows];a.barh(range(len(rows)),v,color=teal,height=.63);a.axvline(-np.log10(.05),color=navy,ls='--',lw=1)
  a.set_yticks(range(len(rows)),[textwrap.fill((''if i else ''.join(k[0].upper()for k in r['domain'].split('_'))+'   ')+r['term_name'].split(' - Triticum')[0],46)for r in rows],size=8.3);a.invert_yaxis();a.set_xlabel('−log₁₀(BH q)')
 note(.15,7.99,'Study / background     BP   39 / 56,664       MF   95 / 69,910       CC   21 / 49,754         Dashed line   q = 0.05',8.5)
 note(.15,8.31,'SDR117E accounts for all 39 BP loci and all 39 GO:0080019 hits among 95 MF loci. CC includes no SDR117E loci.',8.5,teal,True)
 note(.15,8.60,'B    First three significant entries in source order plus terms of interest, sorted by q and limited to six.',8.5)
 note(.15,8.85,'C    Up to six significant pathways, ranked by q. Tests use separate eligible backgrounds. Full results in Table S9.',8.5)
 save('S10')
def retain():
 for subdir in ('main','supplementary'):
  folder=L/'figures'/subdir;folder.mkdir(exist_ok=True,parents=True)
  for f in (E/'layout/figures'/subdir).glob('Figure_*'):
   if f.stem.split('_')[-1] in '1 2 5 S1 S3 S5 S7'.split():shutil.copyfile(f,folder/f.name)
if __name__=='__main__':
 if not sys.argv[1:]:retain()
 for k in sys.argv[1:] or '3 4 S2 S4 S6 S8 S9 S10'.split():globals()['f'+k]()
