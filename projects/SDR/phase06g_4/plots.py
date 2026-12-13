from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
st=statistics
B=S/'phase05b/expansion'
families=fam
species='Ta Td Tdic Tu Aet Hv Sc'.split()
P=G/'Source';L=F/'logs';G=G/'Figures'
for p in (G,P):p.mkdir(exist_ok=True)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'DejaVu Sans','svg.hashsalt':'sdr'})
ink='#172f45';sea='#005f81';rust='#a23f0f';pale='#deeeed';gray='#53697a';grid='#cedbe1';gold='#faeadc'
def new(h=90):
 global fig,a
 fig=plt.figure(figsize=(8,h*.08))
 a=fig.add_axes([0,0,1,1],xlim=(0,100),ylim=(h,0));a.axis('off')
def t(x,y,s,b=0,c=ink,h='left',z=11):
 a.text(x,y,str(s),ha=h,va='center',fontsize=z,color=c,weight='bold' if b else 'normal')
def mid(x,y,s,b=0,c=ink,z=11):t(x,y,s,b,c,'center',z)
def line(x,y,r,s=None,c=grid,w=1,d='-'):a.plot([x,r],[y,y if s==None else s],color=c,lw=w,ls=d,solid_capstyle='butt',zorder=1)
def box(x,y,w,h,c=pale):a.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',zorder=0))
def head(l,y,s):
 t(1,y,l,1,sea,z=16);t(6,y,s,1,z=14)
def done(i):
 for ext in ['pdf','svg','png']:fig.savefig(G/f'Figure_{i}.{ext}',dpi=480)
 plt.close(fig)
def src(n,rr):tab(P/f'F{n}.tsv',rr)
new(85)
rr=[r for r in rows(S/'phase03b2/datasets/provisional_accepted_set.tsv') if r['SDR_family'] in families]
assert len(rr)==393
head('A',3,'Strict / provisional loci by reference')
xx=[34,48,62,76,91]
for x,f in zip(xx,families+['Total']):mid(x,9,f,1)
out=[]
for j,(sp,label) in enumerate(zip(species+['All'],['Chinese Spring','Svevo','Zavitan','G1812','AL8/78','Morex','Lo7','All references'])):
 y=14+j*4.9
 if j==7:box(1,y-2.4,98,4.8,pale)
 elif j%2==0:box(1,y-2.4,98,4.8,'#f3f6f8')
 t(2,y,label,j==7)
 for x,f in zip(xx,families+['All']):
  g=[r for r in rr if sp in (r['species_id'],'All') and f in (r['SDR_family'],'All')]
  n=sum(r['strict_comparison']=='True' for r in g)
  out.append(dict(reference=sp,family=f,strict=n,provisional=len(g)))
  mid(x,y,f'{n} / {len(g)}',j==7 or not n,rust if not n else ink)
assert n==316
src('1A',out)
head('B',55,'Medians and example proteins  ·  strict loci')
for x,l in zip([21,32,67],['Exons','aa','Pfam hits by residue position']):mid(x,60,l,1,z=10)
features=read(B/'locus_features.tsv')
hits=read(B/'domain_hits.tsv')
out=[]
for j,f in enumerate(families):
 g=sorted([r for r in features if r['SDR_family']==f],key=lambda r:(int(r['evidence_protein_aa']),r['gene_id']))
 r=g[(len(g)-1)//2];y=65+j*4.5
 t(2,y,f,1)
 for x,k in [(21,'exon_count'),(32,'protein_aa')]:mid(x,y,'%g'%st.median(int(i['evidence_'+k]) for i in g))
 line(40,y,40+.096*int(r['evidence_protein_aa']),c=gray,w=2)
 dd=[v for v in hits if v['gene_id']==r['gene_id'] and 'evidence' in v['model_roles'] and v['ga']=='True']
 assert dd
 for i,v in enumerate(sorted(dd,key=lambda r:-int(r['end'])+int(r['start']))):
  dy=y+(i-(len(dd)-1)/2)*.8
  line(40+.096*(int(v['start'])-1),dy,40+.096*int(v['end']),c=[sea,rust,ink,gray][i%4],w=4)
  out.append(dict(v,median_exons=st.median(int(q['evidence_exon_count']) for q in g),median_aa=st.median(int(q['evidence_protein_aa']) for q in g)))
 t(98,y,r['evidence_protein_aa']+' aa',0,gray,'right',10)
src('1B',out)
for aa in (0,100,200,300,400,500):mid(40+.096*aa,82,aa,z=9,c=gray)
done(1)
new(95)
head('A',3,'SDR114C on group 2 chromosomes')
t(98,3,'Midpoint / chromosome length',0,gray,'right',10)
lens={(v['species_id'],v['group_id']):int(v['span_bp']) for v in rows(B/'chromosome_denominators.tsv') if v['group_type']=='chromosome'}
loc=[dict(v,length_bp=lens[v['sp'],v['chr']]) for v in rows(D/'Opportunity_Set.tsv') if v['strict']==families[0] and v['group']=='2']
assert len(loc)==78
src('2A',loc)
for j,(sp,ch) in enumerate(dict.fromkeys((v['sp'],v['chr']) for v in loc)):
 y=8+j*3.1;t(2,y,sp+'   '+ch,z=10);line(16,y,91,w=1.5)
 g=[v for v in loc if v['sp']==sp and v['chr']==ch]
 for v in g:
  x=16+75*(int(v['left'])+int(v['right']))/2/v['length_bp']
  line(x,y-1.15,x,y+1.15,sea,1.5)
 mid(96,y,len(g),1,z=10)
for p in [0,25,50,75,100]:mid(16+.75*p,43,str(p)+'%',c=gray,z=10)
head('B',48,'Observed / expected by chromosome group and partner status')
adj=read(D/'Multiple_Testing_Results.tsv')
stats=read(D/'Spatial_Null_Model_Results.tsv')
for r in stats:r['holm']=next(v['holm'] for v in adj if all(v[k]==r[k] for k in ('family','mode','stat')))
src('2B',stats)
for j,f in enumerate(families):
 y=57+j*4.5;t(2,y,f+'  ('+next(v['n'] for v in stats if v['family']==f)+')',1,z=10)
 for i,k in enumerate('1 2 3 4 5 6 7 partner'.split()):
  x=28+i*9.1+(2 if i==7 else 0)
  if not j:mid(x,52.8,k.title(),1,z=10)
  v=next(v for v in stats if v['family']==f and v['stat']==k)
  q=float(v['ratio']);sig=float(v['holm'])<.05
  box(x-4.4,y-2,8.8,4,sea if sig else (pale if q>=1 else '#f0f3f5'))
  mid(x,y,f'{q:.2f}'+('*' if sig else ''),sig,'white' if sig else ink,z=10)
head('C',77,'SDR114C  ·  110 placed loci')
t(98,77,'* Holm P < 0.05',0,sea,'right')
v=[r for r in stats if r['family']==families[0] and r['stat'] in ['2','partner']]
src('2C',v)
for x,h in zip([27,41,55,74,93],['Loci','Observed','Expected','Null 95%','Holm P']):mid(x,82,h,1,gray)
for j,r in enumerate(v):
 y=87+5*j;t(2,y,['Group 2','Local partner'][j],1)
 for x,h in zip([27,41,55,74,93],[r['num']+'/110','%.2f%%'%(100*float(r['obs'])),'%.2f%%'%(100*float(r['mean'])),'%.2f–%.2f%%'%(100*float(r['null025']),100*float(r['null975'])),r['holm']]):mid(x,y,h)
done(2)
new(93)
head('A',3,'SDR114C sensitivity to sampling and inclusion')
t(2,8,'Filled circle   observed      /      Open square   matched mean',c=gray)
rbs=read(D/'Robustness_Analysis.tsv')
src('3A',v+rbs)
for x,l in [(30,'Loci'),(51,'Group 2'),(83,'Local partner')]:mid(x,13,l,1)
for u in (38,70):
 for n in (0,40,80):
  x=u+n*.32;line(x,16,x,47);mid(x,49,f'{n}%',c=gray,z=10)
for j,(key,title) in enumerate(zip('main top_1_2_3 omit_A omit_B omit_D omit_H omit_R provisional'.split(),['Strict','Drop top three','Omit A','Omit B','Omit D','Omit H','Omit R','Provisional'])):
 y=18+3.9*j;t(2,y,title,j<2)
 for k,r in enumerate([r for r in v+rbs if r['scenario']==key]):
  if not k:mid(30,y,r['n'])
  xx,xe=[38+32*k+32*float(r[f]) for f in ['obs','mean']]
  line(xx,y,xe,c=gray,w=1.6);a.plot(xe,y,'s',ms=6,mfc='white',mec=gray);a.plot(xx,y,'o',ms=7,color=[sea,rust][k])
head('B',55,'Equal weight per block  ·  95% resampling intervals')
bl=[r for r in rows(D/'data/block_bootstrap.tsv') if r['stratum']=='ALL']
src('3B',bl)
fx=lambda x:37+60*x
for k in [0,.2,.4]:
 x=fx(k);line(x,59,x,86,gray if not k else grid,1.2,'--' if not k else '-');mid(x,88,int(k*100),z=10)
mid(48,91,'Excess (percentage points)',c=gray,z=10)
for j,r in enumerate(bl):
 y=61+4.5*j;c=[sea,rust][j%2]
 if j%2==0:t(2,y+2,['Local','Within lineage','Across lineages'][j//2]+'  ('+r['blocks']+')',1,z=10)
 mid(29,y,['G2','Near'][j%2],1,c,10)
 u,l,h=[float(r[k]) for k in ['delta','low','high']]
 line(fx(l),y,fx(h),c=c,w=2);a.plot(fx(u),y,['o','D'][j%2],ms=6,color=c)
 t(99,y,('%.2f  [%.2f, %.2f]'%(100*u,100*l,100*h)).replace('-','−'),0,c,'right',10)
done(3)
new(93)
head('A',3, 'Group 2 neighborhoods  ·  physical coordinates (Mb)')
t(2,8,'I  /  II   focal copies      |      triangles   other genes      |      bars   flank anchors',c=gray,z=10)
reg=read(D/'figures/F3_source.tsv')
src('4A',reg)
def track(g,y,title,rev=False):
 lo=min(int(r['left']) for r in g);hi=max(int(r['right']) for r in g)
 if rev:lo,hi=hi,lo
 t(1,y,title,1,z=10);line(23,y,96,w=1.5)
 for x,num in [(23,lo),(96,hi)]:mid(x,y+2.7,'%.3f'%(num/1e6),c=gray,z=10)
 for r in g:
  x=23+73*((int(r['left'])+int(r['right']))/2-lo)/(hi-lo)
  cat=r.get('category','candidate');focal=cat in ('I','II')
  if cat=='侧翼锚':line(x,y-1,x,y+1,gray,1.5);continue
  c=sea if cat in ['I','candidate'] else rust if cat=='II' else '#92a6b5'
  a.plot(x,y,'>' if (r['strand']=='+')!=rev else '<',color=c,ms=8 if focal else 5,zorder=4 if focal else 2)
  if focal:mid(x,y-2.3,cat,1,c,10)
for j,(k,l) in enumerate(zip('C01 C03 C02 C06'.split(),['Tu   2','Ta   2A','Sc   2R','Hv   2H   rev.'])):
 track([r for r in reg if r['cluster']==k],14+j*7.3,l,j==3)
head('B',43,'Tree splits  ·  strict tips and bootstrap support')
spl=read(L/'splits.tsv');src('4B',spl)
for j,r in enumerate(spl[:2]):
 y=49+j*4.5;t(2,y,r['copy'],1,[sea,rust][j]);t(8,y,r['strict_tips'].replace(',','   '),z=10)
for j,label in enumerate(['Protein','Nucleotide','Isoforms','Expanded']):
 x=26+j*20
 mid(x,59,label,1);mid(x,63,spl[j*2]['tree_n']+' tips',c=gray,z=10)
 for i in range(2):mid(x,67+4*i,spl[j*2+i]['support']+'%',1,[sea,rust][i])
t(2,67,'I',1,sea);t(2,71,'II',1,rust)
head('C',76,'Additional local candidates  ·  separate axes (Mb)')
ext=[r for r in rows(D/'data/holdout_members.tsv') if r['ref']=='Ta'];src('4C',ext)
for j,k in enumerate(['long','jag']):track([r for r in ext if r['material']==k],81+j*7,['Ae. longissima (3)','Jagger 2A (7)'][j])
done(4)
new(94)
head('A',3,'SDR368C models  ·  genomic distance from local origin')
t(2,8,'Upper   annotated CDS       /       Lower   candidate CDS',c=gray)
rr=read(C/'figures/F1_source.tsv');src('5A',rr)
dna={r['gene']:r['span'] for r in rows(C/'data/AL8_v6.tsv')}
for j,g in enumerate(dict.fromkeys(r['gene'] for r in rr)):
 y=15+j*7.5
 sel=[r for r in rr if r['gene']==g];t(2,y,g,1,z=10);t(2,y+2.8,sel[0]['chrom']+'   '+sel[0]['strand'].replace('-','−'),c=gray,z=10)
 for i,key in enumerate(['旧','候选']):
  v=[r for r in sel if r['track'].startswith(key)]
  dy=y-1+i*2.9;c=[gray,sea][i]
  t(32,dy,v[0]['track'].split()[1],1,c,'right',10)
  xx=lambda r,k:35+.016*(int(r[k])-int(r['origin'])+int(k=='end'))
  line(min(xx(r,'start') for r in v),dy,max(xx(r,'end') for r in v),c=c,w=1)
  for r in v:line(xx(r,'start'),dy,xx(r,'end'),c=c,w=8)
 t(80,y,'Exact v6 DNA' if g in dna else 'No second test',1,sea if g in dna else gray,z=10)
 if g in dna:t(81,y+2.6,dna[g]+' bp',c=sea,z=10)
mid(30,10.7,'aa',1,z=10)
for n in range(0,2600,500):mid(35+n*.016,59,str(n),z=10)
t(80,59,'bp',c=gray)
head('B',65,'Zavitan 2B  ·  local read support on the candidate CDS')
reads=[r for r in rows(U/'data/RNA_segments.tsv') if r['end']=='R1' and r['read'][1:] in ['DRR842311.15584','DRR842316.377286','DRR842318.127828','DRR842311.323373']]
src('5B',reads)
fx=lambda n:29+n*.085
box(29,71,83*.085,18,gold)
for k,label in [(0,'0'),(83,'83'),(358,'J1 358'),(518,'J2 518'),(600,'600')]:
 mid(fx(k),69,label,1,z=10);line(fx(k),71,fx(k),89,gray,1,'--')
for j,r in enumerate(sorted(reads,key=lambda r:int(r['left0']))):
 y=74+4*j;t(2,y,r['read'][1:],z=10);line(fx(int(r['left0'])),y,fx(int(r['right0'])),c=sea if j<3 else rust,w=6)
 if j==3:t(81,y,'2A rival (1 nt)',1,rust,z=10)
t(2,92,'[0, 83) nt   unsupported',1,rust,z=10);t(38,92,'J1   two starts',1,sea,z=10);t(66,92,'J2   origin unresolved',1,rust,z=10)
done(5)
new(76)
head('A',3,'SDR368C representation under four inclusion rules')
rr=read(C/'Family_Count_Sensitivity.tsv');src('6A',rr)
for i,k in enumerate(species+['Present','Loci / total']):mid(29+i*6.4+(3 if i==7 else 9 if i==8 else 0),10,k,1,z=10)
for j,r in enumerate(rr):
 y=16+j*6+(6 if j>=2 else 0)
 if j==2:t(2,28,'Hypothetical additions to the strict set',1,rust)
 box(1,y-2.6,98,5.2,pale if j<2 else gold)
 t(2,y,['Strict','Provisional','Two with DNA','All six'][j],1)
 for i,k in enumerate(species):mid(29+i*6.4,y,r[k],r[k]=='0',rust if r[k]=='0' else ink)
 mid(76.8,y,r['occupied']+'/7',1);mid(89.2,y,r['SDR368C']+' / '+r['four_families'],1)
head('B',46,'SDR117E  ·  Zavitan 4A coordinates')
co=read(A/'literature/coordinates.tsv')[:3]
row=next(v for v in (A/'audits/Zavitan_GFF.tsv').read_text(encoding='utf-8-sig').splitlines() if 'gene:TRIDC4AG058480;' in v and v.split('\t')[1]=='gene').split('\t')
co.append(dict(source='release63',assembly=co[0]['assembly'],object='TRIDC4AG058480',type='gene',start=row[2],end=row[3],interpretation='gene span'))
src('6B',co)
xx=lambda v:6+(int(v['start'])/1e6-640)*8
l,r,p,g=map(xx,co)
line(6,56,96,c=gray,w=2);box(l,53,r-l,6,gold)
for x in (l,r,p):line(x,53,x,59,sea if x==p else rust,1.8)
t(3,51,'Breakpoint bracket',1,rust);t(98,51,'Published block 7  ·  .5',1,sea,'right')
for k in range(640,652,2):mid(6+(k-640)*8,61,k,z=10)
t(97,61,'Mb',h='right',z=10)
t(2,67,'Flanking transcript starts',1,z=10);t(2,72,'640,594,166 and 640,877,889 bp',z=10)
t(51,67,'TRIDC4AG058480   gene / .5 transcript',1,z=10);t(51,72,'650,758,562 / 650,758,886 bp',z=10)
done(6)
