from base import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,numpy as np
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from Bio import Phylo
mpl.rcParams.update({'font.family':font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name(),'axes.unicode_minus':False,'svg.hashsalt':'06D','pdf.fonttype':42,'font.size':10})
navy='#17344D';green='#007568';blue='#2C67A0';rust='#B15325';gray='#546978';pale='#E6EDF1';purple='#7A467C'
def read(n):return rows(P/(n+'.tsv'))
def start(i,title,sub,h=6):
 global fig,num
 num=i;fig=plt.figure(figsize=(12,h));fig.text(.04,1-.43/h,f'0{i}   '+title,color=navy,fontsize=18,weight='bold');fig.text(.04,1-.76/h,sub,color=gray)
def finish(data,caption):
 fig.text(.04,.21/fig.get_figheight(),caption,color=gray,fontsize=9)
 for ext in ['pdf','svg','png']:fig.savefig(P/f'figures/F{num}.{ext}',dpi=180)
 plt.close(fig);save(f'figures/F{num}_source.tsv',data)
def grid(ax):
 ax.spines[:].set_visible(False);ax.set_axisbelow(True);ax.tick_params(length=0,color=gray,pad=6);ax.grid(color=pale,axis='x')
mt={(x['family'],x['mode'],x['stat']):float(x['holm']) for x in read('Multiple_Testing_Results')}
main=read('Spatial_Null_Model_Results')
start(1,'四个家族的染色体群分布与条件零模型','每格上行显示观察座数和比例，下行为匹配零均值。色深表示观察与期望之差。星号表示 32 项 Holm 校正后 P < 0.05。')
ax=fig.add_axes([.14,.18,.82,.6]);ax.axis('off');ax.set_xlim(0,8);ax.set_ylim(4,-.45)
for j,txt in enumerate(['第 '+str(k)+' 群' for k in range(1,8)]+['局部伙伴']):ax.text(j+.5,-.23,txt,ha='center',color=navy)
for r in main:
 i=families.index(r['family']);a=r['mode'];j=int(r['stat'])-1 if a=='A' else 7
 h=mt[r['family'],a,r['stat']];r['holm']=h
 val=float(r['delta']);col=green if val>0 else rust
 ax.add_patch(Rectangle((j+.01,i+.02),.98,.96,color=col,alpha=.06+min(abs(val)*1.5,.83),lw=0))
 fg='white' if abs(val)>.33 else navy
 ax.text(j+.5,i+.39,"%s · %.1f%%"%(r['num'],100*float(r['obs']))+('*' if h<.05 else ''),color=fg,ha='center',fontsize=9.5)
 ax.text(j+.5,i+.72,"%.1f%%"%(100*float(r['mean'])),color=fg,ha='center',fontsize=9)
 if j==0:ax.text(-.1,i+.56,r['family']+'\n'+r['n']+' 座',ha='right',color=navy,va='center',clip_on=False)
ax.axvline(7,color=navy,lw=1)
finish(main,'绿色为高于期望，棕色为低于期望。前七列在材料与亚基因组内置换，末列另固定各染色体计数。正式检验均为单侧富集。')
rob=read('Robustness_Analysis')
scenario=['main','top_1_2_3','rank_5','rank_20','internal','all_coding','provisional','06C_exploratory']+['omit_'+c for c in 'ABDHR']
labs=['严格主分析','去前三簇','秩差 ≤ 5','秩差 ≤ 20','去末端各 10%','全编码机会','核心暂定','加入探索座']+['去 '+c+' 谱系' for c in 'ABDHR']
start(2,'SDR114C 的空间效应与敏感性','实心点为观察比例，空心点为零均值，横线连接二者。底部另列以不同关联块等权计算的效应及块重采样区间。',8.5)
src=[]
for j,mode in enumerate('AB'):
 ax=fig.add_axes([.175+j*.42,.382,.35,.434]);grid(ax);ax.set_title(['A    第 2 群比例','B    有局部伙伴的座比例'][j],loc='left',color=navy,pad=14)
 for i,s in enumerate(scenario):
  r=next(t for t in main+rob if t['scenario']==s and t['family']==families[0] and t['mode']==mode and t['stat'] in ['2','partner'])
  a,b=float(r['mean'])*100,float(r['obs'])*100;col=green if i<2 else blue
  ax.plot([a,b],[i,i],color=col,lw=1.5);ax.scatter([a,b],[i,i],facecolor=['white',col],edgecolor=col,s=29,zorder=3)
  ax.text(b+3,i,r['num']+'/'+r['n'],va='center',fontsize=8.5,color=navy)
  src.append(dict(model=mode,scenario=s,n=r['n'],obs=b/100,expected=a/100,delta=(b-a)/100,low='NA',high='NA'))
 ax.set_yticks(range(len(labs)),labs if j==0 else ['']*len(labs));ax.invert_yaxis();ax.set_xlim(0,102);ax.set_xticks([0,25,50,75,100],['0','25','50','75','100%'])
 ax=fig.add_axes([.175+j*.42,.108,.35,.15]);grid(ax);ax.axvline(0,color=gray,ls='--')
 for i,r in enumerate([t for t in read('data/block_bootstrap') if t['stratum']=='ALL' and t['mode']==mode]):
  v,l,h=[float(r[k])*100 for k in ['delta','low','high']]
  ax.plot([l,h],[i,i],color=purple,lw=2);ax.scatter(v,i,color=purple,s=30,zorder=4)
  src.append(dict(model=mode,scenario=r['mapping'],n=r['blocks'],obs=r['observed'],expected=r['expected'],delta=r['delta'],low=r['low'],high=r['high']))
 ax.set_xlim(-10,55);ax.set_ylim(2.5,-.5);ax.set_yticks(range(3),['本地 72 块','谱系内 43 块','宽合并 14 块'] if j==0 else ['']*3);ax.set_title('块等权比例差（百分点）',loc='left',fontsize=10,color=purple)
finish(src,'下图为 2000 次整块重采样的 95% 百分位区间。宽合并允许多对多祖源链接，属于敏感性边界。')
order={x['gene']:x['copy'] for x in read('data/copy_order')};loc=read('Cluster_Locus_Registry')
sy=[x for x in read('Cluster_Microsynteny') if x['accepted']=='True']
anchor=set()
reps=['C01','C03','C02','C06'];tracks=[];src=[]
for x in sy:
 if x['cluster_a'] in reps and x['cluster_b']=='C01':
  for field in ['outer_L','outer_R']:
   for pair in x[field].split(';'):anchor.update(pair.split('='))
start(3,'四处第 2 群邻域中的拷贝顺序','主轴标记为真实基因组坐标（Mb）。每行按本地范围缩放，大麦反向显示。实线连接跨谱系分裂支持的两个拷贝组。',7)
ax=fig.add_axes([.18,.155,.755,.67]);ax.axis('off');ax.set_xlim(-.02,1.02);ax.set_ylim(3.58,-.52)
for j,c in enumerate(reps):
 m=[v for v in loc if v['cluster']==c];sp=m[0]['sp'];ch=m[0]['chr'];sign=-1 if sp=='Hv' else 1
 s=[x for x in rows(C/(sp+'.tsv')) if x['chr']==ch]
 ranks=[int(x['rank']) for x in m];a=min(ranks);b=max(ranks)
 s=[x for x in s if a-6<=int(x['rank'])<=b+6]
 left,right=min(int(x['left']) for x in s),max(int(x['right']) for x in s)
 def project(x):return (x-left)/(right-left) if sign==1 else (right-x)/(right-left)
 ax.plot([0,1],[j,j],color=gray,lw=.9);ax.text(-.05,j,sp+'   '+ch+('  ←' if sign==-1 else '  →')+'\n'+c,ha='right',va='center',color=navy)
 group={}
 for r in s:
  g=r['gene'];x=project((int(r['left'])+int(r['right']))/2);d=sign*(1 if r['strand']=='+' else -1)
  t=order.get(g,'其他严格' if r['strict']==families[0] else '暂定' if r['provisional']==families[0] else '侧翼锚' if g in anchor else '其他')
  col={'I':green,'II':rust,'其他严格':blue,'暂定':purple,'侧翼锚':gray,'其他':'#B8C5CD'}[t]
  if t in ['I','II']:group[t]=x
  ax.scatter(x,j,marker='>' if d==1 else '<',s=110 if t in ['I','II'] else 52 if t!='其他' else 14,color=col,zorder=4,edgecolor='white',lw=.5)
  src.append(dict(cluster=c,gene=g,chr=ch,left=r['left'],right=r['right'],strand=r['strand'],rank=r['rank'],category=t,reverse=sign==-1))
 for x in np.linspace(left,right,4):ax.text(project(x),j+.23,'%.3f'%(x/1e6),color=gray,ha='center',fontsize=8)
 tracks.append(group)
for j in range(3):
 for t,col in [('I',green),('II',rust)]:ax.plot([tracks[j][t],tracks[j+1][t]],[j,j+1],lw=1.5,color=col,alpha=.62,zorder=0)
for i,(s,col) in enumerate([('拷贝组 I',green),('拷贝组 II',rust),('其他严格座',blue),('暂定座',purple),('非家族侧翼锚',gray)]):fig.text(.14+i*.168,.095,'◆ '+s,color=col)
finish(src,'三角方向表示链，符号宽度不按基因长度绘制。窗口含簇两侧各六个编码秩。连线表示分组相容性，不等价于逐拷贝正交。')
start(4,'第 2 群基因树与基因簇位置','78 个冻结证据蛋白，JTT+G4。以大麦 T009 为一种定根情景，折叠 UFBoot 低于 95 的分支。右侧为按基因组方向校正的簇内秩。',15)
tree=Phylo.read(P/'trees/main_T009_collapsed.nwk','newick')
tree.ladderize();tips={r['tip']:r for r in read('trees/tips') if r['focal']=='True'};genes={r['gene']:r for r in loc}
ax=fig.add_axes([.05,.05,.91,.868]);ax.axis('off');ax.set_ylim(78,-2);ax.set_xlim(-.2,27)
Y={v:i for i,v in enumerate(tree.get_terminals())};X=tree.depths(unit_branch_lengths=True);factor=10/max(X.values());src=[]
for n in tree.get_nonterminals(order='postorder'):
 y=[Y[v] for v in n.clades];Y[n]=(min(y)+max(y))/2;ax.plot([X[n]*factor]*2,[min(y),max(y)],color=gray,lw=.68)
 for v in n.clades:ax.plot([X[n]*factor,X[v]*factor],[Y[v]]*2,color=gray,lw=.68)
for n in tree.get_terminals():
 x=tips[n.name];g=x['gene'];a=genes.get(g);c=order.get(g,'-');col=green if c=='I' else rust if c=='II' else navy
 y=Y[n];ax.plot([X[n]*factor,10.35],[y,y],ls=':',lw=.45,color=gray)
 ax.text(10.45,y,n.name+'   '+g,fontsize=7.6,va='center',color=col);ax.text(18.45,y,x['chrom'],fontsize=7.5,va='center',color=gray)
 if a:
  ax.text(19.6,y,a['cluster'],fontsize=7.6,va='center',color=col)
  inv=a['sp']=='Hv';ranks=sorted([int(v['rank']) for v in loc if v['cluster']==a['cluster']],reverse=inv)
  for i in ranks:ax.scatter(21.6+abs(i-ranks[0])*.48,y,s=24 if int(a['rank'])==i else 11,marker='s',color=col if int(a['rank'])==i else '#CED9E0')
 src.append(dict(tip=n.name,gene=g,chrom=x['chrom'],copy=c,cluster=a['cluster'] if a else '-',rank=a['rank'] if a else '-',row=y))
for x,s in [(0,'分支拓扑'),(10.45,'树叶与原始 ID'),(18.45,'染色体'),(19.6,'       簇'),(21.5,'簇内基因秩')]:ax.text(x,-1.42,s,fontsize=9,color=blue)
finish(src,'绿色和棕色分别为组 I、II。深方块为当前座，浅方块为同簇其他严格座。树枝按拓扑深度绘制，不显示时间。')
start(5,'额外材料验证与竞争解释','上表列独立材料的局部结构证据。下表按不同机制列出支持证据和仍未解决的限制。',7.4)
ax=fig.add_axes([.04,.10,.92,.74]);ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(10,-.25);src=[]
def line(i,terms,widths,col):
 l=0
 for t,w in zip(terms,widths):
  ax.add_patch(Rectangle((l,i),w-.003,.89,facecolor=col,lw=0));ax.text(l+.009,i+.445,t,va='center',fontsize=9.5,color='white' if col==navy else navy);l+=w
widths=[.24,.14,.14,.14,.34]
line(0,['额外材料','比较对象','B10 座','左 / 右锚','证据范围'],widths,navy)
for i,r in enumerate(read('Independent_Material_Validation')):
 terms=['Jagger 2A' if r['material']=='jag' else 'Ae. longissima 2',r['reference'],r['distinct'],r['left_anchors']+' / '+r['right_anchors'],'DNA 重拼 7 条' if r['material']=='jag' else '注释局部复现，非全群检验']
 line(i+1,terms,widths,'#DDF1EB');src.append(dict(zip('abcde',terms)))
widths=[.24,.385,.375];line(5,['竞争解释','观察','限制'],widths,navy)
for i,terms in enumerate([['H1  祖先保留','两个跨谱系分支，同向化后顺序吻合','不确定祖先总数及事件年代'],['H2  谱系扩张','材料间拷贝数和相邻结构不同','缺乏独立新接头及一致嵌套证据'],['H3  共享祖源','宽合并后仅余 14 个关联块','区间跨零，区块映射仍有竞争'],['H4  可检测性','质量匹配后仍聚集，暂定座影响计数','可调用分级无法消除全部注释差异'],['H5  转换或丢失','部分窗口近邻改变，组 II 缺 D 严格座','短窗及缺模型不能判定机制']]):
 line(i+6,terms,widths,pale if i%2==0 else '#F5F7FA');src.append(dict(zip('abcde',terms+['',''])))
ax.set_ylim(11,-.1)
finish(src,'长穗山羊草的三个比较使用同一区间，仅计一个材料。锚计数为双向最佳及覆盖过滤后的局部候选。')


