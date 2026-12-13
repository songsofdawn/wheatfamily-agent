from base import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import font_manager
import numpy as np
font=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name()
mpl.rcParams.update({'font.family':font,'font.size':10,'pdf.fonttype':42,'svg.hashsalt':'06C','axes.unicode_minus':False})
navy='#19354B';teal='#087E76';gold='#BC6918';gray='#566C7E';pale='#EBF0F4';blue='#3667A2';rust='#9A4156'
dir=P/'figures'
def begin(n,title,sub,h=6):
 global fig
 fig=plt.figure(figsize=(12,h))
 fig.text(.045,1-.43/h,'0'+str(n)+'    '+title,color=navy,size=18,weight='bold')
 fig.text(.045,1-.78/h,sub,color=gray,size=10)
def finish(n,foot,data):
 fig.text(.045,.24/fig.get_figheight(),foot,color=gray,size=9)
 for ext in ['pdf','svg','png']:fig.savefig(dir/f'F{n}.{ext}',dpi=180,facecolor='white')
 save(f'figures/F{n}_source.tsv',data);plt.close(fig)
def index(path):return {r['gene']:r for r in rows(P/(path+'.tsv'))}
o=index('Independent_ORF_Validation');a=index('Assembly_Crosswalk');u=index('data/transcript_summary');m=index('data/mappability')
nt={r['new']:r for r in rows(P/'data/nt_models.tsv')}
begin(1,'六个 SDR368C 位点的编码区边界','每格按各自组装的最左 CDS 坐标对齐，轴为相对碱基数。行内标记给出实际左端。颜色区分旧注释、候选和跨版证据。',9)
data=[]
for i,k in enumerate(main):
 t=pilot[k];c=ast.literal_eval(o[k]['coords']);old=ast.literal_eval(t['CDS_coords']);new=ast.literal_eval(a[k]['new_coords'] if i>=4 else nt[a[k]['same_structure']]['coords'])
 low=min(y[0] for y in c+old);width=max(y[1] for y in c+old)-low+1
 ax=fig.add_axes([.055+i%2*.49,.68-(i//2)*.285,.405,.195]);ax.set_xlim(-width*.33,width*1.03);ax.set_ylim(-.12,3.05)
 ax.set_title(k+'    '+t['chrom']+'   '+('负链' if t['strand']=='-' else '正链'),loc='left',size=12,color=navy)
 for j,(label,co,col) in enumerate([('旧 '+t['aa']+' aa',old,gray),('候选 '+o[k]['aa']+' aa',c,gold),('v6 DNA' if i>=4 else 'NT GTF',new,teal if i>=4 else blue)]):
  y=2.54-j;z=low if j<2 else min(v[0] for v in new)
  ax.text(-.32*width,y,label,va='center',size=9,color=col);ax.text(-.32*width,y-.26,str(min(v[0] for v in co)),size=8,color=gray)
  ax.plot([min(v[0] for v in co)-z,max(v[1] for v in co)-z+1],[y,y],color=col,lw=1)
  for b,e,ph in co:
   ax.add_patch(Rectangle((b-z,y-.14),e-b+1,.28,color=col))
   data.append(dict(gene=k,chrom=t['chrom'],strand=t['strand'],track=label,start=b,end=e,phase=ph,origin=z,source=t['assembly'] if j<2 else a[k]['source']))
 ax.set_xticks([q for q in ax.get_xticks() if 0<=q<=width]);ax.set_yticks([]);ax.spines[:].set_visible(False);ax.tick_params(axis='x',labelsize=8,colors=gray,length=2);ax.set_axisbelow(True);ax.grid(axis='x',color=pale)
finish(1,'同一格旧版两行共用原点，新版另设原点。蓝色仅是 GTF 坐标对应。绿色为 v6 DNA 同序区间，剪接由候选投射。矩形含终止密码子。',data)
def table(tab,labels,widths,bottom,top):
 ax=fig.add_axes([.045,bottom,.91,top-bottom]);ax.axis('off')
 n=len(tab);ax.set_ylim(n+.5,-1.4);ax.set_xlim(0,sum(widths))
 for i,(row,colors) in enumerate([(labels,[navy]*len(labels))]+tab):
  for j,(s,col) in enumerate(zip(row,colors)):
   l=sum(widths[:j]);ww=widths[j]
   ax.add_patch(Rectangle((l,i-1-.47),ww-.035,.94,facecolor=col if not i else col+'15',lw=0))
   ax.text(l+ww/2,i-1,str(s),ha='center',va='center',color='white' if not i else col,size=9.5)
begin(2,'独立 DNA 支持与转录证据分开判读','读段按同一测序编号合并双端。新增区相对旧证据 CDS 计算。连接栏列出两个连接各自的不同读段起点数。',5.4)
data=[];tab=[]
for i,k in enumerate(main):
 t=u[k];joins=' / '.join(str(len(ast.literal_eval(t[j]))) for j in ['junction1_starts','junction2_starts']) if t['junction1_starts']!='NA' else '单段'
 tab.append(([k,'同序' if i>=4 else '未核','%s/%s'%(m[k]['unique'],m[k]['words']),t['spot_ids'],t['added_nt_covered'] if i<2 else '无新增',joins,'未定','通过'],[navy,teal if i>=4 else gray,blue,navy,gold if i==1 else gray,gold if i==1 else gray,gray,blue]))
 data.append(dict(**t,L2=a[k]['L2'],unique=m[k]['unique'],words=m[k]['words'],L4=o[k]['complete'] and index('Evidence_Grade_Matrix')[k]['L4']))
table(tab,['位点','L2 DNA','特异 41-mer','编号数','新增覆盖 bp','连接起点','L3','L4'],[2.4,1.25,1.55,1,1.55,1.2,.9,.9],.13,.79)
finish(2,'特异性相对同材料官方 cDNA 和候选。2B 连接均见于旧模型，第二连接依赖长匹配。L4 为规则重放，所有候选均缺少直接功能证据。',data)
begin(3,'38 个异常位点的分层复核','按 06A 标签和家族排列。候选栏的“初测”表示扩展组新预测。空白项用横线标出，未检验的证据不计作阴性。',13.3)
cl=index('Annotation_Recovery_Classification');gr=index('Evidence_Grade_Matrix')
data=[];tab=[]
for k,x in sorted(cl.items(),key=lambda item:(item[1]['prior'],item[1]['family'],item[0])):
 z=gr[k];tested=k in o;initial={'UNRESOLVED':'未解析','ASSEMBLY_UNCERTAIN':'组装未定','ANNOTATION_INCOMPLETE':'初判不完整'}[x['prior']]
 tab.append(([k,x['family'],initial,'复现' if k in main else '初测' if tested else '—','支持' if z['L2']=='SUPPORTED' else '未定','局部' if z['specific_spots'] not in ['0','NA'] else '未定' if k in main else '—','通过' if tested else '—'],[navy,blue,rust if x['prior'].startswith('AS') else gold if initial.startswith('初') else gray,gold if tested else gray,teal if z['L2']=='SUPPORTED' else gray,gold if z['specific_spots'] not in ['0','NA'] else gray,blue if tested else gray]))
 data.append({**x,**z})
table(tab,['位点','家族','06A 初判','候选 ORF','L2 DNA','RNA','L4'],[2.4,1.5,1.9,1.3,1.3,1.2,1.2],.042,.923)
finish(3,'RNA 局部命中均未达完整结构要求。38 座均有 L0，未取得 L5。定向选中的 9 座不能用于估计总体恢复率。',data)
sc=rows(P/'Family_Count_Sensitivity.tsv')
begin(4,'SDR368C 计数对纳入条件的敏感性','条内按来源分解。前三行以严格集为起点，第四行为不同分母的冻结暂定集。右侧标出该族座数及有成员的材料数。',5.3)
ax=fig.add_axes([.23,.17,.7,.61]);ax.set_xlim(0,32);ax.set_ylim(-.5,3.9);ax.axis('off')
for y,j,label in [(3,0,'冻结严格集'),(2,2,'限独立组装支持'),(1,3,'六座全恢复上界'),(0,1,'冻结核心暂定集')]:
 x=sc[j];ax.text(-.55,y,label,ha='right',va='center',color=navy)
 b=0
 for v,col in [(int(x['SDR368C'])-int(x['Tdic'])-int(x['Aet']),navy),(int(x['Aet']),teal),(int(x['Tdic']),gold)]:
  if v:ax.barh(y,v,left=b,height=.5,color=col);ax.text(b+v/2,y,str(v),va='center',ha='center',color='white')
  b+=v
 ax.text(b+.45,y,f"{b} 座   {x['occupied']}/7",color=navy,va='center')
ax.axhline(.5,color='#B4C2CC',ls='--')
for i,(txt,col) in enumerate([('其余五种材料',navy),('AL8/78',teal),('Zavitan',gold)]):ax.text(i*7,3.68,'■  '+txt,color=col)
finish(4,'两个反事实情景的四家族总数分别为 318 和 322。严格 316 座与暂定 393 座均原样保留。',sc)
begin(5,'SDR460A 的架构门槛与其他排除条件','122 个暂定座中有 121 个通过 B32。左图按排除条件数互斥计数，右图比较三种架构门槛。',5.5)
aud=rows(P/'SDR460A_Architecture_Audit.tsv');n=collections.Counter(int(x['n']) for x in aud)
for left,title,labs,vals,cols in [(.18,'原始排除构成',['仅架构','另有一项','另有两项'],[n[i] for i in (1,2,3)],[navy,gray,gray]),(.68,'规则下通过的座数',['A  冻结','B  家族特异','C  去除门槛'],[sum(x[i]=='True' for x in aud) for i in 'ABC'],[navy,blue,gold])]:
 ax=fig.add_axes([left,.24,.27,.48]);ax.set_title(title,loc='left',color=navy,pad=13)
 ax.set_xlim(0,126);ax.set_ylim(-.55,2.55);ax.spines[:].set_visible(False);ax.set_yticks([2,1,0],labs);ax.set_xticks([0,30,60,90,120]);ax.tick_params(length=0,pad=8,colors=gray);ax.grid(axis='x',color=pale);ax.set_axisbelow(True)
 for y,v,col in zip([2,1,0],vals,cols):
  ax.barh(y,v,height=.44,color=col);ax.text(v+2,y,str(v),va='center',color=navy)
finish(5,'B 要求 B32 与 PF05368 同时通过，后者模型覆盖至少 60%。B、C 保留其他条件。通过数不能衡量准确率。',aud)


