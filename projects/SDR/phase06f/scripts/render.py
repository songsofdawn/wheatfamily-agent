from common import *
from PIL import Image,ImageDraw
from pypdf import PdfReader
import tempfile
def sheet(files,name,n,w,h):
 out=Image.new('RGB',((w+8)*n,(h+22)*((len(files)+n-1)//n)),'#dce3e6')
 dr=ImageDraw.Draw(out)
 for j,p in enumerate(files):
  im=Image.open(p).convert('RGB');im.thumbnail((w,h),Image.Resampling.LANCZOS)
  x=j%n*(w+8)+4;y=j//n*(h+22)+3
  out.paste(im,(x,y));dr.text((x,y+h+1),p.stem,fill='black')
 out.save(Q/(name+'.png'))
thumbs=[]
for i in range(1,7):
 p=G/f'Figure_{i}.png'
 for k,d in [('single',89),('double',178)]:
  im=Image.open(p);assert im.info['dpi'][0]>300
  w=int(d/25.4*170);im.thumbnail((w,w),Image.Resampling.LANCZOS)
  im.save(Q/f'{k}_{i}.png')
  if k=='single':thumbs.append(Q/f'{k}_{i}.png')
sheet(thumbs,'main',2,600,585)
sheet([Q/f'S{i}.png' for i in range(1,11)],'tables',2,490,142)
res=[];fonts=set()
for name,path in [('paper',M/'manuscript.pdf'),('supp',F/'figures/supplementary/Figures.pdf')]:
 folder=Q/name;folder.mkdir(exist_ok=True)
 pdf=PdfReader(path)
 with tempfile.TemporaryDirectory() as tmp:
  subprocess.run(['pdftoppm','-png','-scale-to','1500',str(path),str(Path(tmp)/'p')],check=True)
  ff=[]
  for i,page in enumerate(pdf.pages,1):
   p=folder/f'{name}_{i:02}.png';shutil.copyfile(next(p for p in Path(tmp).glob('p-*.png') if int(p.stem[2:])==i),p);ff.append(p)
   for k,v in page['/Resources'].get('/Font',{}).get_object().items() if page['/Resources'].get('/Font') else []:
    v=v.get_object()
    obj=v['/DescendantFonts'][0].get_object() if '/DescendantFonts' in v else v
    desc=obj.get('/FontDescriptor');em=bool('/CharProcs' in v or desc and any('/FontFile'+k in desc.get_object() for k in ('','2','3')))
    fonts.add((name,str(v.get('/BaseFont')),em))
   t=page.extract_text()
   res.append([name,i,len(t),t[45:100].replace('\n',' '),t[-95:].replace('\n',' ')])
   if name=='paper':save(folder/f'page_{i:02}.txt',t)
  sheet(ff,name+'_overview',4,315,408)
  for j in range(0,len(ff),9):sheet(ff[j:j+9],name+str(j//9+1),3,340,435)
tab(Q/'pages.tsv',res,'file page characters first last')
tab(Q/'fonts.tsv',sorted(fonts),'file font embedded')
print([v for v in fonts if not v[2]][:10])
