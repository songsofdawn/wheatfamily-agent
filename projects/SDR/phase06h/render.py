from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *

from PIL import Image,ImageDraw
from pypdf import PdfReader
import tempfile,unicodedata
Q=H/'qa';Q.mkdir(exist_ok=True)
def sheet(files,name,n,w,h):
 out=Image.new('RGB',((w+8)*n,(h+22)*((len(files)+n-1)//n)),'#dce3e6')
 dr=ImageDraw.Draw(out)
 for j,p in enumerate(files):
  im=Image.open(p).convert('RGB');im.thumbnail((w,h),Image.Resampling.LANCZOS)
  x=j%n*(w+8)+4;y=j//n*(h+22)+3
  out.paste(im,(x,y));dr.text((x,y+h+1),p.stem,fill='black')
 out.save(Q/(name+'.png'))
sheet([G/'qa'/f'S{i}.png' for i in range(1,11)],'tables',2,550,158)
pages=[];fonts=set()
with tempfile.TemporaryDirectory() as tmp:
 for name,files,n,w,h in [('fig',sorted((K/'Figures').glob('*.pdf')),2,730,650),('paper',[K/'Manuscript_Submission.pdf'],4,305,436),('sup',[K/'Supplementary_Figures.pdf'],3,420,520),('letters',[K/(v+'.pdf') for v in ['Cover_Letter','Title_Page','Highlights']],3,415,587)]:
  allpages=[]
  for path in files:
   pref=Path(tmp)/path.stem
   subprocess.run(['pdftoppm','-png','-scale-to','1350',str(path),str(pref)],check=True)
   pdf=PdfReader(path)
   for i,page in enumerate(pdf.pages,1):
    f=next(p for p in pref.parent.glob(pref.name+'-*.png') if int(p.stem.split('-')[-1])==i)
    allpages.append(f)
    for k,v in page['/Resources'].get('/Font',{}).get_object().items() if page['/Resources'].get('/Font') else []:
     v=v.get_object()
     obj=v['/DescendantFonts'][0].get_object() if '/DescendantFonts' in v else v
     desc=obj.get('/FontDescriptor');em=bool('/CharProcs' in v or desc and any('/FontFile'+k in desc.get_object() for k in ('','2','3')))
     fonts.add((path.name,str(v.get('/BaseFont')),em))
    t=page.extract_text()
    pages.append([path.name,i,round(float(page.mediabox.width)*25.4/72,2),round(float(page.mediabox.height)*25.4/72,2),len(t),t[:55].replace('\n',' '),t[-55:].replace('\n',' ')])
  for j in range(0,len(allpages),n*3):sheet(allpages[j:j+n*3],name+str(j//(n*3)+1),n,w,h)
tab(Q/'pages.tsv',pages,'file page mm_w mm_h chars first last')
tab(Q/'fonts.tsv',sorted(fonts),'file font embedded')
print(Counter(v[0] for v in pages),[v for v in fonts if not v[2]][:10])
