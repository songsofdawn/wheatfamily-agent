from pathlib import Path
from PIL import Image,ImageDraw
import pypdfium2 as pdf
L=Path(__file__).resolve().parents[1];A=L.parent/'layout';Q=L/'checks';Q.mkdir(exist_ok=True)
def panel(records,w,h,n,name):
 out=Image.new('RGB',(n*w,((len(records)+n-1)//n)*h),'#d4dce3')
 for j,(file,page)in enumerate(records):
  d=pdf.PdfDocument(file);p=d[page];x,y=p.get_size();im=p.render(scale=min((w-5)/x,(h-5)/y)).to_pil()
  out.paste(im,(j%n*w,j//n*h))
 out.save(Q/(name+'.jpg'),quality=93)
m=A/'manuscript/manuscript_review.pdf'
d=pdf.PdfDocument(m);assert len(d)==16
for i in range(2):panel([(m,j)for j in range(i*8,i*8+8)],350,496,4,'pages'+str(i+1))
figs='1 2 3 4 5 S1 S2A S2B S2C S2D S3 S4 S5 S6 S7 S8 S9 S10'.split()
paths=[(A/'figures'/('supplementary' if f.startswith('S')else 'main')/('Figure_'+f+'.pdf'),0)for f in figs]
for i in range(3):panel(paths[i*6:i*6+6],446,590,3,'figs'+str(i+1))
panel([paths[3]],900,940,1,'focus')
print([(i+1,len(p.get_textpage().get_text_range()))for i,p in enumerate(d)])
