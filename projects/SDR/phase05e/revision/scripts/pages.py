from pathlib import Path
import subprocess as sp
from PIL import Image,ImageDraw,ImageOps
from pypdf import PdfReader
U=Path(__file__).resolve().parents[1];Q=U/'qa';P=U/'manuscript/manuscript_revised.pdf'
def show(z,n,w,h,f):
 out=Image.new('RGB',(n*w,((len(z)+n-1)//n)*h),'#ccd8de')
 for j,(label,file)in enumerate(z):
  im=Image.open(file).convert('RGB');im.thumbnail((w-6,h-24))
  x=j%n*w;y=j//n*h;out.paste(im,(x+(w-im.width)//2,y+20));ImageDraw.Draw(out).text((x+5,y+2),label,fill='#102d43')
 out.save(Q/(f+'.jpg'),quality=92)
sp.run(['pdftoppm','-r','87','-png',str(P),str(Q/'page')],check=True)
z=[]
for i,p in enumerate(PdfReader(P).pages,1):
 f=Q/f'page-{i:02}.png';s=p.extract_text().strip()
 print(i,len(s),s[68:98].replace('\n',' '),s[-44:].replace('\n',' '))
 assert f.exists()and len(s)>130
 z.append((str(i),f))
for j in range(0,len(z),6):show(z[j:j+6],3,393,567,'pages_'+str(j//6+1))
show(z,4,450,655,'pages_overview')
files=[('Figure '+k,Q/(k+'.jpg'))for k in '3 4 S2A S2B S2C S2D S4 S6 S8 S9 S10'.split()]
show(files,3,610,805,'figures_overview')
for i in range(0,len(files),4):show(files[i:i+4],2,567,663,'figures_'+str(i//4+1))
t=Image.open(Q/'S2B.jpg');t.crop((0,int(10.15/28.865*t.height),t.width,int(12.13/28.865*t.height))).save(Q/'tree_detail.jpg',quality=98)

gray=Image.new('L',(1240,1040),255)
for j,k in enumerate(['1','2','3','S7']):
 path=U/'figures'/('main' if j<3 else 'supplementary')/('Figure_'+k+'.png')
 im=Image.open(path).convert('L');im.thumbnail((610,500));gray.paste(im,((j%2)*620,(j//2)*520))
gray.save(Q/'gray.jpg',quality=93)
