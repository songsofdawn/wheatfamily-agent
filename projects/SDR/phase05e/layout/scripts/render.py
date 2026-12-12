from pathlib import Path
from PIL import Image,ImageDraw
import pypdfium2 as pdf
L=Path(__file__).resolve().parents[1];Q=L/'qa'
d=pdf.PdfDocument(L/'manuscript/manuscript_review.pdf')
for j,p in enumerate(d):
 t=p.get_textpage().get_text_range().splitlines()
 print(j+1,len(t),t[1][:35],t[-2][-37:])
 p.render(scale=1.85).to_pil().convert('RGB').save(Q/f'page{j+1}.jpg',quality=92)
def overview(ids,n,w,h,name):
 a=Image.new('RGB',(w*n,h*((len(ids)+n-1)//n)),'#dce5ea')
 draw=ImageDraw.Draw(a)
 for i,k in enumerate(ids):
  x=i%n*w;y=i//n*h
  draw.rectangle((x+4,y+4,x+w-4,y+h-4),fill='white');draw.text((x+16,y+9),('Page ' if k.startswith('page') else 'Figure ')+k.replace('page',''),fill='#006c72',font_size=21)
  b=Image.open(Q/(k+'.jpg'));b.thumbnail((w-25,h-49));a.paste(b,(x+(w-b.width)//2,y+40))
 a.save(Q/(name+'.jpg'),quality=94)
overview([str(i) for i in range(1,6)],3,740,865,'main_overview')
overview(['S1','S2A','S2B','S2C','S2D']+[f'S{i}'for i in range(3,11)],4,550,760,'supplementary_overview')
overview([f'page{i+1}'for i in range(len(d))],4,465,680,'pages_overview')

from PIL import Image
q=Q;a=Image.new('RGB',(1450,970),'white')
for i in range(9):
 b=Image.open(q/('sheetS'+str(i+1)+'.png'));b.thumbnail((720,190));a.paste(b,(i%2*725,i//2*194))
a.save(q/'workbook_overview.jpg',quality=95)
a=Image.new('RGB',(1125,880),'white')
for j,k in enumerate(['S2A','S2B','S2C','S2D']):
 b=Image.open(L/'figures/supplementary'/('Figure_'+k+'.png'));b=b.crop((1400,290,3650,730));a.paste(b.resize((1125,220)),(0,j*220))
a.save(Q/'zoom.jpg',quality=95)
import csv
a=Image.new('RGB',(1000,980),'white')
for i,r in enumerate(csv.DictReader((L.parent/'figure_index.tsv').open(encoding='utf-8-sig'),delimiter='\t')):
 if r['figure_id']=='ARCHIVE':continue
 p=next((L.parents[3]/f for f in r['artwork_paths'].split(';') if f.endswith('.png')),None)
 if p:
  b=Image.open(p);b.thumbnail((160,135));a.paste(b,(i%6*166,i//6*140))
a.save(Q/'archive.jpg')

