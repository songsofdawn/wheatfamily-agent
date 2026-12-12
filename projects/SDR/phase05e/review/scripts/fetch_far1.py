import urllib.request as net,concurrent.futures as cf
from pathlib import Path
folder=Path(__file__).resolve().parents[1]/'literature'
urls=['https://www.ebi.ac.uk/ena/browser/api/embl/KF926683','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=KF926683&rettype=gb&retmode=text','https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id=KF926683&db=nuccore&report=genbank&retmode=text','https://www.ebi.ac.uk/ena/browser/api/embl/KF926683.1']
def get(i):
 url=urls[i];f=folder/('KF926683_'+str(i)+('.embl' if i in (0,3)else '.gb'))
 if f.exists():return
 try:
  b=net.urlopen(url,timeout=35).read()
  assert b'KF926683' in b and b'/translation='in b and b'Triticum' in b
  f.write_bytes(b);print(i,len(b))
 except Exception as e:print(i,repr(e))
with cf.ThreadPoolExecutor(4)as pool:list(pool.map(get,range(4)))
