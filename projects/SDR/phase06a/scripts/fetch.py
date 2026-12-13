import requests,hashlib,concurrent.futures,datetime,csv,sys
from pathlib import Path
p=Path(__file__).resolve().parents[1]
def get(line):
 key,url=line.split()
 f=p/'cache'/key
 code='ERROR'; typ=error=''; content=b''
 try:
  with requests.get(url,timeout=(10,45),stream=True) as r:
   code=r.status_code; typ=r.headers.get('Content-Type','')
   if code==200:
    for chunk in r.iter_content(131072):
     content+=chunk
     if len(content)>40000000: raise ValueError('超过40MB单项预算')
    f.write_bytes(content)
   else: error=r.reason
 except Exception as e: error=str(e)[:300];code='FAIL'
 return [key,url,datetime.datetime.now().astimezone().isoformat(),code,typ,len(content),hashlib.sha256(content).hexdigest() if content else 'NA',error or 'NA']
for batch in sys.argv[1:]:
 with concurrent.futures.ThreadPoolExecutor(5) as ex,open(p/f'logs/{batch}.tsv','w',encoding='utf8',newline='') as out:
  w=csv.writer(out,delimiter='\t');w.writerow('file url time status mime bytes sha256 error'.split())
  for row in ex.map(get,(p/f'resources/{batch}.txt').read_text(encoding='utf8').splitlines()):
   print(row[0],row[3:6],row[-1][:80],flush=True);w.writerow(row);out.flush()
