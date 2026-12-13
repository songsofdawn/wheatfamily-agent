from pathlib import Path
import requests,hashlib,concurrent.futures as cf,sys,json,time
from urllib.parse import urlencode
P=Path('projects/SDR/phase06c_s'); C=P/'cache'
def fetch(t):
 name,url,limit,*opts=t
 f=C/name;log=P/'logs'/(name+'.json')
 if log.exists() and f.exists():return
 rec=dict(name=name,url=url,limit=limit,time=time.strftime('%Y-%m-%d %H:%M:%S %z'))
 try:
  with requests.get(url,timeout=(12,65),stream=True,headers=opts[0] if opts else {}) as r:
   rec.update(status=r.status_code,content_range=r.headers.get('Content-Range'),size=r.headers.get('Content-Length'))
   with open(f,'wb') as w:
    for b in r.iter_content(65536):
     w.write(b[:limit-w.tell()])
     if w.tell()>=limit:break
   rec['bytes']=f.stat().st_size;rec['sha256']=hashlib.file_digest(open(f,'rb'),'sha256').hexdigest()
   rec['result']='已接收，内容另验' if r.ok else '访问失败'
 except Exception as e:rec.update(result='请求异常',error=str(e)[:500])
 log.write_text(json.dumps(rec,ensure_ascii=False,indent=1),encoding='utf8')
 print(name,rec.get('status'),rec.get('bytes'),rec.get('error','')[:80],flush=True)
def run(jobs):
 with cf.ThreadPoolExecutor(5) as ex:list(ex.map(fetch,jobs))


