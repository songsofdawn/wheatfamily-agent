from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
import requests,concurrent.futures as cf
old=read(F/'references/bibliography.tsv');pre=json.loads(load(W/'metadata.json'))
def get(r):
 if r['doi']=='NA' or r['number'] in pre:return
 try:
  x=requests.get('https://api.crossref.org/works/'+r['doi'],timeout=18).json()['message']
  return [r['number'],{k:x.get(k) for k in ('title','author','volume','issue','page','article-number','published-print','DOI')}]
 except Exception as e:print(r['number'],type(e).__name__)
with cf.ThreadPoolExecutor(5) as ex:meta=dict(v for v in ex.map(get,old) if v)
save(W/'retry.json',json.dumps(meta,ensure_ascii=False,indent=1))
print('匹配',len(meta))
