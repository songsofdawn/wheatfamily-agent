from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
import requests,concurrent.futures as cf
old=read(F/'references/bibliography.tsv')
def get(r):
 if r['doi']=='NA':return
 try:
  q=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params={'query':'DOI:"'+r['doi']+'"','format':'json','resultType':'core'},timeout=13)
  z=next(x for x in q.json()['resultList']['result'] if x.get('doi','').lower()==r['doi'].lower())
  return [r['number'],{k:z.get(k) for k in ('id','source','doi','title','authorString','journalInfo','pageInfo','pubYear')}]
 except Exception as e:print('EPMC',r['number'],type(e).__name__)
with cf.ThreadPoolExecutor(5) as ex:meta=dict(v for v in ex.map(get,old) if v)
save(W/'metadata.json',json.dumps(meta,ensure_ascii=False,indent=1))
print('匹配',len(meta))
