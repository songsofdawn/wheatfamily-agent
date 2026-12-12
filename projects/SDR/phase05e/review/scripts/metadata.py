"""Retrieve bibliographic fields only. Records do not certify full text or novelty."""
import json,urllib.request as u,concurrent.futures as cf
from pathlib import Path
base=Path(__file__).resolve().parents[1]/'literature'
base.mkdir(exist_ok=True)
dois='10.1186/1471-2229-12-219 10.1101/424739 10.1038/srep25008 10.3389/fpls.2017.01012 10.1186/s12870-018-1256-y 10.1111/nph.70512 10.1016/j.ijbiomac.2024.138269 10.3389/fpls.2017.01798 10.1007/s00122-018-3165-8 10.1038/s41588-025-02137-x 10.1111/pbi.70673 10.1126/science.aar6089 10.1016/j.jgg.2024.12.017 10.1007/s00122-011-1717-2 10.1371/journal.pone.0079329 10.1093/pcp/pcv112'.split()
def get(t):
 i,d=t;dest=base/f'L{i:02}.json'
 if dest.exists():return
 try:
  msg=json.load(u.urlopen('https://api.crossref.org/works/'+d,timeout=16))['message']
  sub={k:msg.get(k) for k in ['DOI','type','title','container-title','issued','published-print','published-online','relation','URL']}
  sub['authors']=[x.get('family',x.get('name',''))+' '+x.get('given','') for x in msg.get('author',[])]
  dest.write_text(json.dumps(sub,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
  print(i,sub['authors'][0],sub['title'][0][:75],sub['relation'].keys())
 except Exception as e:print(i,str(e))
with cf.ThreadPoolExecutor(3)as pool:list(pool.map(get,enumerate(dois,1)))
