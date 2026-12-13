from pathlib import Path
import concurrent.futures as cf,re,json,requests
f=Path('projects/SDR/phase06f')
dest=f/'references'
dest.mkdir(exist_ok=True)
old=(f.parent/'phase05e/revision/manuscript/manuscript_revised.md').read_text(encoding='utf8')
doi={int(i):d for i,d in re.findall(r'^(\d+)\. .*?https://doi.org/([^)\n]+)',old,re.M)}
doi.update({33:'10.1016/j.xplc.2021.100268',34:'10.1186/s12870-026-09727-9',35:'10.1093/g3journal/jkaf042',36:'10.1038/s41588-026-02808-3',37:'10.2307/4615733'})
def get(x):
 i,d=x
 try:
  z=requests.get('https://api.crossref.org/works/'+d,timeout=18).json()['message']
  return str(i),{k:z.get(k) for k in ['DOI','title','container-title','author','published','published-print','published-online','volume','page','article-number','type']}
 except Exception as e:print(i,str(e)[:100])
with cf.ThreadPoolExecutor(5) as pool:
 meta=dict(x for x in pool.map(get,doi.items()) if x)
(dest/'crossref.json').write_text(json.dumps(meta,ensure_ascii=False,indent=1),encoding='utf8')
print(len(meta))
