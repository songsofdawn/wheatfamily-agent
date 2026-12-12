from pathlib import Path
import concurrent.futures as cf,urllib.request as req,hashlib,csv,re,json
U=Path(__file__).resolve().parents[1]
a=U/'references';a.mkdir(exist_ok=True)
base='https://www.biorxiv.org/content/10.1101/424739v1'
urls=[base+x for x in ['','.full','.full.pdf','.supplementary-material','.source.xml']]+['https://api.biorxiv.org/details/biorxiv/10.1101/424739','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1101/424739&format=json','https://api.crossref.org/works/10.1101/424739','https://api.openalex.org/works/https://doi.org/10.1101/424739','https://www.biorxiv.org/content/early/2018/09/23/424739.full.pdf','https://api.figshare.com/v2/articles?resource_doi=10.1101%2F424739']
urls.extend(['https://www.biorxiv.org/content/early/2018/09/23/424739.source.xml','https://www.biorxiv.org/content/biorxiv/early/2018/09/23/424739.full.pdf','https://www.ebi.ac.uk/europepmc/webservices/rest/PPR56694/supplementaryFiles'])
def get(url):
 try:
  with req.urlopen(url,timeout=19) as h:b=h.read();code=h.status
  links=re.findall(r'''(?:href|src)=["']([^"']*(?:suppl|DC1|xlsx|\.xls|\.doc)[^"']*)''',b.decode('utf8','ignore'),re.I)
  return [url,code,len(b),hashlib.sha256(b).hexdigest(),';'.join(links)[:600] or 'NA',str(b[:110]) if not b.startswith(b'%PDF')else 'PDF']
 except Exception as e:return [url,str(e),0,'NA','NA','NA']
with cf.ThreadPoolExecutor(6)as pool:rows=list(pool.map(get,urls))
with (a/'shi_access.tsv').open('w',encoding='utf8',newline='')as f:
 w=csv.writer(f,delimiter='\t');w.writerow('url status bytes sha256 candidate_links prefix'.split());w.writerows(rows)
for r in rows:print(*r[:3],r[4][:120],r[5])
