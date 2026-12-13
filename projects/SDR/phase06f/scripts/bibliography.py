from common import *
import unicodedata
metadata=json.loads((F/'references/crossref.json').read_text(encoding='utf8'))
def norm(t):return ''.join(c for c in unicodedata.normalize('NFKD',re.sub('<[^>]+>','',t.lower())) if c.isalnum())
out=[]
for r in rows(F/'Reference_Validation.tsv'):
 i=r['source'];ref=r['reference']
 if i in metadata:
  x=metadata[i]
  author=x['author'][0].get('family','International Wheat Genome Sequencing Consortium')
  title=' '.join(re.sub('<[^>]+>','',x['title'][0]).split())
  journal=(x['container-title'] or ['bioRxiv preprint'])[0]
  year=str((x['published-print'] or x['published'])['date-parts'][0][0])
  for z in [author,title,year]:
   if norm(z) not in norm(ref):print(i,z)
  doi=x['DOI']
 else:
  if i in ['6','12','25']:
   author,year,title,journal=re.match(r'^(.+?) \((\d+)\)\. (.+?)\. \*(.+?)\*',ref).groups()
  else:
   author=ref.split('. ')[0];title=ref.split(' [')[0];year='资源版本见正文';journal='数据库'
  doi=r['doi']
 out.append([r['number'],i,author,year,title,journal,doi,r['check'],r['usage'],r['lines']])
tab(F/'references/bibliography.tsv',out,'number previous_or_added_id author year title venue doi evidence scope lines')
