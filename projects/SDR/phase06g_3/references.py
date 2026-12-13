from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
import unicodedata
ep=json.loads(load(W/'metadata.json'));cr=json.loads(load(F/'references/crossref.json'));extra=json.loads(load(W/'retry.json'))
def clean(s):return ''.join(c for c in unicodedata.normalize('NFKD',s.lower()) if c.isalnum())
def author(x):
 if 'family' not in x:return x.get('name','')
 return x['family']+' '+''.join(w[0] for w in re.split(r'[\s.-]+',x.get('given','')) if w)
out=[]
for r,link in zip(rows(F/'references/bibliography.tsv'),rows(F/'references/order.tsv')):
 n=r['number'];doi=r['doi'];x=cr.get(r['previous_or_added_id'],{});y=ep.get(n,{});z=extra.get(n,{})
 v=y.get('journalInfo') or {}
 if doi=='NA':
  urls=re.findall(r'\]\((https[^)]+)\)',link['reference'])
  text=r['title'].rstrip('.')+'. '+' '.join(urls)+'. Accessed 14 Dec 2026.'
  text=text.replace('2026.','2026.')
  out.append([n,'provider',r['author'],r['year'],r['title'],r['venue'],'NA','NA','NA',doi,text,r['scope']]);continue
 assert (y.get('doi') or z.get('DOI') or x['DOI']).lower()==doi.lower()
 authors=y['authorString'].rstrip('.').split(', ') if y else [author(a) for a in x['author']]
 names=', '.join(authors[:6])+(', et al' if len(authors)>6 else '')
 volume=v.get('volume') or x.get('volume') or ''
 issue=v.get('issue') or z.get('issue') or ''
 pages=y.get('pageInfo') or x.get('page') or x.get('article-number') or ''
 journal=(v.get('journal') or {}).get('medlineAbbreviation') or r['venue']
 title=r['title'].rstrip('.').replace('( Triticum','(Triticum').replace(' ‐ ','–')
 if n=='8':where='bioRxiv [Preprint]. 2018'
 else:
  assert volume and pages
  where=journal+'. '+r['year']+';'+str(volume)+('('+issue+')' if issue else '')+':'+pages
 text=f"{names}. {title}. {where}. https://doi.org/{doi}"
 source='Europe PMC '+y['id'] if y else ('Crossref (issue lookup)' if z else 'Crossref + PubMed '+{'3':'23167570','38':'39638190'}[n])
 if y and clean(re.sub('<[^>]+>', '', y['title']))!=clean(title):print('题名检查',n,y['title'],title)
 out.append([n,source,names,r['year'],title,journal,volume or 'NA',issue or 'NA',pages or 'NA',doi,text,r['scope']])
out.append(['39','git ls-remote and local tree','WheatFamily-Agent','2026','SDR analysis snapshot','Repository','NA','NA','NA','NA',f'WheatFamily-Agent. Triticeae SDR analysis snapshot, revision {base[:8]}. https://github.com/songsofdawn/wheatfamily-agent/tree/{base}/projects/SDR. Accessed 14 Dec 2026.','分析版本及代码'])
tab(W/'References.tsv',out,'original evidence author year title venue volume issue page_or_article doi citation use')
