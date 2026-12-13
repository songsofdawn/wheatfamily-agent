from pathlib import Path
import requests,hashlib,concurrent.futures as cf,sys,json,time
from urllib.parse import urlencode
P=Path('projects/SDR/phase06c'); C=P/'cache'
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
if __name__=='__main__':
 jobs=[('nt.zip','https://zenodo.org/api/records/19882165/files/WEW_NT.final.cds.zip/content',38000000),('dry','https://datadryad.org/api/v2/files/3721162/download',37200000),('uc','https://hgdownload.soe.ucsc.edu/hubs/GCA/002/575/655/GCA_002575655.3/GCA_002575655.3.2bit',4096,{'Range':'bytes=0-4095'})]
 for a in ['PRJNA182898','PRJNA329335','PRJNA341983','PRJNA310175','PRJCA051525']:
  jobs.append((a,'https://www.ebi.ac.uk/ena/portal/api/filereport?'+urlencode(dict(accession=a,result='read_run',fields='study_accession,sample_accession,run_accession,sample_title,experiment_title,library_strategy,library_layout,base_count,read_count,fastq_ftp,fastq_bytes',format='tsv')),3000000))
 for c,n in [(369,411345500),(372,9790700)]:
  jobs.append((str(c),'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CM008%d.3&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text'%(c,n-500000,n+500000),1100000))
 for pm in [16600295,8037464,20138891,12788945,10066819]:
  jobs.append((str(pm),'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:'+str(pm)+'&format=json&resultType=core',500000))
 run(jobs)
