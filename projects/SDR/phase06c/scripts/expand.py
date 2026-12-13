from samples import *
jobs=[]
M=1024**2
for k,x in samples().items():
 if k in ['DRR842310','DRR842311','DRR842316','DRR842318','SRR31746180','SRR31746182','SRR31746183']:
  for i,url in enumerate(x['fastq_ftp'].split(';')[:2]):
   n=(8 if i==0 else 0)*M;m=30*M
   jobs.append((k+('.cont' if i==0 else '.mate'),'https://'+url,m-n,{'Range':f'bytes={n}-{m-1}'}))
jobs+=[('v6paper','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12060248/fullTextXML',2000000),('v6abs','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:40052782&format=json&resultType=core',500000),('wheat3','https://wheatomics.sdau.edu.cn/getfasta/',500000),('ngdc3','https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA051525',500000),('gwhlist2','https://download.cncb.ac.cn/gwh/Plants/',5000000)]
run(jobs)
