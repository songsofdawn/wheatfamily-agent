from net import *
import re
url='https://download.cncb.ac.cn/gwh/Plants/Aegilops_longissima_Aegilops_longissima_GWHBFXT00000000.1/GWHBFXT00000000.1.'
terms=['"SDR114C"','"SDR114C" AND (wheat OR barley OR grass OR rice)','"short-chain dehydrogenase" AND "tandem" AND (Triticum OR barley OR rye)','"SDR" AND "gene cluster" AND "chromosome 2" AND wheat','TuG1812G0200004204','TuG1812G0200004205','TraesCS2A03G0902900','SECCE2Rv1G0111620','"SDR114C" AND duplication']
def ep(i,t):return ('ep'+str(i),'https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urlencode(dict(query=t,format='json',pageSize=100)),1000000)
def jag(n):
 return ('ja'+str(n),'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=LR862511.1&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text'%(n,n+3999999),4100000)
if __name__=='__main__':
 run([('long.'+f,url+f,40000000) for f in ['gff.gz','Protein.faa.gz']]+[jag(n) for n in [615000000,611020000,618980000]]+[ep(i,t) for i,t in enumerate(terms)])

