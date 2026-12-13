from fetch import *
import csv,re
def samples():
 a={}
 for f in sorted(C.glob('rna*')):
  for r in csv.DictReader(f.open(encoding='utf8'),delimiter='\t'):
   if re.search('zavitan|al8.?78',str(r),re.I):a[r['run_accession']]=r
 return dict(sorted(a.items()))
if __name__=='__main__':
 n=8*1024*1024
 run([(k+'.gz','https://'+x['fastq_ftp'].split(';')[0],n,{'Range':'bytes=0-'+str(n-1)}) for k,x in samples().items() if x['fastq_ftp'] and x['study_accession'] in ['PRJDB38395','PRJNA1199321']][:16])
