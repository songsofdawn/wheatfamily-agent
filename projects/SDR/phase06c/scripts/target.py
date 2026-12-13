from samples import *
n=8*1024*1024
run([(k+'.gz','https://'+x['fastq_ftp'].split(';')[0],n,{'Range':'bytes=0-'+str(n-1)}) for k,x in samples().items() if x['fastq_ftp']][:16]+[('9872995','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:9872995&format=json&resultType=core',300000),('wheat2','https://wheatomics.sdau.edu.cn/getfasta/',500000),('ngdc2','https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA051525',500000),('gwhentry','https://ngdc.cncb.ac.cn/gwh/browse/assembly/GWHHHUI00000000.1',300000),('gwhlist','https://download.cncb.ac.cn/gwh/Plants/',5000000)])
