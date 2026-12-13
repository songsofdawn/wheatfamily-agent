from fetch import *
def interval(n,m):
 return (f'chr2_{n}','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CM008369.3&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text'%(n,m),int(1.05*(m-n))+5000)
def ena(name,q):
 return (name,'https://www.ebi.ac.uk/ena/portal/api/search?'+urlencode(dict(result='read_run',query=q,fields='study_accession,sample_accession,run_accession,sample_title,experiment_title,library_strategy,library_layout,base_count,read_count,fastq_ftp,fastq_bytes',format='tsv',limit=0)),6000000)
run([ena('rna'+tax,'tax_tree('+tax+') AND library_source="TRANSCRIPTOMIC"') for tax in ('85692','37682','4572')]+[ena('rna'+term,'sample_title="*'+term+'*" AND library_source="TRANSCRIPTOMIC"') for term in ['Zavitan','AL8']]+[('1QYD','https://data.rcsb.org/rest/v1/core/entry/1QYD',200000),('3I52','https://data.rcsb.org/rest/v1/core/entry/3I52',200000)])
for n in [411840000,407840000,415835000,403840000]:
 fetch(interval(n,n+4000000));time.sleep(1)
 v=(C/('chr2_'+str(n))).read_text().replace('\n','')
 s=(P.parent/'phase06a/cache/windows.fa').read_text().split('>AET2Gv20730300')[1].split('>')[0].strip().replace('\n','')
 if any(s[i:i+51] in v for i in range(4900,8000,40)):break
