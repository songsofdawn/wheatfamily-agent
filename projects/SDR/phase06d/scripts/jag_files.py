from external import *
e='https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/'
run([('jag.gff.gz',e+'gff3/triticum_aestivum_jagger/Triticum_aestivum_jagger.PGSBv2.1.63.chromosome.2A.gff3.gz',3000000),('jag.pep.gz',e+'fasta/triticum_aestivum_jagger/pep/Triticum_aestivum_jagger.PGSBv2.1.pep.all.fa.gz',45000000),('jagPep',e+'fasta/triticum_aestivum_jagger/pep/',60000),('zhu','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13746720/fullTextXML',2000000),('moum','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3541173/fullTextXML',2000000)])
