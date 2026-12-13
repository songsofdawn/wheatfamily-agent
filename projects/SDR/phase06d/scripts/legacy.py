from external import *
e='https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-51/fasta/triticum_aestivum/pep/'
fetch(('legacyDir',e,60000))
if (C/'legacyDir').exists():
 f=re.findall(r'href="([^"]*pep.all.fa.gz)"',(C/'legacyDir').read_text())
 if f:fetch(('old.pep.gz',e+f[0],68000000))
run([ep(15,'"LOC123189799"'),ep(16,'"menthone reductase" AND Triticeae')])
