from fetch import *
sha=json.loads((C/'wew_code').read_bytes())['sha']
run([('workflow','https://raw.githubusercontent.com/CongyangY/WEW_centromere/'+sha+'/Genome_assembly_annotation_workflow.md',500000),('wew_readme','https://raw.githubusercontent.com/CongyangY/WEW_centromere/'+sha+'/README.md',300000),('gwh_dir2','https://download.cncb.ac.cn/gwh/Plants/Triticum_turgidum_Zavitan_GWHHHUI00000000.1/',80000),('ena62','https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR11514762&result=read_run',50000)])
