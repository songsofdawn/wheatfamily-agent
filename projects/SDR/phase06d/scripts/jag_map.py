from holdout import *
meta=[];prot={}
for h,v in fa(C/'jag.pep.gz'):
 p=h.split()[0];a=h.split()[2].split(':');g=h.split('gene:')[1].split()[0]
 if a[2]=='2A':
  meta.append(dict(protein=p,gene=g,chrom=a[2],left=int(a[3]),right=int(a[4]),strand='+' if a[5]=='1' else '-'));prot[p]=v.rstrip('*')
genes={}
for line in gzip.open(C/'jag.gff.gz','rt'):
 if '\tgene\t' in line:
  x=line.split('\t');genes[re.search('gene_id=([^;]+)',x[8])[1]]=(int(x[3]),int(x[4]))
for x in meta:x['left'],x['right']=genes[x['gene']]
save('cache/jag_meta.tsv',meta);put(C/'ja2A.faa',prot)
hits=blast(C/'Ta.faa',C/'ja2A.faa','jagforward')
mp={x['protein']:x for x in meta}
top={};selected=set()
for x in hits:
 q=x['qseqid'];p=x['sseqid'];top[q]=max(top.get(q,0),float(x['bitscore']))
 if q in cl[2]['members'] and float(x['pident'])>=90 and float(x['length'])>=.75*int(x['qlen']):selected.add(p)
strong={x['sseqid'] for x in hits if float(x['bitscore'])==top[x['qseqid']]}|selected
put(C/'revjag.faa',{p:prot[p] for p in sorted(strong)})
print(len(prot),len(genes),[(mp[p]['gene'],mp[p]['left']) for p in sorted(selected)][:16],flush=True)
H=blast(C/'revjag.faa',C/'Ta.all','jagreverse')

