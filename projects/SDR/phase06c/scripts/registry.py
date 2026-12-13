from base import *
win=fasta(C/'windows.fa');refs=fasta(F/'Ta.faa')
save('cache/queries.tsv',[dict(gene=k,group='main' if k in main else 'extra',strand=d,window=v if d=='+' else rc(v),query=refs[pilot[k]['Ta']]) for k in list(main)+extra for v in [win[k]] for d in '+-'])
reg=[];iso=[];near=[];anchors=[]
for sp in ['Aet','Tdic']:
 ks={k for k,x in pilot.items() if x['species']==sp}
 gs=collections.defaultdict(list);segments=collections.defaultdict(list)
 with gzip.open(dna(sp,'gff3'),'rt',encoding='utf8') as file:
  for line in file:
   if line.startswith('#'):continue
   t=line.strip().split('\t')
   if len(t)!=9:continue
   if t[2]=='gene':gs[t[0]].append((int(t[3]),int(t[4]),t[8].split(';')[0].split(':')[-1]))
   if t[2]!='CDS':continue
   pid=re.search(r'protein_id=([^;]+)',t[8])
   if pid and pid[1].split('.')[0] in ks:segments[pid[1]].append((int(t[3]),int(t[4]),int(t[7]),t[6],t[0]))
 prots={h.split()[0]:v for h,v in fa(dna(sp,'protein')) if h.split()[0].split('.')[0] in ks}
 seq={h.split()[0]:v.upper() for h,v in fa(dna(sp,'cds')) if h.split()[0].split('.')[0] in ks}
 assert prots.keys()==seq.keys()==segments.keys(),(sp,prots.keys()-segments.keys())
 for pid,t in sorted(segments.items()):
  k=pid.split('.')[0];x=pilot[k];w=win[k];assert all(r[3:]==(x['strand'],x['chrom']) for r in t)
  co=[i[:3] for i in sorted(t,reverse=x['strand']=='-')];v=cds(k,co,w);p=prots[pid];u=trans(v)
  iso.append(dict(gene=k,protein=pid,focus=x['protein']==pid,coords=co,phase_ok=parts(co)==co,aa=len(p),nt=len(v),start=v[:3],stop=v[-3:],mod=len(v)%3,internal=u[:-1].count('*'),N=v.count('N'),match_CDS=v==seq[pid],match_aa=u.removesuffix('*')==p.rstrip('*'),nt_hash=digest(v),aa_hash=digest(p),candidate_same=k in main and trans(fasta(A/'pilot/proposed.fna')[k])[:-1]==p))
 for k in sorted(ks):
  x=pilot[k];g=sorted(gs[x['chrom']]);j=next(i for i,v in enumerate(g) if v[2]==k)
  for i in range(max(j-6,0),min(j+7,len(g))):near.append(dict(gene=k,offset=i-j,neighbor=g[i][2],left=g[i][0],right=g[i][1]))
  reg.append(dict(gene=k,group='main' if k in main else 'extra' if k in extra else 'audit',isoforms=sum(t['gene']==k for t in iso),Ta_protein=core.get(x['Ta'],{}).get('evidence_protein_id','NA'),**{a:b for a,b in x.items() if a!='gene'}))
for x in rows(S/'phase04d/01_methods/replayed/seven_species_collinearity.tsv'):
 for a,b in [('a','b'),('b','a')]:
  k=x['gene_'+a].split('|')[-1]
  if k in pilot and x['gene_'+b]=='Ta|'+pilot[k]['Ta'] and x['bilateral_support']=='True':anchors.append(dict(gene=k,**x))
assert len(anchors)==33 and all(x['match_CDS'] for x in iso)
for f,d in [('Candidate_Locus_Registry',reg),('data/isoforms',iso),('data/neighbors',near),('data/anchors',anchors)]:save(f+'.tsv',d)
print('异构体',len(iso),'共线对',len(anchors))
