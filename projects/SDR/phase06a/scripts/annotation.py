from common import *
import zipfile,io
meta={x['key']:x for x in json.load(open(C/'zav',encoding='utf8'))['files']}
def data(i):
 path=C/f'nt{i}.zip';z=zipfile.ZipFile(path);name=z.namelist()[0]
 assert 'md5:'+hashlib.md5(path.read_bytes()).hexdigest()==meta[name+'.zip']['checksum']
 return io.TextIOWrapper(z.open(name))
lift=collections.defaultdict(list)
for l in data(0):
 t=l.strip().split('\t')
 if len(t)<9 or t[2]!='gene':continue
 a=dict(x.split('=',1) for x in t[8].strip(';').split(';'))
 if a['ID'] in cases:lift[a['ID']].append((t[0],int(t[3]),int(t[4]),t[6],t[8]))
save('pilot/liftoff.tsv',[dict(gene=k,chr=c,start=a,end=b,strand=s,attributes=r) for k in lift for c,a,b,s,r in lift[k]])
region=collections.defaultdict(set)
for k in lift:
 for c,a,b,s,r in lift[k]:region[c,s].add((a,b,k))
models=collections.defaultdict(dict)
for l in data(2):
 t=l.strip().split('\t')
 if len(t)<9 or t[2]!='transcript':continue
 i=t[8].split('"')[1];a,b=int(t[3]),int(t[4])
 for u,v,k in region[t[0],t[6]]:
  if min(v,b)>=max(u,a):models[k][i]=(a,b)
seqs={i for m in models.values() for i in m}
nt={h.split()[0]:v for h,v in SimpleFastaParser(data(1)) if h.split()[0] in seqs}
put(C/'nt.faa',{i:v.replace('.','X').replace('*','X') for i,v in nt.items()})
peps={k:v for s in ['Ta','Tdic','Aet'] for k,v in fa(C/(s+'.faa'))}
cds={k:v for s in ['Tdic','Aet'] for k,v in fa(C/(s+'.cds'))}
wins={k:v for s in ['Tdic','Aet'] for k,v in fa(C/(s+'.fa'))}
parts=collections.defaultdict(list)
for s in ['Tdic','Aet']:
 ids={x['evidence_transcript_id']:k for k,x in cases.items() if x['species_id']==s}
 for l in gzip.open(dna(s,'gff3'),'rt'):
  if '\tCDS\t' not in l:continue
  t=l.strip().split('\t');m=re.search('Parent=transcript:([^;]+)',t[8])
  if m and m[1] in ids:parts[ids[m[1]]].append((int(t[3]),int(t[4]),int(t[7])))
sy=rows(S/'phase04d/01_methods/replayed/seven_species_collinearity.tsv')
ref={};flanks={}
for k,x in cases.items():
 h=[]
 for r in sy:
  a,b=r['gene_a'].split('|')[1],r['gene_b'].split('|')[1]
  if k not in [a,b] or r['bilateral_support']!='True':continue
  g=b if a==k else a
  if g in core and core[g]['species_id']=='Ta' and core[g]['strict_comparison']=='True' and core[g]['SDR_family']==x['SDR_family']:h.append((core[g]['chromosome']==x['chromosome'],float(r['protein_bits']),g,r['left_count']+'/'+r['right_count']))
 if h:
  _,_,ref[k],flanks[k]=max(h)
put(C/'windows.fa',wins);put(C/'refs.faa',{k:peps[k] for k in sorted(set(ref.values()))})
hits=blast('tblastn',C/'refs.faa',C/'windows.fa','genomic')
put(C/'old.faa',{k:peps[k] for k in sorted(set(ref.values())|cases.keys())})
nh=blast('blastp',C/'old.faa',C/'nt.faa','nt_hits')
alt=[];out=[]
for k,x in cases.items():
 q=ref.get(k,'NA');v=wins[k];a=int(x['start'])-5000;rev=x['strand']=='-'
 coords=sorted(parts[k],reverse=rev);raw=''.join(str(Seq(v[l-a:r-a+1]).reverse_complement()) if rev else v[l-a:r-a+1] for l,r,_ in coords)
 z=cds[k];p=peps[k];aa=str(Seq(z[:len(z)//3*3]).translate())
 hh=[h for h in hits if h['qseqid']==q and h['sseqid']==k and (int(h['send'])<int(h['sstart']))==rev]
 cover=set()
 for h in hh:cover.update(range(int(h['qstart']),int(h['qend'])+1))
 for i,(u,b) in models[k].items():
  if i not in nt:continue
  y=nt[i];d=dict(gene=k,new=i,start=u,end=b,aa=len(y),first=y[0],last=y[-1],internal_marks=sum(w in '*.X' for w in y[:-1]))
  for tag,query in [('old',k),('Ta',q)]:
   best=next((h for h in nh if h['sseqid']==i and h['qseqid']==query),{})
   d.update({tag+'_'+col:best.get(col,'NA') for col in ['pident','qcov','scov','bitscore']})
  alt.append(d)
 n=v[5000:-5000].count('N')
 out.append(dict(gene=k,species=x['species_id'],assembly=x['assembly_version'],family=x['SDR_family'],chrom=x['chromosome'],window_start=a,window_end=a+len(v)-1,strand=x['strand'],transcript=x['evidence_transcript_id'],protein=x['evidence_protein_id'],flags=x['model_flags'],exclude=members[k]['strict_exclusion_reasons'],aa=len(p),nt=len(z),start=z[:3],stop=z[-3:],internal_stop=aa[:-1].count('*'),mod3=len(z)%3,phase=coords[0][2],CDS_coords=coords,genome_exact=raw==z,translation_exact=aa.rstrip('*')==p,N_gene=n,N_window=v.count('N'),Ta=q,anchors=flanks.get(k,'NA'),Ta_aa=len(peps.get(q,'')),same_strand_HSPs=len(hh),query_union=len(cover),HSP_stop=sum(h['sseq'].count('*') for h in hh),liftoff_rows=len(lift[k]),overlap_models=len(models[k]),status='ASSEMBLY_UNCERTAIN' if n else 'UNRESOLVED',note='组装N待核' if n else '缺起始ATG，待核相位及可替代首端' if z[:3]!='ATG' else '需核异构体、独立结构与读段；局部HSP不定移码'))
save('pilot/nt_models.tsv',alt);save('Annotation_Recovery_Pilot.tsv',out)
print('旧座 投影 模型 参照',len(out),sum(bool(v) for v in lift.values()),len(alt),len(ref))
