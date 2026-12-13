from base import *
import concurrent.futures as cf
from Bio import AlignIO
out=P/'trees';out.mkdir(exist_ok=True)
mafft=Path('.venv/phase02/mafft/mafft-win/mafft.bat')
iq=Path('.venv/phase02/iqtree2/iqtree-2.4.0-Windows/bin/iqtree2.exe')
def prep():
 keys=sorted(k for k,r in st.items() if r['SDR_family']=='SDR114C' and r['chromosome'].startswith('2'))
 iso=[r for r in rows(S/'phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv') if r['gene_id'] in keys]
 prot={};nu={};aa={};cd={};records=[]
 for sp in species:
  sub=[x for x in iso if x['species_id']==sp];pp={x['protein_id'] for x in sub};cc={x['cds_fasta_id'] for x in sub}
  prot.update({h.split()[0]:v.rstrip('*') for h,v in fa(dna(sp,'protein')) if h.split()[0] in pp})
  nu.update({h.split()[0]:v.upper() for h,v in fa(dna(sp,'cds')) if h.split()[0] in cc})
 for i,k in enumerate(keys,1):
  r=st[k];seen=set()
  for x in sorted([z for z in iso if z['gene_id']==k],key=lambda z:z['protein_id']!=r['evidence_protein_id']):
   p=x['protein_id'];n=x['cds_fasta_id'];v=prot[p];d=nu[n];focus=p==r['evidence_protein_id']
   ok=len(d)%3==0 and str(Seq(d).translate())==v+'*' and x['cds_integrity']=='complete' and x['model_integrity']=='apparently_intact'
   assert not focus or ok,(p,d[-6:],x['model_integrity'])
   label='NA'
   if ok and v not in seen:
    label='T%03d'%i+('' if focus else 'x'+str(len(seen)));aa[label]=v;cd[label]=d[:-3];seen.add(v)
   records.append(dict(tip=label,gene=k,sp=r['species_id'],sub=den[r['species_id'],r['chromosome']]['subgenome'],chrom=r['chromosome'],protein=p,CDS=n,aa=len(v),focal=focus,complete=ok,distinct=label!='NA'))
 save('trees/tips.tsv',records);assert sum('x' not in t for t in aa)==78
 put(out/'all.faa',aa);put(out/'cds.fa',cd)
 for name,seq in [('main',{t:v for t,v in aa.items() if 'x' not in t}),('iso',aa)]:
  put(C/(name+'.faa'),seq)
  with open(C/(name+'.aln'),'w') as f,open(P/'logs'/(name+'.mafft'),'w') as log:
   subprocess.run([str(mafft),'--auto','--thread','2',str(C/(name+'.faa'))],stdout=f,stderr=log,check=True)
  al=fasta(C/(name+'.aln'));assert set(al)==set(seq)
  L=len(next(iter(al.values())));keep=[i for i in range(L) if sum(v[i]!='-' for v in al.values())>=.7*len(al)]
  clean={t:''.join(v[i] for i in keep) for t,v in al.items()};put(out/(name+'.faa'),clean)
  print(name,len(al),L,len(keep),flush=True)
  if name=='main':
   nt={}
   for t,v in al.items():
    assert v.replace('-','')==aa[t]
    it=iter([cd[t][j:j+3] for j in range(0,len(cd[t]),3)]);units=[next(it) if c!='-' else '---' for c in v];nt[t]=''.join(units[i] for i in keep)
   put(out/'codon.fa',nt);put(out/'untrimmed.faa',al)
   save('trees/columns.tsv',[dict(column=i+1,occupied=sum(v[i]!='-' for v in al.values()),keep=i in keep) for i in range(L)])
   for j in range(3):put(out/f'win{j}.faa',{t:v[j*len(keep)//3:(j+1)*len(keep)//3] for t,v in clean.items()})
def run(name):
 prefix=out/name
 if Path(str(prefix)+'.treefile').exists():return
 prot=name!='codon'
 args=[str(iq),'-s',str(out/(name+('.faa' if prot else '.fa'))),'-pre',str(prefix),'-m','MFP','-mset','LG,WAG,JTT' if prot else 'HKY,GTR','-mrate','E,G','-nt','2','-seed','60611429','-redo']
 if name in ['main','codon','iso','extended','coverage']:args+=['-B','1000','--keep-ident']
 else:args+=['-fast','--keep-ident']
 with open(P/'logs'/(name+'.iqlog'),'w') as f:
  print(subprocess.list2cmdline(args),file=f,flush=True);ret=subprocess.run(args,stdout=f,stderr=f)
 print(name,ret.returncode,flush=True)
if __name__=='__main__':
 if not (out/'iso.faa').exists():prep()
 with cf.ThreadPoolExecutor(3) as ex:list(ex.map(run,['main','iso','codon','win0','win1','win2']))



