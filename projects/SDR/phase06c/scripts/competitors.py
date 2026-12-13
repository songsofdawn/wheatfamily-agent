from base import *
import zlib
from Bio.Seq import reverse_complement
seq=fasta(P/'data/reconstructed.fna');hits=rows(P/'data/read_hits.tsv')
records=[];probes={}
for key,group in itertools.groupby(sorted(hits,key=lambda r:(r['run'],r['end'])),key=lambda r:(r['run'],r['end'])):
 run,end=key;sub=list(group);needed={x['read'] for x in sub}
 f=C/(run+('.gz' if end=='R1' else '.mate'));ext=C/(run+'.cont')
 v=zlib.decompressobj(31).decompress(f.read_bytes()+(ext.read_bytes() if end=='R1' and ext.exists() else b'')).splitlines()
 reads={v[i].decode().split()[0]:(v[i+1].decode(),v[i+3]) for i in range(0,len(v)-3,4) if v[i].decode().split()[0] in needed}
 for x in sub:
  s,q=reads[x['read']];k=x['gene'];t=seq[k];b=int(x['start0']);left=int(x['first']);right=int(x['last'])+41
  if x['reverse']=='True':s=rc(s);q=q[::-1]
  assert s[left-b:left-b+41]==t[left:left+41]
  windows=[]
  for g in re.finditer('1+', ''.join('1' if 0<=i+b<len(t) and a==t[i+b] and q[i]>=53 else '0' for i,a in enumerate(s))):
   if g.end()-g.start()>=41 and g.start()+b<=right-41 and g.end()+b>=left+41:windows.append((g.start()+b,g.end()+b))
  records.append(dict(**x,contiguous_Q20=windows,joined_long=[j for j in (358,518) if any(l+12<=j<=r-12 and (l<=left and left+41<=r or l<=right-41 and right<=r) for l,r in windows)],read_sha256=digest(s)))
  if int(x['new_nt'])>0:
   for j in {left}|({346} if x['joins']=='[358]' else set()):
    probes[j]=t[j:j+41]
save('data/contiguous.tsv',records)
print('连续',[(x['gene'],x['read'],x['joined_long']) for x in records if x['joined_long']],flush=True)
# 仅检验新覆盖和第一连接的代表性词，流式逐条扫描全部基因组。
out=[]
for j,word in sorted(probes.items()):out.append(dict(pos=j,sequence=word,hits=[]))
with gzip.open(dna('Tdic','genome')) as f:
 chrom='';pos=0;tail=b''
 while block:=f.read(4194304):
  if block.rfind(b'>')>block.rfind(b'\n'):block+=f.readline()
  for i,b in enumerate(block.split(b'>')):
   if i:
    h,b=b.split(b'\n',1);chrom=h.split()[0].decode();pos=0;tail=b''
   v=tail+b.replace(b'\n',b'').replace(b'\r',b'').upper()
   for x in out:
    for d,pattern in [('+',x['sequence'].encode()),('-',rc(x['sequence']).encode())]:
     a=v.find(pattern)
     while a>=0:
      x['hits'].append((chrom,pos-len(tail)+a+1,d));a=v.find(pattern,a+1)
   pos+=len(v)-len(tail);tail=v[-40:]
save('data/genome_competitors.tsv',out);print(out)

