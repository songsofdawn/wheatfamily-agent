from common import *
from Bio import Align
a=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
audit=rows(P/'Annotation_Recovery_Pilot.tsv');hits=rows(P/'pilot/genomic.tsv');wins=dict(fa(C/'windows.fa'))
peps=dict(fa(C/'Ta.faa')); models={};out=[];iso=collections.defaultdict(list)
for s in ['Tdic','Aet']:
 for h,v in fa(dna(s,'protein')):
  g=re.search(r'\bgene:(\S+)',h)
  if g and g[1] in cases:iso[g[1]].append((h.split()[0],v.rstrip('*')))
for x in audit:
 if x['family']!='SDR368C':continue
 k=x['gene'];q=x['Ta'];v=wins[k];offset=int(x['window_start'])-1
 hs=sorted([h for h in hits if h['sseqid']==k and h['qseqid']==q],key=lambda h:int(h['qstart']))
 # 依据比较对象 CDS 的逐外显子长度与查询残基坐标反推起点，不沿用跨内含子的 HSP 尾部
 r=next(r for r in rows(S/'phase05b/expansion/cds_reconstruction_audit.tsv') if r['transcript_id']==core[q]['evidence_transcript_id'])
 coords=[];junctions=[];z=''
 if x['strand']=='-':
  lengths=[int(b)-int(a)+1 for a,b in re.findall(r'(\d+)-(\d+):',r['cds_coordinates_phase'])]
  assert len(lengths)==len(hs)==3
  for h,n in zip(hs,lengths):
   b=int(h['sstart'])-(len(z)-3*(int(h['qstart'])-1));u=b-n
   if coords:junctions.append(str(Seq(v[b:coords[-1][0]-offset-1]).reverse_complement()))
   coords.append((u+1+offset,b+offset));z+=str(Seq(v[u:b]).reverse_complement())
 else:
  h=hs[0];assert int(h['qstart'])==1 and h['qend']==h['qlen']
  u=int(h['sstart'])-1;b=int(h['send'])+3;z=v[u:b];coords=[(u+1+offset,b+offset)]
 p=str(Seq(z).translate());al=a.align(p[:-1],peps[q])[0]
 exact=[i for i,t in iso[k] if t==p[:-1]]
 ok=p.startswith('M') and p.endswith('*') and '*' not in p[:-1] and 'X' not in p and len(z)%3==0 and all(j.startswith('GT') and j.endswith('AG') for j in junctions)
 models[k]=z
 out.append(dict(gene=k,Ta=q,Ta_CDS=r['cds_coordinates_phase'],coordinates=coords,strand=x['strand'],splice=','.join(j[:2]+'-'+j[-2:] for j in junctions) or '单段',start=z[:3],end=z[-3:],internal_stop=p[:-1].count('*'),frame_mod=len(z)%3,aa=len(p)-1,Ta_identity=al.counts().identities/al.length,aa_aligned=al.length,official_isoforms=len(iso[k]),identical_official=';'.join(exact) or 'NA',ORF_test=ok,cds_sha256=hashlib.sha256(z.encode()).hexdigest()))
 if ok and x['start']!='ATG' and not exact:
  x['status']='ANNOTATION_INCOMPLETE';x['note']='证据CDS非ATG起始，局部参考引导候选有完整起止；未证实真实转录起点或功能'
 elif ok:x['note']='参照引导可得连续翻译，旧模型或为替代剪接，待全长证据'
put(P/'pilot/proposed.fna',models);save('pilot/ORF_check.tsv',out);save('Annotation_Recovery_Pilot.tsv',audit)
print('候选起止、框架和连接通过',sum(x['ORF_test'] for x in out),'/',len(out),'状态',collections.Counter(x['status'] for x in audit))
