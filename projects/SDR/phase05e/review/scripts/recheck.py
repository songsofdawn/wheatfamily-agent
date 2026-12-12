"""Independent counts from frozen records. No stage analysis code imported."""
from collections import Counter,defaultdict
from pathlib import Path
import csv,math,hashlib,gzip,json
from statistics import median as med
from Bio import Phylo
U=Path(__file__).resolve().parents[1];Q=U/'checks';D=U.parents[1];R=D.parents[1]
B='phase05b/';C='phase05c/full_analysis/';T='phase05d/final_analysis/';X='phase04e/SDR117E_'
used=set()
def get(path):
 p=D/(path+'.tsv');used.add(p)
 with p.open(encoding='utf-8-sig')as f:return list(csv.DictReader(f,delimiter='\t'))
def group(d,key):
 a=defaultdict(list)
 for x in d:a[x[key]].append(x)
 return a
def save(name,cols,rows):
 with (Q/(name+'.tsv')).open('w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
out={}
def log(k,v):out[k]=v;print(k,str(v)[:360])
S='Ta Td Tdic Tu Aet Hv Sc'.split();F='SDR114C SDR117E SDR119C SDR368C'.split()
P=get(B+'sensitivity/cohort_membership');strict=[x for x in P if x['in_S']=='True']
assert {x['stable_locus_key']for x in strict}=={x['stable_locus_key'] for x in get('phase03b2/datasets/strict_comparison_set')}
assert len(P)==len({x['stable_locus_key']for x in P})==393
sn={x['gene_id']:x['subgenome']for x in strict if x['species_id']=='Ta'}
bg=get(B+'expansion/species_family_summary')
m=[]
for s in S:
 den,={int(x['coding_denominator'])for x in bg if x['species_id']==s}
 a,b=[[sum(x['species_id']==s and x['SDR_family']==f for x in cohort) for f in F]for cohort in (strict,P)]
 m.append([s,den,*a,*b,sum(a),sum(b),sum(a)/sum(b),sum(a)*1000/den,sum(b)*1000/den])
save('cohort','ref coding S114 S117 S119 S368 P114 P117 P119 P368 strict core retention S_per1000 P_per1000',m)
log('strict',Counter(r['SDR_family']for r in strict))
ex=get(B+'sensitivity/strict_exclusion_reasons')
log('exclusions',Counter(k for r in ex for k in r['reasons'].split(';')))
e=get(B+'sensitivity/figure_data/04_structure_distributions')
log('E',[(f,len(z),med(int(x['exon_count']) for x in z),med(int(x['protein_aa'])for x in z),sum(int(x['official_transcript_count'])for x in z)) for f,z in group([x for x in e if x['in_S']=='True'],'SDR_family').items()])
log('T',Counter(r['family']for r in get(B+'tree_sensitivity/isoform_replacements')if r['experiment']=='family_evidence'and r['original_sha256']!=r['evidence_sha256']))
splits=[]
for f in F:
 p=D/f'phase03c/{f}/strict/ml.treefile';used.add(p)
 tree=Phylo.read(p,'newick')
 tips={x['tip_id']:x for x in get(B+'expansion/figure_data/08_tree_structure_'+f)}
 assert set(tips)=={t.name for t in tree.get_terminals()}
 n=0
 for b in tree.get_nonterminals():
  if not b.name:continue
  sh,uf=map(float,b.name.split('/'));n+=int(sh>=80 and uf>=95)
  if f=='SDR117E':
   names=sorted(t.name for t in b.get_terminals());ids=[tips[k]['stable_locus_key'].split('|')[-1]for k in names]
   if set(names)&{'L014','L055','L026','L064'}and len(names)<=12:splits.append([','.join(names),';'.join(ids),sh,uf,b.branch_length])
 log(f+' high/tips',[n,len(tips)])
save('focal_branches','tips genes SH UF length',splits)
su=get(B+'tree_sensitivity/figure_data/01_focal_support')
log('sides',Counter(r['supported_side']for r in su))
z=get(X+'Independent_Assembly_Alignments')
log('Svevo',[(r['query'],r['chrom'],r['target_start'],r['target_end'],r['identity'],r['query_coverage'])for r in z if r['kind']=='focal_gene_span'and float(r['query_coverage'])>.95])
loc=get(X+'Local_Synteny');sy=[]
for s in S[:3]:
 for scale in ['20genes','50genes','100genes','1Mb','5Mb']:
  rr=[x for x in loc if x['source'].startswith(s+'|')and x['target'].startswith(s+'|')and '4A'in x['source']and '7A'in x['target']and x['scale']==scale and x['in_longest_collinear_chain']=='True']
  sy.append([s,scale,len(rr),sum(int(x['source_rank_offset'])<0 for x in rr),sum(int(x['source_rank_offset'])>0 for x in rr)])
save('anchors','ref scale total left right',sy)
bp=get(X+'Breakpoint_Evidence')
log('endpoints',Counter(r['independent_resolution'] for r in bp))
log('junction_proximity',[r['source']+' '+r['target_lineage']+' '+v for r in bp for v in [r['independent_left_anchor_end'],r['independent_right_anchor_start']] if v.startswith('655906')])
slots=[r for r in get(C+'copy_slot_detection_audit') if r['unique_slot_status'].startswith('reciprocal_')]
repeated=[r for x,a in group(slots,'target_locus').items() if len(a)>1 for r in a]
save('repeated_targets','slot_id target_locus group_04D target_lineage unique_slot_status',[[r[k]for k in 'slot_id target_locus group_04D target_lineage unique_slot_status'.split()]for r in repeated])
log('slots',[len(slots),len(set(r['target_locus']for r in slots)),Counter(r['unique_slot_status']for r in slots)])
og=get(B+'sensitivity/orthogroup_structure_comparison')
g={x['group_id']:{y.split('|')[1]for y in x['members'].split(';')if y.startswith('Ta|')} for x in og if x['cohort']=='strict'}
full={k:v for k,v in g.items()if {'A','B','D'}<={sn[j]for j in v}}
tr=get(T+'homoeolog_group_audit');cross=[]
for r in tr:
 genes={r[z]for z in 'ABD'};match=[k for k,v in g.items()if genes&v]
 cross.append([r['group_id'],*sorted(genes),';'.join(match),any(genes==v for v in full.values()),any(genes<=v for v in full.values()),r['shared_peak_organ']])
save('triad_crosswalk','triad gene1 gene2 gene3 group04D same_set contained shared_peak',cross)
log('triads',[len(full),len(tr),sum(z[-3]for z in cross),sum(z[-2]for z in cross)])
pairs=get(C+'duplication_pair_registry')
assert len(set(x['pair_key']for x in pairs))==len(pairs)==125
local=[x for x in pairs if not x['relationship'].startswith('segmental')]
cc={}
for r in local:
 a,b=r['stable_locus_a'],r['stable_locus_b'];union=cc.get(a,{a})|cc.get(b,{b})
 for k in union:cc[k]=union
assert len({frozenset(v)for v in cc.values()})==len(group(local,'cluster_id'))==44
for z in group(local,'cluster_id').values():assert cc[z[0]['stable_locus_a']]=={x[k]for x in z for k in ['stable_locus_a','stable_locus_b']}
log('edges',[Counter(x['relationship']for x in pairs),len({r[k]for r in pairs for k in ['stable_locus_a','stable_locus_b']}),len(cc)])
for family,z in group(local,'family').items():
 counts=Counter(r['cluster_id']for r in z)
 log('cluster '+family,[len(counts),len(z),counts.most_common(3)])
eligible=get(C+'formal_pair_eligibility');raw=get(C+'pairwise_rates')
rates={r['pair_id']:r for r in raw if r['method']=='CODEML_F3x4' and r['scenario']=='E'}
reg={r['pair_id']:r for r in get(C+'formal_pair_registry')}
for lab in ['A_priority','B']:
 cohort=[r for r in eligible if r['layer_batch']==lab]
 log('filter '+lab,[len(cohort),*(sum(r[k]=='True'for r in cohort)for k in ['primary_alignment','estimated','formal_rate_qc']),Counter(r['formal_exclusion']for r in cohort)])
 ok=[rates[r['pair_id']]for r in cohort if r['formal_rate_qc']=='True']
 assert all(.01<=float(r['dS'])<2 and int(r['effective_codons'])>=150 and min(float(r[k]) for k in ['coverage_A','coverage_B'])>=.8 and float(r['shortest_path_synonymous'])>=5 and abs(float(r['dN'])/float(r['dS'])-float(r['Ka_Ks']))<1e-7 for r in ok)
 if lab=='A_priority':
  summary=[]
  for f in F:
   block=[x for x in ok if x['family']==f];z=group(block,'group_04D_strict')
   alls=Counter(reg[x['pair_id']]['orthology_04D_strict']for x in cohort if x['family']==f)
   v=[med(float(x['Ka_Ks'])for x in l)for l in z.values()]
   jack=[med(v[:i]+v[i+1:])for i in range(len(v))]
   summary.append([f,sum(alls.values()),len(block),len(alls),len(z),max(map(len,z.values())),med(v),min(jack),max(jack),med(float(x['Ka_Ks'])for x in block),';'.join(sorted(set(alls)-set(z)))or'NA'])
  save('rates','family priority formal groups formal_groups largest_group_edges group_median leave_one_min leave_one_max pair_median no_formal_group',summary)
  log('rates',summary)
  log('retention',[(i,med(float(reg[x['pair_id']]['history_protein_identity'])for x in cohort if x['estimated']=='True' and x['formal_rate_qc']==i)) for i in ['True','False']])
 else:
  valid={r['pair_id']for r in ok};cl=[r for r in local if r['pair_id']in valid]
  stats=[]
  for k,v in group(cl,'relationship').items():
   z=group(v,'cluster_id');stats.append((k,len(v),len(z),med(med(float(x['Ka_Ks'])for x in l)for l in z.values())))
  log('local rates',[len(cl),len(group(cl,'cluster_id')),stats])


atlas=get(T+'expression_matrix')
mp=get(T+'expression_id_mapping_audit')
bad={x['gene_id'] for x in mp if x['provider_model_check_state']=='model_conflict'}
log('legacy',[len(mp),len(bad),sum(x['official_snapshot_reciprocal']=='True'and x['legacy_isoforms_exact_to_E']!='NA'for x in mp)])
keys=list(atlas[0])[5:];assert len(keys)==15 and len(atlas)==len({r['gene_id']for r in atlas})==95
means={r['gene_id']:[float(r[k])for k in keys] for r in atlas}
log('atlas',[sum(x==0 for a in means.values()for x in a),sum(max(a)>=1 for a in means.values())])
def peaks(v):return set(keys[j].split('_')[0]for j,x in enumerate(v)if x==max(v)) if max(v)>0 else set()
expr=[]
for f,loci in group(atlas,'family').items():
 for name,banned in [('all',set()),('without_conflicts',bad)]:
  profiles=[means[x['gene_id']]for x in loci if x['gene_id']not in banned]
  sel=[x for x in profiles if max(x)>=1]
  expr.append([f,name,len(profiles),len(sel),med(sum(v>=1 for v in x)for x in profiles),*[sum(o in peaks(x)for x in sel)for o in 'root stem leaf spike grain'.split()]])
save('atlas_sensitivity','family scope loci peak_ge1 median_breadth root stem leaf spike grain',expr)
tot=shared=subshared=0
for r,crossrow in zip(tr,cross):
 vals=[means[r[k]]for k in 'ABD']
 overlap=set.intersection(*(peaks(v)for v in vals))
 tot+=sum(sum(x)>=1 for x in zip(*vals));shared+=bool(overlap);subshared+=bool(overlap)and crossrow[-2]
log('triad_summary',[shared,subshared,tot])
for label in ['focal_SDR117E_expression','TaFAR4_expression']:
 a=get(T+label)
 assert all(float(r['mean_TPM'])==means[r['gene_id']][keys.index(r['organ_stage'])] and float(r['provider_SD'])>=0 for r in a)
 log(label,[(k,max((float(x['mean_TPM']),x['organ_stage'])for x in v))for k,v in group(a,'gene_id').items()])
for title in ['GO','KEGG']:
 en=get(T+title+'_enrichment_results');m=defaultdict(list)
 for x in en:m[(x['species'],x['cohort'],x['domain'])].append(x)
 err=0;num=0;special=[]
 for key,tests in m.items():
  assert len(tests)==len(set(x['term_id']for x in tests))
  best=1
  for i,x in enumerate(sorted(tests,key=lambda x:float(x['p_value']),reverse=True)):
   p,q=float(x['p_value']),float(x['BH_FDR']);best=min(best,p*len(tests)/(len(tests)-i))
   err=max(err,abs(best-q));num+=int(best<=.05)
   if key[0]in ('Ta','Hv')and key[1]=='ALL'and x['term_id']in ('GO:0080019','taes00073','hvg00073','GO:0010345','GO:0035336'):
    N,K,n,k=[int(x[h]) for h in ['background_effective','background_hits','study_effective','study_hits']]
    tail=sum(math.comb(K,j)*math.comb(N-K,n-j)for j in range(k,min(K,n)+1))/math.comb(N,n)
    assert math.isclose(tail,p,rel_tol=1e-7)
    special.append([key[0],x['term_id'],k,n,K,N,tail,p,q])
 log(title,[len(en),len(m),num,err]);assert err<1e-8
 save(title+'_tails','ref term k n K N exact_p source_p q',special)
go=get(T+'GO_annotation')
for term in ['GO:0080019','GO:0010345','GO:0035336']:
 log(term,Counter(r['family']+'_'+r['evidence_code'] for r in go if r['species']=='Ta'and r['GO_id']==term))
mult=get(T+'cis_element_multiplicity');mt={(r['window_bp'],r['model_id']):r for r in mult}
f=D/(T+'cis_element_occurrences.tsv.gz');used.add(f)
n=0;hits=Counter();raw=Counter();cand=defaultdict(list)
with gzip.open(f,'rt')as h:
 for r in csv.DictReader(h,delimiter='\t'):
  n+=1;k=r['window_bp'],r['model_id'];raw[k]+=1
  assert int(mt[k]['valid_tests'])==int(r['model_window_valid_tests'])and float(r['tail_p'])<=1e-4
  assert (float(r['bh_q'])<=.05)==(r['q_le_0_05']=='True')
  if float(r['bh_q'])<=.05:hits[k]+=1;cand[k[0]].append(r)
assert all(hits[k]==int(x['q_le_005_retained'])and raw[k]==int(x['p_le_0_0001'])for k,x in mt.items())
log('motif scans',[n,len(mt)])
for window,v in cand.items():
 spans={(x['stable_locus_key'],x['genomic_start_1based'],x['genomic_end_1based'])for x in v}
 log('motif '+window,[len(v),len(spans),len(set(x[0] for x in spans)),len(set(x['model_id'] for x in v))])
 for gene in ['TraesCS4A03G0970700','TraesCS7A03G0214000']:
  z=[r for r in v if r['gene_id']==gene]
  log(gene+' '+window,[len(z),len({(x['genomic_start_1based'],x['genomic_end_1based'])for x in z}),len({x['model_id']for x in z})])
log('model_switch',[(x['pair_id'],x['protein_a'],x['protein_b'],reg[x['pair_id']]['evidence_protein_id_b'])for x in pairs if x['relationship'].startswith('segmental')])
import subprocess
inputs=get('phase05e/layout/input_manifest');files=[x['path']for x in inputs]
subp=subprocess.Popen(['git','cat-file','--batch'],cwd=R,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
diff=[]
for r in inputs:
 f=r['path'];subp.stdin.write(('047c2016:'+f+'\n').encode());subp.stdin.flush()
 header=subp.stdout.readline().split();data=subp.stdout.read(int(header[-1]));assert subp.stdout.read(1)==b'\n'
 actual=(R/f).read_bytes();assert hashlib.sha256(actual).hexdigest()==r['sha256']
 if actual!=data:diff.append([f,actual.replace(b'\r\n',b'\n')==data.replace(b'\r\n',b'\n')])
subp.stdin.close();subp.wait();save('checkout','path equal_after_LF',diff)
log('checkout',[len(files),len(diff),sum(x[1]for x in diff)])
(Q/'counts.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
(Q/'data_paths.txt').write_text(''.join(p.relative_to(R).as_posix()+'\n' for p in sorted(used)),encoding='utf-8')
