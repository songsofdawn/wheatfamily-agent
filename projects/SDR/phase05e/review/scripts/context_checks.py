from pathlib import Path
import csv,gzip,re
from collections import Counter
U=Path(__file__).resolve().parents[1];D=U.parents[1];Q=U/'checks';R=D.parents[1]
def read(p):return list(csv.DictReader((D/p).open(encoding='utf-8-sig'),delimiter='\t'))
file='database/genomes/Tdic/raw/Triticum_dicoccoides.WEWSeq_v.1.0.63.gff3.gz'
ids=['TRIDC4AG056470','TRIDC4AG056510','TRIDC4AG058480']
found={}
with gzip.open(R/file,'rt',encoding='utf8')as g:
 for line in g:
  if not line.startswith('4A\t'):continue
  x=line.strip().split('\t')
  if x[2] not in ('gene','pseudogene'):continue
  for gid in ids:
   if gid in x[8]:found[gid]=(x[0],int(x[3]),int(x[4]),x[6])
  if len(found)==3:break
print(found)
a,b,c=(found[k]for k in ids)
assert a[1]==640594076 and b[1]==640877889
bp=next(x for x in read('phase04e/SDR117E_Breakpoint_Evidence.tsv') if x['source'].endswith(ids[-1])and x['target_lineage']=='Sc')
assert bp['left_source_gene'].endswith(ids[0])and bp['right_source_gene'].endswith(ids[1])and b[1]-a[2]-1==int(bp['candidate_gap_bp'])
with (Q/'published_interval.tsv').open('w',encoding='utf-8',newline='')as f:
 w=csv.writer(f,delimiter='\t');w.writerow('ref gene chromosome start_1based end_1based strand published_start_Dvorak2018'.split())
 for k,coord in zip(ids,[640594166,640877889,'NA']):w.writerow(['Tdic',k,*found[k],coord])
print('start delta, intergenic bases, focus to right start',b[1]-a[1],b[1]-a[2]-1,c[1]-b[1])
b=read('phase05c/full_analysis/focal_Td7A_common_codon_audit.tsv')
z=[r for r in b if r['retained']=='True']
print('common',len(z),[(r['common_codon_index'],r['Ta7A'],r['Td7A_E'],r['Td7A_T']) for r in z if r['Td7A_E']!=r['Td7A_T']])
p=read('phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv')
o=read('phase04/04A/pairwise_evolutionary_evidence.tsv')
families=['SDR114C','SDR117E','SDR119C','SDR368C']
for rows in (o,p):
 print('pairs',Counter(x['cohort']for x in rows if x['family']in families and x['bilateral_support']=='True'),Counter(x['cohort'] for x in rows if x['family']in families and x['relationship']=='collinear_orthology_candidate'))
def key(x):return (x['cohort'],*sorted([x['gene_a'],x['gene_b']]))
def orth(rows):return {key(x):x['family']for x in rows if x['relationship']=='collinear_orthology_candidate'}
diff=set(orth(o))-set(orth(p))
print('distinct lost',len({k[1:]for k in diff}),sorted(diff))
print('lost vs new',Counter((k[0],v)for k,v in orth(o).items()if k not in orth(p)),len(set(orth(p))-set(orth(o))))
gs=read('phase05b/sensitivity/orthology_group_reconciliation.tsv')
print('group agreement',Counter((x['cohort'],x['same_set']) for x in gs if x['version_a']=='04D'))
for f in families:
 x=[r for r in read('phase05c/full_analysis/duplication_pair_registry.tsv') if r['family']==f and not r['relationship'].startswith('segmental')]
 print(f,len(x),len({r[k] for r in x for k in ['stable_locus_a','stable_locus_b']}))
for fam in ['TaFAR2','TaFAR3','TaFAR4']:
 hits=[r for r in read('phase05d/final_analysis/functional_reference_similarity.tsv')if r['qseqid']==fam]
 keep=[x for x in hits if float(x['bitscore'])>=.95*max(float(a['bitscore'])for a in hits) and min(float(x[k])for k in ('query_coverage','subject_coverage'))>=.9]
 print(fam,[(x['sseqid'],x['pident'],x['bitscore'])for x in keep])
k=read('phase05d/final_analysis/kronos_focal_expression.tsv')
print('Kronos',len(k),sum(int(r['n'])for r in k),max(float(r['mean_TPM']) for r in k))


cat=read('phase03b2/integration/Triticeae_SDR_gene_catalog.tsv')
print('catalog',len(cat),Counter(r['provisional_accepted']for r in cat))
s=read('phase05b/sensitivity/figure_data/04_structure_distributions.tsv')
for cohort in [[x for x in s if x['in_S']=='True'],s]:
 far=[x for x in cohort if x['SDR_family']=='SDR117E']
 print('n, FAR, dual, transcripts, unplaced, cofactor',len(cohort),len(far),sum(all(p in x['domain_architecture'] for p in ('PF07993','PF03015')) for x in far),sum(int(x['official_transcript_count'])for x in cohort),Counter(x['SDR_family']for x in cohort if x['unplaced']=='1'),Counter(x['SDR_family']for x in cohort if x['cofactor_present']=='1'))
 print('placed',Counter((x['species_id'],x['SDR_family'],x['chromosome'])for x in cat if x['stable_locus_key']in {z['stable_locus_key']for z in cohort if z['unplaced']=='0'}).most_common(7))
for x in read('phase05b/expansion/figure_data/08_tree_structure_SDR117E.tsv'):
 if x['tip_id'] in 'L014 L055 L026 L064 L080 L091'.split(): print(x['tip_id'],x['y_order'],x['tree_transcript_id'],x['evidence_transcript_id'])
for x in read('phase05d/final_analysis/functional_reference_similarity.tsv'):
 if x['near_best']=='True' and x['qseqid']=='TaFAR2':print(x['sseqid'],x['query_coverage'],x['subject_coverage'])


hit=read('phase05b/sensitivity/domain_hits.tsv')
for x in hit:
 if x['gene_id']=='TRITD3Av1G001870': print(x['gene_id'],x['pfam_version'],x['ga'],x['coverage'])
print('dual pass',sum(r['SDR_family']=='SDR117E' and r['family_architecture_pass']=='1' for r in s))
for x in read('phase05b/expansion/family_distribution.tsv'):
 if x['group_type']=='chromosome' and x['family'] in families[:2] and int(x['strict_loci_in_group'])>=dict(SDR114C=9,SDR117E=6)[x['family']]:print('top',*[x[k]for k in 'family species_id group_id strict_loci_in_group coding_loci'.split()])


slots=read('phase05c/full_analysis/copy_slot_detection_audit.tsv')
print('slots',len(slots),sum(int(r['source_n']) for r in slots),Counter(r['unique_slot_status']for r in slots))
for st in ['reciprocal_strict_detected','reciprocal_provisional_detected']:
 print(st,len({x['target_locus']for x in slots if x['unique_slot_status']==st}))
genes={x['species_id']+'|'+x['gene_id']:x['subgenome']for x in read('phase05b/sensitivity/cohort_membership.tsv')}
groups=read('phase05b/sensitivity/orthogroup_structure_comparison.tsv')
for ref in ('Ta','Td','Tdic'):
 for cohort in ('strict','provisional'):
  print(ref,cohort,sum(set('ABD' if ref=='Ta' else 'AB')<={genes[y]for y in x['members'].split(';')if y.startswith(ref+'|')} for x in groups if x['cohort']==cohort))
go=read('phase05d/final_analysis/GO_annotation.tsv')
print('GO union',len({r['gene_id'] for r in go if r['GO_id'].startswith('GO:')}))
for dom in sorted({r['GO_domain']for r in go}):
 print(dom,Counter(f for g,f in {(x['gene_id'],x['family'])for x in go if x['species']=='Ta' and x['GO_domain']==dom}))
a=sorted([x for x in read('phase05d/final_analysis/GO_enrichment_results.tsv') if x['species']=='Ta' and x['cohort']=='ALL' and float(x['BH_FDR'])<=.05],key=lambda x:float(x['BH_FDR']))
print('GO rank',len(a),[x['term_id']for x in a])
print('GO display',[x['term_id']for x in read('phase05d/final_analysis/figure_data/Ta_enrichment_display.tsv') if x['domain']!='pathway'])
