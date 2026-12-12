from pathlib import Path
from collections import Counter
import csv,gzip,json,shutil,hashlib
U=Path(__file__).resolve().parents[1];E=U.parent;D=E.parent;R=U.parents[3];A=E/'review';L=E/'layout';S=U/'supplement';O=S/'revision';O.mkdir(exist_ok=True,parents=True)
B=D/'phase05b';C=D/'phase05c/full_analysis';T=D/'phase05d/final_analysis';Z=D/'phase04e'
def read(p):
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig')as h:return list(csv.DictReader(h,delimiter='\t'))
def put(k,cols,data):
 with (O/(k+'.tsv')).open('w',encoding='utf8',newline='')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(data)
def pick(k,cols,data):put(k,cols,[[r[c]for c in cols.split()]for r in data])
for f in (L/'supplement').iterdir():
 if f.is_dir():shutil.copytree(f,S/f.name,dirs_exist_ok=True)
 elif f.suffix in ['.xlsx','.tsv']:shutil.copyfile(f,S/f.name)
for r in read(S/'index.tsv'):
 b=(S/r['file']).read_bytes()
 assert hashlib.sha256(b).hexdigest()==r['file_sha256']
 assert hashlib.sha256((R/r['source']).read_bytes()).hexdigest()==r['source_sha256']
for k in 'cohort anchors rates atlas_sensitivity published_interval repeated_targets triad_crosswalk GO_tails KEGG_tails FAR_peptides'.split():
 shutil.copyfile(A/'checks'/(k+'.tsv'),O/(k+'.tsv'))
for k in ['Independent_Locus_Models','Independent_Flank_Summary','Breakpoint_Evidence']:
 shutil.copyfile(Z/('SDR117E_'+k+'.tsv'),O/(k+'.tsv'))
elig=read(C/'formal_pair_eligibility.tsv');reg=read(C/'duplication_pair_registry.tsv');qc={x['pair_id']:x for x in elig if x['layer_batch']=='B'}
pairs={r['pair_id']:r for r in read(C/'formal_pair_registry.tsv')}
rt={r['pair_id']:r for r in read(C/'pairwise_rates.tsv')if r['scenario']=='E'and r['method']=='CODEML_F3x4'}
assert len(reg)==len(qc)==125
def local(r):return not r['relationship'].startswith('segmental')
def passed(r):return qc[r['pair_id']]['formal_rate_qc']=='True'
def vertices(z):return {r[k]for r in z for k in ['stable_locus_a','stable_locus_b']}
out=[]
for r in reg:
 i=r['pair_id'];q=qc[i]
 out.append([i,r['gene_a'],r['gene_b'],r['family'],r['relationship'],r['cluster_id'],'local'if local(r)else 'cross_chromosome_unresolved',q['formal_rate_qc'],q['formal_exclusion'],r['protein_b'],pairs[i]['evidence_protein_id_b'],rt.get(i,{}).get('Ka_Ks','NA')])
put('edge_interpretation','pair_id gene_a gene_b family archived_label local_cluster revised_class formal_rate formal_exclusion historical_b rate_E_b ratio_if_estimated',out)
localrows=[r for r in reg if local(r)];good=[r for r in localrows if passed(r)]
assert (len(localrows),len(vertices(localrows)),len(good),len({r['cluster_id']for r in good}))==(123,117,54,31)
assert {r['pair_id'] for r in reg if not local(r)}=={'P1995','P2652'}
put('edge_counts','scope edges loci qualified_edges local_clusters qualified_local_clusters',[[k,len(z),len(vertices(z)),sum(map(passed,z)),len({r['cluster_id']for r in z if local(r)}),len({r['cluster_id']for r in z if local(r)and passed(r)})]for k,z in [('historical',reg),('local',localrows),('unresolved',[r for r in reg if not local(r)])]])
flow=[]
for k in ['A_priority','B']:
 z=[x for x in elig if x['layer_batch']==k]
 flow.append([k,len(z),*[sum(r[j]=='True'for r in z)for j in ['estimated','primary_alignment','formal_rate_qc']],sum('high_dS'in r['formal_exclusion']for r in z)])
assert flow[0][1:5]==[394,380,336,288]and flow[1][1:]==[125,117,112,56,58]
put('rate_flow','batch registered estimated main_alignment qualified flagged_high_dS',flow)
members=read(B/'sensitivity/cohort_membership.tsv')
families={x['SDR_family']for x in members}
cat=read(D/'phase03b2/integration/Triticeae_SDR_gene_catalog.tsv')
assert len(cat)==5291 and sum(x['provisional_accepted']=='True'for x in cat)==2547
pick('family_calibration','family model calibration_target_clusters phase02c_status',[x for x in read(D/'phase02c/benchmark/hmm_family_calibration.tsv')if x['family']in families])
put('family_entry','family refs_high_formal provisional strict',[[k,len({x['species_id']for x in cat if x['SDR_family']==k and x['audited_identity_status']=='high_confidence'and x['family_confidence']=='formal_supported'}),sum(x['provisional_accepted']=='True'and x['SDR_family']==k for x in cat),sum(x['strict_comparison']=='True'and x['SDR_family']==k for x in cat)]for k in sorted(families|{'SDR460A'})])
ta=[r for r in members if r['species_id']=='Ta'and r['SDR_family']=='SDR117E']
assert len(ta)==41 and sum(r['in_S']=='True'for r in ta)==39
put('Ta117E','current_gene assembly E_protein strict Shi_ID Shi_assembly cross_version exact_match status',[[x['gene_id'],x['assembly_version'],x['evidence_protein_id'],x['in_S'],'unknown','unknown','untested','untested','unresolved']for x in ta])
d=read(B/'sensitivity/figure_data/04_structure_distributions.tsv')
dual=[x for x in d if x['SDR_family']=='SDR117E' and all(k in x['domain_architecture']for k in ['PF07993','PF03015'])]
assert len(dual)==157 and sum(x['family_architecture_pass']=='1'for x in dual)==156
pick('dual_domains','stable_locus_key in_S domain_architecture family_architecture_pass',dual)
pick('domain_exception','gene_id transcript_id pfam_version ga coverage',[x for x in read(B/'sensitivity/domain_hits.tsv')if x['gene_id']=='TRITD3Av1G001870'])
pick('chromosome_peaks','species_id group_id coding_loci strict_loci_in_group strict_per_1000_coding',[x for x in read(B/'expansion/family_distribution.tsv')if x['family']=='SDR114C' and x['group_type']=='chromosome'and x['strict_loci_in_group']=='9'])
tips=read(B/'expansion/figure_data/08_tree_structure_SDR117E.tsv')
put('leaf_key','display_row zero_based tip_id tree_transcript E_transcript locus',sorted([[int(x['y_order'])+1,x['y_order'],x['tip_id'],x['tree_transcript_id'],x['evidence_transcript_id'],x['stable_locus_key']]for x in tips]))
shutil.copyfile(B/'tree_sensitivity/figure_data/01_focal_support.tsv',O/'splits.tsv')
pa=[]
for path in [D/'phase04/04A',D/'phase04d/01_methods/replayed']:
 z=read(path/'pairwise_evolutionary_evidence.tsv')
 pa.append({(x['cohort'],*sorted([x['gene_a'],x['gene_b']]))for x in z if x['family']in families and x['relationship']=='collinear_orthology_candidate'})
lost=pa[0]-pa[1];assert len(lost)==7 and len({x[1:]for x in lost})==4
put('downgraded','cohort endpoint1 endpoint2',sorted(lost))
s=read(C/'copy_slot_detection_audit.tsv')
put('slots','category records distinct_loci',[[k,len(z),len({r['target_locus']for r in z})]for k in ['strict','provisional','all']for z in [[r for r in s if r['unique_slot_status'].startswith('reciprocal_'+(''if k=='all'else k))]]])
conf=[x for x in read(T/'expression_id_mapping_audit.tsv')if x['provider_model_check_state']=='model_conflict']
assert len(conf)==6
pick('conflicts','gene_id family source_gene_id provider_chromosome official_chromosome provider_strand official_strand official_snapshot_reciprocal legacy_isoforms_exact_to_E',conf)
a=read(T/'GO_annotation.tsv')
put('Ta_GO','domain family distinct_loci',[[dom,f,len({r['gene_id']for r in a if r['species']=='Ta' and r['GO_domain']==dom and r['family']==f})]for dom in sorted({x['GO_domain'] for x in a})for f in sorted(families)])
z=[x for x in read(T/'GO_enrichment_results.tsv') if x['species']=='Ta' and x['cohort']=='ALL' and x['FDR_le_0_05']=='True']
chosen={x['term_id']for x in read(T/'figure_data/Ta_enrichment_display.tsv')}
put('GO_selection','source_significant_order term q displayed',[[i,r['term_id'],r['BH_FDR'],r['term_id']in chosen]for i,r in enumerate(z,1)])
hits=[r for r in read(T/'cis_element_occurrences.tsv.gz')if r['q_le_0_05']=='True']
out=[]
for win in ['2000','1000']:
 z=[x for x in hits if x['window_bp']==win]
 spans=Counter((x['stable_locus_key'],x['genomic_start_1based'],x['genomic_end_1based'])for x in z)
 out.append([win,len(z),len(spans),len({x[0]for x in spans})])
 put('intervals_'+win,'locus start end hits',[[*k,v]for k,v in sorted(spans.items())])
assert out==[['2000',8247,6044,301],['1000',4489,3445,288]]
put('motifs','nominal_bp hits intervals loci',out)
print(flow,out)
