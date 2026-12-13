from base import *
E=S/'phase04e';baseline=rows(A/'audits/SDR460A.tsv')
panel=rows(E/'reference_panel_v2.tsv');cal={x['sequence']:x for x in rows(E/'calibration_comparison.tsv')};raw=fasta(E/'reference_panel_v2.fasta')
refs=[];audit=[];literature=[]
assert set(x['gene'] for x in baseline)=={x['gene_id'] for x in allp if x['SDR_family']=='SDR460A'}
for r in baseline:
 k=r['gene'];exc=r['exclusions'].split(';');other=[i for i in exc if i!='missing_compatible_core_or_FAR'];b32=r['frozen_B32_pass']=='True'
 cov=max([float(t.split(':')[2]) for t in r['pfam_evidence'].split(';') if t.startswith('PF05368.') and t.endswith(':True')]+[0])
 gateA=r['core_domain_passed']=='True' or r['far_pair']=='True'
 gateB=b32 and cov>=0.60
 assert gateA==('missing_compatible_core_or_FAR' not in exc) and len(exc)==int(r['n_exclusions'])
 audit.append(dict(gene=k,species=r['species_id'],protein=r['protein_id'],exclusions=r['exclusions'],n=len(exc),other=';'.join(other) or 'NA',B32=b32,B32_coverage=r['B32_hmm_coverage'],PF05368_GA_cov=cov,A_arch=gateA,B_arch=gateB,A=gateA and not other,B=gateB and not other,C=not other))
pm={'P52575':16600295,'P52576':8037464,'Q4W2K4':20138891,'Q84V83':12788945,'Q9LD14':9872995,'Q9LL41':10066819}
for r in panel:
 k=r['panel_id'];c=cal[k];p=r['accession'];seq=raw[k]
 assert digest(seq)==r['sequence_sha256']
 if p in pm:
  t=json.loads((C/(p+'.json')).read_bytes());z=json.loads((C/str(pm[p])).read_bytes())['resultList']['result'][0]
  assert t['sequence']['value']==seq and str(pm[p]) in [v['id'] for a in t['references'] for v in a['citation'].get('citationCrossReferences',[]) if v['database']=='PubMed']
  literature.append(dict(accession=p,activity=r['activity'],organism=r['species'],PMID=pm[p],article=z['title'],doi=z.get('doi','NA'),url='https://pubmed.ncbi.nlm.nih.gov/'+str(pm[p])+'/',evidence=r['evidence'],protein_sha256=digest(seq),live_sequence_equal=True,PDB=','.join(v['id'] for v in t['uniProtKBCrossReferences'] if v['database']=='PDB') or 'NA',prior_refs=r['related_phase02b_references'],B32_seed=r['nearest_B32_seed'],identity=r['nearest_B32_seed_global_identity'],linked_cluster=r['linked_B32_training_cluster'],independent=r['phase04d_independent'],family_basis='PIP功能类别与SDR460A对照、B32域；构建体未逐残基重测'))
 ga=c['PF05368_pass']=='True';b=c['B32_pass']=='True'
 refs.append(dict(id=k,role=r['role'],label=r['functional_label'],sequence_sha256=digest(seq),B32=b,PF05368=ga,coverage=c['PF05368_coverage'],A=c['architecture_pass']=='True',B=ga and b and float(c['PF05368_coverage'])>=.6,C=True,scope='仅架构门；C无筛选'))
save('SDR460A_Architecture_Audit.tsv',audit);save('data/PIP_papers.tsv',literature);save('data/architecture_panel.tsv',refs)
for label,data in [('loci',audit)]+[(lab,[x for x in refs if x['label']==lab]) for lab in ['PIP','non_PIP','unlabelled']]:
 print(label,len(data),{key:sum(x[key] for x in data) for key in (['A_arch','B_arch'] if label=='loci' else ['PF05368'])+['A','B','C','B32']})
print(collections.Counter(x['n'] for x in audit))
