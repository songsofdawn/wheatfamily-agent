from base import *
sys.path[:0]=[str((S/f'phase03b{i}').resolve()) for i in [1,2]]
import screen_species as screen06
import classify_species as cs
import integrate as it
folder=(C/'replay').resolve();folder.mkdir(exist_ok=True)
out=(P/'search').resolve()
cand=fasta(P/'data/reconstructed.faa');w=fasta(C/'windows.fa')
old={k:trans(cds(k,ast.literal_eval(pilot[k]['CDS_coords']),w[k])).removesuffix('*') for k in cand}
prots={**cand,**{'old_'+k:v for k,v in old.items()},**{pilot[k]['Ta']:fasta(F/'Ta.faa')[pilot[k]['Ta']] for k in cand}}
if '--search' in sys.argv:
 screen06.hmm_search(prots,folder,list(screen06.table(screen06.OUT/'config/hmm_model_policy.tsv')))
 screen06.blast_search(prots,folder)
pf,meta,models,hits,far,family,legacy,positive,negative,other=cs.read_search(folder,out)
hard={r['panel_id']:r['protein_name'] for r in cs.table(cs.OUT/'../phase02c/benchmark/hard_negative_panel.tsv')}
oldiso={x['protein_id']:x for x in rows(S/'phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv') if x['gene_id'] in cand}
checks={x['gene']:x for x in rows(P/'Independent_ORF_Validation.tsv')}
result=[]
for pid,v in prots.items():
 if pid not in cand and not pid.startswith('old_'):continue
 k=pid.removeprefix('old_');base=core[k];orig=oldiso[pilot[k]['protein']]
 dom,fam,pos,neg,sup=[[x for x in a if x['protein_id']==pid] for a in [hits+far,family,positive,negative,other]]
 r=cs.classify_protein(v,dom,fam,pos+neg,pf,{m:x['family'] for m,x in models.items()},meta,cs.RULES)
 r.update(protein_id=pid,translation_status='agrees_after_terminal_stop_normalization',phylogeny_status='NA',phylogeny_family='NA',improved_combined=r['status'] in cs.ADMITTED,improved_phylogeny=r['status'] in cs.ADMITTED,v03_family_evidence=r['family_evidence'])
 best=max(pos,key=lambda h:(h['bitscore'],-h['evalue'],h['query_id']),default={})
 peaks=cs.hit_family(pos,meta);top=max((h['bitscore'] for h in peaks.values()),default=0)
 r['near_reference_families']=cs.joined(f for f,h in peaks.items() if h['bitscore']>=top-cs.RULES['homology_score_margin'])
 r['c_calibrated_models']=cs.joined(sorted({h['model'] for h in fam if h['passed'] and models[h['model']]['phase02c_status']=='separated_in_development'}))
 r['supplemental_negative_dominant'],r['supplemental_competitor_domain'],r['supplemental_negative_clear_review']=cs.supplement(dom,sup,pos,r['status'] in cs.ADMITTED or r['core_pfam']!='NA' or r['broad_pfam']!='NA' or r['accepted_family_hmms']!='NA' or any(cs.homology(h) for h in pos),hard)
 r['model_integrity'],r['model_flags'],r['model_warning']=cs.integrity(v,r,dom,best,pf)
 r.update(cs.decision(r));r['family_confidence'],pot=cs.family_detail(r,models,meta)
 r['hypothesis_family_labels']=cs.joined(sorted(pot))
 r.update(core_domain_passed=any(d['passed'] and d['hmm_coverage']>=cs.RULES['core_hmm_coverage'] and pf.get(cs.pfam_id(d),{}).get('role')=='core' for d in dom),far_pair=r['far_architecture'],cds_integrity=('complete' if checks[k]['complete']=='True' else 'incomplete') if pid==k else orig['cds_integrity'],protein_has_internal_stop='*' in v,uncertain_residues=len([a for a in v if a not in 'ACDEFGHIKLMNPQRSTVWY']))
 loc=dict(audited_identity_status=r['identity_status'],family_confidence=r['family_confidence'],isoform_conflict=base['isoform_conflict']=='True' or base['SDR_family']!=r['family_call'],family_competition=base['family_competition']=='True' or len(pot)>1,non_SDR_conflict=base['non_SDR_conflict']=='True' or cs.present(r['competing_pfam']) or r['supplemental_negative_dominant'])
 reason=it.strict_reasons(loc,r)
 result.append(dict(gene=k,model='candidate' if pid==k else 'original',aa=len(v),sequence_sha256=digest(v),frozen_identity=base['audited_identity_status'],frozen_family=base['SDR_family'],frozen_confidence=base['family_confidence'],frozen_exclusion=pilot[k]['exclude'],**loc,family=r['family_call'],hypotheses=r['hypothesis_family_labels'],positive=r['positive_query'],qualified={f:h['bitscore'] for f,h in peaks.items()},negative_hits=len(neg),supplemental_hits=len(sup),competing_pfam=r['competing_pfam'],HMM_pass=';'.join('%s/%s:%.5f:%.2f'%(h['model'],models[h['model']]['family'],h['hmm_coverage'],h['domain_bits']) for h in fam if h['passed']) or 'NA',Pfam_GA=';'.join('%s:%d-%d:%.5f'%(h['model'],h['protein_from'],h['protein_to'],h['hmm_coverage']) for h in dom if h['passed']) or 'NA',**{a:r[a] for a in ['core_domain_passed','far_pair','model_integrity','model_flags','cds_integrity','protein_has_internal_stop','uncertain_residues']},strict_pass=not reason,exclusion=cs.joined(reason),official_change=False))
 print(pid,r['identity_status'],r['family_call'],r['family_confidence'],reason)
save('Frozen_Rule_Replay.tsv',result)
