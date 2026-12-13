from base import *
def by(file):return {x['gene']:x for x in rows(P/(file+'.tsv'))}
cross=by('Assembly_Crosswalk');tx=by('data/transcript_summary');test=by('Independent_ORF_Validation')
rp={x['gene']:x for x in rows(P/'Frozen_Rule_Replay.tsv') if x['model']=='candidate'}
state=[];grade=[];accepted=[];differences={
'TRIDC2AG047110':'旧163 aa为长模型后缀，9条官方编码异构体记录含不同首段；短长可共存',
'TRIDC2BG049700':'同框上游增加282 nt；旧连接已存在，延长区部分转录，真实起点未定',
'TRIDC2AG041230':'首端内移114 nt且首段末端提前39 nt，保留其余五段；供体选择未定',
'TRIDC2AG051180':'首段上游增加249 nt，末段起始内移3 nt；新GTF有同形模型，DNA未核',
'TRIDC3AG001530':'起点内移3 nt并跳过旧第6段162 nt；跨版反向且缺一侧锚，不能排除错配'}
for k,x in pilot.items():
 a=cross[k];r=test.get(k,{});u=tx.get(k,{});t=rp.get(k,{})
 ok=r.get('complete')=='True';l2=a['L2']=='SUPPORTED';l4=t.get('strict_pass')=='True'
 if k in main and r['same_06A']=='True' and ok and l2 and l4:accepted.append(k)
 l1='SUPPORTED' if ok and k in main else 'EXPLORATORY' if ok else 'NOT_TESTED'
 grade.append(dict(gene=k,family=x['family'],L0='SUPPORTED',L1=l1,L2=a['L2'],L3=u.get('grade','NOT_TESTED'),L4=('PASS' if l4 else 'FAIL') if t else 'NOT_TESTED',L5='NO_DIRECT_EVIDENCE',specific_spots=u.get('spot_ids','NA'),assembly_scenario=k in accepted,official_change=False))
 diff=differences.get(k,'候选为旧CDS内部ATG，首端内移'+r.get('shift_nt','')+' nt；非典型起始仍可能' if ok else '未独立重建')
 state.append(dict(gene=k,family=x['family'],species=x['species'],prior=x['status'],original=x['protein'],excluded=x['exclude'],old_start=x['start'],old_aa=x['aa'],gene_N=x['N_gene'],window_N=x['N_window'],ref=x['Ta'],new_models=a['models'],new_GTF_same=a['same_structure'],L2=a['L2'],RNA=u.get('grade','NOT_TESTED'),spots=u.get('spot_ids','NA'),alternative_aa=r.get('aa','NA'),difference=diff,L4=grade[-1]['L4'],classification='ASSEMBLY_SUPPORTED_ORF' if k in accepted else 'PARTIAL_RNA_ORF' if u.get('added_nt_covered','0')!='0' else 'CANDIDATE_ORF' if ok else 'ASSEMBLY_UNCERTAIN' if x['N_gene']!='0' else 'UNRESOLVED',competing='起始选择、异构体共存或同源引导偏倚' if ok else '跨度含N，结构缺失与组装缺口待分' if int(x['N_gene']) else '家族或结构边界、异构体、真实变异仍待区分',revision='仅列未来基因组候选层，待转录验证' if k in accepted else '待复核'))
save('Evidence_Grade_Matrix.tsv',grade);save('Annotation_Recovery_Classification.tsv',state)
sc=[]
for label,data,add in [('strict',strict,[]),('provisional',list(core.values()),[]),('assembly_supported',strict,accepted),('all_six_upper',strict,list(main))]:
 ids=[x['gene_id'] for x in data if x['SDR_family']=='SDR368C']+add
 counts=collections.Counter(core[k]['species_id'] for k in ids)
 sc.append(dict(scenario=label,**{s:counts[s] for s in ['Ta','Td','Tdic','Tu','Aet','Hv','Sc']},occupied=len(counts),SDR368C=len(ids),four_families=len(data)+len(add),added=','.join(add) or 'NA',members=','.join(ids),official=not add))
save('Family_Count_Sensitivity.tsv',sc)
print(collections.Counter(x['classification'] for x in state))


