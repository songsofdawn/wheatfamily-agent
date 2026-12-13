from spatial import *
deltas=rows(V/'Evidence_Grade_Matrix.tsv');out=[]
for scenario,subset in [('assembly_06C',{x['gene'] for x in deltas if x['assembly_scenario']=='True'}),('all_06C',{x['gene'] for x in deltas if x['L4']=='PASS'})]:
 for f in families:
  add=[x for x in subset if core[x]['SDR_family']==f]
  if not add:
   for row in rows(P/'Spatial_Null_Model_Results.tsv'):
    if row['family']==f and row['stat'] in ('partner','2'):out.append(dict(scenario=scenario,mode=row['mode'],family=f,added='-',n=row['n'],num=row['num'],obs=row['obs'],mean=row['mean'],p=row['p'],draws=row['draws'],seed=row['seed']))
   continue
  tags=labels==f
  for x in add:tags[idx[x]]=True
  for m in 'AB':
   run(scenario,f,cfg['sensitivity'],m,tags=tags)
   row=rob[-1];out.append(dict(scenario=scenario,mode=m,family=f,added=','.join(sorted(add)),n=row['n'],num=row['num'],obs=row['obs'],mean=row['mean'],p=row['p'],draws=row['draws'],seed=row['seed']))
save('data/candidate_scenarios.tsv',out)
save('data/scenario_strata.tsv',cellsout)
# 解析期望及近邻独立双循环
stat=rows(P/'Spatial_Null_Model_Results.tsv')
cross=[]
for f in families:
 t=np.flatnonzero(labels==f)
 pairs={(min(ids[i],ids[j]),max(ids[i],ids[j])) for i,j in itertools.combinations(t,2) if chrom[i]==chrom[j] and abs(ranks[i]-ranks[j])<=10}
 if f==families[0]:
  historical={(x['first'].split('|')[1],x['second'].split('|')[1]) for x in rows(A/'audits/local_recheck.tsv')}
  assert pairs=={tuple(sorted(p)) for p in historical}
 b=next(x for x in stat if x['family']==f and x['mode']=='B')
 assert len(pairs)==int(b['edges']) and len(set(itertools.chain(*pairs)))==int(b['num'])
 for i in range(1,8):
  a=next(x for x in stat if x['family']==f and x['stat']==str(i))
  mu=var=0
  for pool,tg in strata('A',labels==f,q>0,True,'pilot',f):
   N=len(pool);n=len(tg);p=np.mean(groups[pool]==i);mu+=n*p;var+=n*p*(1-p)*(N-n)/(N-1)
  sd=(var/cfg['N'])**.5
  cross.append(dict(family=f,group=i,exact_E=mu/len(t),draw_mean=a['mean'],mc_z=(float(a['mean'])*len(t)-mu)/sd,edges=len(pairs)))
save('validation/analytical.tsv',cross)
for f in (P/'logs').glob('*.mafft'):
 f.write_text(f.read_text(encoding='utf8').replace(str(Path.cwd())+'\\',''),encoding='utf8')
refs=[]
for f in sorted(C.glob('ep*')):
 try:res=json.loads(f.read_bytes())
 except ValueError:continue
 refs.append(dict(receipt=f.name,query=res['request']['queryString'],hits=res['hitCount'],items='|'.join(x.get('doi',x.get('id','NA')) for x in res['resultList']['result']) or 'NA'))
save('data/queries.tsv',refs)
print('最大模拟标准差倍数',max(abs(r['mc_z']) for r in cross))

