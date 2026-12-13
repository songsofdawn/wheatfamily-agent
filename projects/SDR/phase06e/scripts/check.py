"""核对历史记录与关联键。只汇总保存的抽样、模型和树。"""
from history import *
import Bio,numpy as np,gzip,ast,itertools
from Bio import Phylo
from statistics import median,mean
D=S/'phase06d'
C=S/'phase06c'
U=S/'phase06c_s'
V=S/'phase05e/revision'
Y=V/'supplement/revision'
A=S/'phase06a'
F=['SDR'+s for s in ['114C','117E','119C','368C']]
def read(p):return list(rows(p))
def total(t,k):return sum(int(r[k]) for r in t)
def check():
    assert sys.flags.optimize==0
    tests=[]
    def ok(name,actual,expected):
        assert actual==expected,(name,actual,expected)
        tests.append([name,str(actual),'通过'])
    catalog=read(S/'phase03b2/integration/Triticeae_SDR_gene_catalog.tsv')
    k=lambda r:(r['species_id'],r['assembly_version'],r['gene_id'])
    ok('候选基因座及暂定数',(len(set(map(k,catalog))),sum(r['provisional_accepted']=='True' for r in catalog)),(5291,2547))
    sets=[]
    for col,totals in zip(['strict_comparison','provisional_accepted'],[[111,142,45,18],[145,171,51,26]]):
        t=[r for r in read(S/f'phase03b2/datasets/{col}_set.tsv') if r['SDR_family'] in F]
        ok(col,[sum(r['SDR_family']==f for r in t) for f in F],totals)
        assert set(map(k,t))=={k(r) for r in catalog if r[col]=='True' and r['SDR_family'] in F}
        sets.append({r['gene_id']:r for r in t})
    s,p=sets
    ok('原始ID在本四族内唯一，严格嵌套',(len(s),len(p),s.keys()<p.keys()),(316,393,True))
    b=read(S/'phase05b/expansion/locus_features.tsv')
    assert {k(r) for r in b}==set(map(k,s.values()))
    ok('转录模型与树蛋白差异',(total(b,'official_transcript_count'),sum(r['tree_sequence_sha256']!=r['evidence_sequence_sha256'] for r in b)),(784,56))
    for field,target in [('evidence_exon_count',[5,10,6,1]),('evidence_protein_aa',[308,498,351,290.5])]:
        ok(field,[median(int(r[field]) for r in b if r['SDR_family']==f) for f in F],target)
    ok('03C树情景',sum(r['status']=='estimated' for r in rows(S/'phase03c/scenario_summary.tsv')),15)
    edge=read(Y/'edge_interpretation.tsv')
    local=[r for r in edge if r['revised_class']=='local']
    formal=[r for r in local if r['formal_rate']=='True']
    ok('边、局部、局部涉及座、簇、合格及涉及簇',(len(edge),len(local),len({r[z] for r in local for z in ('gene_a','gene_b')}),len({r['local_cluster'] for r in local}),len(formal),len({r['local_cluster'] for r in formal})),(125,123,117,44,54,31))
    ok('两批率筛选',[list(r.values())[1:] for r in rows(Y/'rate_flow.tsv')],[['394','380','336','288','0'],['125','117','112','56','58']])
    ok('完整组与三元组交集',sum(r['same_set']=='True' for r in rows(Y/'triad_crosswalk.tsv')),10)
    ex=read(S/'phase05d/final_analysis/expression_matrix.tsv')
    mat=np.array([list(x.values())[5:] for x in ex],dtype=float)
    ok('表达矩阵、零值、达阈值基因',(mat.shape,int((mat==0).sum()),int((mat.max(axis=1)>=1).sum())),((95,15),409,85))
    dom=read(Y/'dual_domains.tsv')
    ok('双命中、双覆盖及严格覆盖',(len(dom),total(dom,'family_architecture_pass'),total([x for x in dom if x['in_S']=='True'],'family_architecture_pass')),(157,156,142))
    ok('Dvorak区块',[r['block'] for r in rows(A/'literature/Dvorak_S1.tsv') if r['transcript']=='TRIDC4AG058480.5'],['7'])
    shi=[r for r in rows(A/'prior_FAR_gene_crosswalk.tsv') if r['direction']=='Shi_to_current']
    ok('Shi名称与无源记录',(len({r['old'] for r in shi}),sum(r['status']=='SOURCE_UNAVAILABLE' for r in shi)),(41,41))
    op={};n=0;pro=set();chrom=Counter()
    for r in rows(D/'Opportunity_Set.tsv'):
        n+=1
        key=(r['sp'],r['chr'])
        chrom[key]+=1
        assert int(r['rank'])==chrom[key]
        g=r['gene']
        if r['provisional']!='-':
            assert p[g]['SDR_family']==r['provisional'] and p[g]['species_id']==r['sp']
            pro.add(g)
        if r['strict']!='-':
            assert s[g]['SDR_family']==r['strict'] and s[g]['species_id']==r['sp']
            op[g]=r
    ok('机会座、染色体、可定位严格及核心暂定',(n,len(chrom),len(op),len(pro)),(375806,77,306,381))
    assert p.keys()-pro=={r['gene'] for r in rows(D/'data/unplaced.tsv')}
    points={g:r for g,r in op.items() if r['strict']==F[0]}
    edges={frozenset([x,y]) for (x,i),(y,j) in itertools.combinations(points.items(),2) if (i['sp'],i['chr'])==(j['sp'],j['chr']) and 1<=abs(int(i['rank'])-int(j['rank']))<=10}
    assert edges=={frozenset(r[z].split('|')[-1] for z in ('gene_a','gene_b')) for r in local if r['family']==F[0]}
    incident=set.union(*(set(e) for e in edges))
    ok('114C定位、第2群、边与伙伴座',(len(points),sum(i['group']=='2' for i in points.values()),len(edges),len(incident)),(110,78,79,55))
    key=lambda r:r['family']+r['mode']+r['stat']
    results=read(D/'Spatial_Null_Model_Results.tsv')
    draws=np.load(D/'data/main_draws.npz')
    adj={key(r):float(r['holm']) for r in rows(D/'Multiple_Testing_Results.tsv')}
    mx=0
    for j,r in enumerate(sorted(results,key=lambda r:float(r['p']))):
        a=draws[key(r)]
        assert len(a)==99999 and abs(float(r['mean'])-a.mean()/int(r['n']))<1e-10
        tail=(1+int((a>=int(r['num'])).sum()))/100000
        mx=min(1,max(mx,(32-j)*tail))
        assert abs(tail-float(r['p']))<1e-10 and abs(mx-adj[key(r)])<1e-10
    ok('主检验数、通过数、两项Holm',(len(results),sum(v<.05 for v in adj.values()),adj['SDR114CA2'],adj['SDR114CBpartner']),(32,9,.00032,.00032))
    ok('主模型百分比及倍数',[(round(100*float(r['obs']),2),round(100*float(r['mean']),2),round(float(r['ratio']),2)) for r in results if key(r) in ('SDR114CA2','SDR114CBpartner')],[(70.91,18.08,3.92),(50.,9.73,5.14)])
    rob=read(D/'Robustness_Analysis.tsv')
    ok('双模型情景',len({r['scenario'] for r in rob}),41)
    assert len({(r['scenario'],r['mode']) for r in rob})==len(rob)==82
    ok('并列前三簇剔除',Counter((r['mode'],r['num'],r['n']) for r in rob if r['scenario'].startswith('top_')),{('A','62','94'):6,('B','39','94'):6})
    ef={(r['gene'],r['mode']):float(r['delta']) for r in rows(D/'data/effects.tsv')}
    blocks=read(D/'Ancestral_Block_Registry.tsv')
    values=[]
    for r in rows(D/'data/block_bootstrap.tsv'):
        if r['stratum']!='ALL':continue
        groups=[x['members'].split(';') for x in blocks if x['mapping']==r['mapping']]
        assert sum(map(len,groups))==110 and set(sum(groups,[]))==points.keys()
        delta=mean(mean(ef[g,r['mode']] for g in group) for group in groups)
        assert abs(delta-float(r['delta']))<1e-10 and r['iterations']=='2000'
        values.append([len(groups),r['mode'],*[round(100*float(r[c]),2) for c in ('delta','low','high')]])
    ok('整块等权复算及历史95%区间',values,[[72,'A',37.4,26.05,48.55],[72,'B',19.24,10.53,28.72],[43,'A',33.25,18.83,47.77],[43,'B',16.9,7.75,27.93],[14,'A',17.81,-3.46,44.59],[14,'B',10.76,-.96,25.66]])
    loci={r['gene']:r for r in rows(D/'Cluster_Locus_Registry.tsv')}
    junction=read(D/'data/junctions.tsv')
    assert set(loci)==incident
    ok('簇数、跨度含N、接头及含N',(len({r['cluster'] for r in loci.values()}),sum(int(r['N'])>0 for r in loci.values()),len(junction),sum(int(r['N'])>0 for r in junction)),(17,5,38,14))
    micro=[r for r in rows(D/'Cluster_Microsynteny.tsv') if r['accepted']=='True']
    ok('可用邻域及Tu竞争', (len(micro),[(r['partners_a'],r['partners_b'],r['non_SDR_L'],r['non_SDR_R']) for r in micro if r['a'].endswith('0902900') and r['b'] in ['TuG1812G0200004204.01','TuG1812G0200004205.01']]),(853,[('6','5','4','4')]*2))
    tips={r['tip']:r for r in rows(D/'trees/tips.tsv')}
    core={x for x,r in tips.items() if r['focal']=='True'}
    assert {tips[x]['gene'] for x in core}=={g for g,i in points.items() if i['group']=='2'}
    copies=read(D/'data/copy_order.tsv')
    groups={c:{r['tip'] for r in copies if r['copy']==c} for c in ['I','II']}
    assert all(tips[r['tip']]['gene']==r['gene'] for r in copies)
    ok('两组严格叶及亚基因组',[(len(v),''.join(sorted({tips[x]['sub'] for x in v}))) for v in groups.values()],[(11,'ABDHR'),(8,'ABHR')])
    splitlog=[]
    for tr,size in zip(['main','codon','iso','extended'],[78,78,116,114]):
        tree=Phylo.read(D/f'trees/{tr}.treefile','newick')
        names={x.name for x in tree.get_terminals()}
        assert core<=names and len(names)==size==tree.count_terminals()
        for c,target in groups.items():
            sides=[]
            for cl in tree.get_nonterminals():
                sub={i.name for i in cl.get_terminals()}
                for side in (sub,names-sub):
                    if side&core==target:sides.append((cl.confidence,side))
            conf,side=max(sides,key=lambda x:x[0])
            ok(tr+'分裂'+c,int(conf),99 if c=='II' and tr in ['main','extended'] else 100)
            splitlog.append([tr,c,size,int(conf),','.join(sorted(target)),','.join(tips[x]['gene'] for x in sorted(target)),','.join(sorted(side-core)) or '-'])
    table('logs/splits.tsv','tree copy tree_n support strict_tips strict_genes other_tips',splitlog)
    pairs=read(D/'data/order_pairs.tsv')
    for r in pairs:
        x,y=[loci[r[c]] for c in groups]
        assert x['cluster']==y['cluster'] and (int(x['left'])>int(y['left']))==(r['orientation']=='inverted')
        assert all(r[c] in {tips[t]['gene'] for t in groups[c]} for c in groups)
    ok('方向核对',sorted(r['material']+r['chrom'] for r in pairs),sorted('Hv2H Sc2R Tu2 Ta2A Ta2B Td2A Td2B Tdic2A'.split()))
    iso=[x for x in rows(D/'data/iso_pairs.tsv') if x['query'].startswith('T074') and x['partner']=='T049']
    ok('4205与0903600异构体差异',[(x['query'],len(ast.literal_eval(x['differences'])),x['coding_mismatches']) for x in iso],[('T074',12,'NA'),('T074x1',0,'1')])
    rec=read(D/'Gene_Tree_Reconciliation.tsv')
    ok('协调数及复制候选范围',(len(rec),*[sorted({int(x['duplication_nodes']) for x in rec if x['tree']==t}) for t in ['main','codon']]),(68,[10,11],[10,11,12]))
    with gzip.open(D/'cache/long.Protein.faa.gz','rb') as f:ok('长穗山羊草蛋白',sum(l.startswith(b'>') for l in f),37152)
    long=[r for r in rows(D/'data/long_hmm.tsv') if r['passed']=='True']
    ok('B10座及Chr02', (len({r['gene'] for r in long}),len({r['gene'] for r in long if r['chrom']=='Chr02'})),(10,7))
    ok('Jagger逐座相位和翻译',len({r['protein'] for r in rows(D/'data/Jagger_DNA.tsv') if r['phase']==r['translation']=='True' and r['N']==r['internal_stop']=='0'}),7)
    ok('Jagger左右锚',dict(Counter(x['side_a'] for x in rows(D/'data/holdout_anchors.tsv') if x['material']=='jag')),{'-1':13,'1':18})
    ok('两额外材料局部座去重',[len({x['gene'] for x in rows(D/'data/holdout_members.tsv') if x['material']==mat}) for mat in ['long','jag']],[3,7])
    m=[r for r in rows(C/'Evidence_Grade_Matrix.tsv') if r['family']==F[3]]
    six={r['gene'] for r in m}
    two={r['gene'] for r in m if r['assembly_scenario']=='True'}
    assert len(six)==6 and six<=p.keys()-s.keys() and len(two)==2
    assert all(r['L3']=='TRANSCRIPT_UNRESOLVED' and r['L5']=='NO_DIRECT_EVIDENCE' and r['L4']=='PASS' for r in m)
    ok('候选完整性和第二算法一致',sum(r['gene'] in six and r['same_06A']==r['complete']=='True' for r in rows(C/'Independent_ORF_Validation.tsv')),6)
    ok('同材料v6跨度',{r['gene']:r['span'] for r in rows(C/'data/AL8_v6.tsv')},{'AET2Gv20730300':'2471','AET5Gv20030600':'885'})
    counts=read(C/'Family_Count_Sensitivity.tsv')
    base368={g for g,r in s.items() if r['SDR_family']==F[3]}
    assert {frozenset(r['members'].split(',')) for r in counts}==set(map(frozenset,[base368,base368|two,base368|six,{g for g,r in p.items() if r['SDR_family']==F[3]}]))
    ok('情景及占用材料',sorted((int(r['SDR368C']),int(r['four_families']),int(r['occupied'])) for r in counts),[(18,316,5),(20,318,6),(24,322,7),(26,393,7)])
    z=read(U/'Offset_Pattern_Recheck.tsv')
    ok('偏移分母与点',[len(z)]+[total(z,i) for i in 'models segments unique_hits dedup_segments dots'.split()],[36,87,448,401,239,996])
    for i in ['pass_mode','dedup_mode']:ok(i,dict(Counter(r[i] for r in z)),{'True':29,'False':5,'NA':2})
    ok('同向等距',[r['pass_mode'] for r in z if r['same_direction_equal']=='True'],['True']*28)
    cds=read(U/'Independent_CDS_Extraction.tsv')
    ok('发布记录、内部终止与字符对应',(len(cds),total(cds,'internal_stop'),all(x['internal_stop']==x['dots'] and x['translated_matches']=='True' for x in cds)),(87,996,True))
    cache=read(U/'Transcript_Followup.tsv')
    ok('2B样本和缓存端数',(len({x['run'] for x in cache}),len(cache),total(cache,'screened')),(8,10,2849511))
    rna=read(U/'data/RNA_segments.tsv')
    ok('2B首83、首段、J1、J2竞争',(total(rna,'first83'),any(r['left0']=='83' and r['right0']=='184' and r['specific']=='True' for r in rna),sorted(int(r['left0']) for r in rna if r['J1']==r['specific']=='True'),[(r['rivals'],r['specific']) for r in rna if r['J2']=='True']),(0,True,[237,280],[('TRIDC2AG047110','False')]))
    arch=read(C/'SDR460A_Architecture_Audit.tsv')
    pip=[r for r in rows(C/'data/architecture_panel.tsv') if r['label']=='PIP']
    ok('460A及PIP',[len(arch),*[sum(r[k]=='True' for r in arch) for k in 'ABC'],len(pip),*[sum(r[k]=='True' for r in pip) for k in 'AB']],[122,0,98,105,6,0,6])
    table('logs/checks.tsv','check result status',tests)
    print('核验通过',len(tests))
if __name__=='__main__':check()
