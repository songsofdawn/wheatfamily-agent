from common import *
import zipfile
from xml.etree.ElementTree import fromstring
def js(f):return json.load(open(C/f,encoding='utf8'))
batches='initial target retry metadata extra aet6 links comparison related controls far_more archive unisave catalog'.split()
log=[x for b in batches for x in rows(P/f'logs/{b}.tsv')]
save('resources/access.tsv',log)
save('prior_FAR_source_manifest.tsv',[x for x in log if x['file'].startswith(('shi','aet','far','sraShi','nov','new4','oldfat','chai','M8','R7','more')) or re.fullmatch('s[1-7]',x['file'])])
old=rows(P/'prior_FAR_gene_crosswalk.tsv')
for x in old:
 if x['direction']=='Shi_to_current':
  k=x['old'][5:]
  x['functional']=('图2星标前人报道' if k in '11-B 2-D 9-D 7-D 7-A 16-D 4-B 18-D'.split() else '图2未见星标')+('，图3B表达核对' if k in '7-B 18-A 8-B 1-D 11-B 7-D'.split() else '')+'，无逐名构建体交叉键'
save('prior_FAR_gene_crosswalk.tsv',old)
stat=rows(P/'prior_FAR_mapping_summary.tsv')[:2]
for s in ['Ta','Aet']:
 part=[x for x in rows(P/'pilot/legacy_summary.tsv') if x['ref']==s]
 stat.append({k:s+'_published_to_current' if k=='scope' else len(part) if k=='n' else sum(x['status']==k for x in part) for k in stat[0]})
save('prior_FAR_mapping_summary.tsv',stat)
resources=rows(P/'resources/external.tsv')
refs=rows('database/metadata/genome_manifest.tsv')
papers=[]
for i in range(11):
 d=js('doi'+str(i))['message'];papers.append(dict(doi=d['DOI'],title=' '.join(re.sub('<.*?>','',d['title'][0]).split()),url=d['URL'],receipt='doi'+str(i)))
save('literature/catalog_doi.tsv',papers)
for i,s in enumerate(['Ta','Td','Tdic','Tu','Aet','Hv','Sc']):
 g=gen[s];files=[x for x in refs if x['species_id']==s and x['file_type'] in g['files']]
 resources.append(dict(zip(resources[0],[s,g['scientific_name'],g['cultivar'],g['common_name'],g['assembly_accession'],g['assembly_name'],g['annotation_version'],'Ensembl Plants 63',papers[i]['doi'],'是',*['本地已验收']*4,'五个压缩文件合计 '+str(sum(int(x['observed_size_bytes']) for x in files))+' B',next(x['download_url'] for x in files if x['file_type']=='protein'),'依原始来源，未核再分发','单参考，版本固定', ['当前双座','AABB对照','断点与模型','A侧极化','D侧极化','外群','外群'][i],1])))
for f in js('zen')['files']:
 if not f['key'].endswith('.genome.fa.gz'):continue
 v=f['key'].split('.')[0];ann=next((x for x in js('zen')['files'] if x['key']==v+'.HC.gff3'),None)
 resources.append(dict(zip(resources[0],[v,'Triticum turgidum 广义四倍体',v,'亚种见原文材料表','未分配到单组装，项目PRJCA043839','Zenodo 18466338（概念18466336）','HC','Zenodo','10.1038/s41588-026-02678-9','文献染色体级','未单列','未单列','清单' if ann else '待核','清单',str(f['size'])+' B DNA.gz，GFF '+(str(ann['size'])+' B' if ann else '待核'),f['links']['self'],'CC BY 4.0','未下载，不视为独立重复','跨四倍体材料或同材料复核',2 if v in ['Kronos','Zavitan'] else 3])))
save('Reference_Resource_Manifest.tsv',resources)
save('resources/zenodo_files.tsv',[dict(record=j,name=x['key'],size=x['size'],checksum=x['checksum'],url=x['links']['self']) for j in ['zen','zav'] for x in js(j)['files']])
for f in ['nov1','nov2','nov3','nov4','new4A','shi17']:
 d=js(f);print(d['request']['queryString'],d['hitCount'])
seqs=rows(P/'pilot/legacy_summary.tsv')
print('B12近簇警示',[x['name'] for x in seqs if x['max_B12_seed_ID_75']!='NA' and float(x['max_B12_seed_ID_75'])>=70])
print('资源',len(resources),'外部请求',len(log))
u=rows(P/'audits/SDR460A.tsv')
sources=sorted(set(x['hmm_sources'].split(';')[0] for x in u))
raw=collections.defaultdict(list)
for f in sources:
 with open(f,encoding='utf-8-sig') as fh:
  for r in csv.DictReader(fh,delimiter='\t'):
   if r['model']=='B32':raw[r['protein_id']].append(r)
save('validation/hmm_inputs.tsv',[dict(path=f,bytes=Path(f).stat().st_size,sha256=sha(f)) for f in sources])
for x in u:
 hits=raw[x['protein_id']] or raw[x['shared_search_id']]
 assert hits,x['protein_id']
 best=max(hits,key=lambda y:float(y['domain_bits']))
 for k in ['hmm_from','hmm_to','hmm_coverage','sequence_bits','domain_bits','model_length','protein_length','sequence_evalue']:
  x['B32_'+k]=best[k]
 x['frozen_B32_pass']=any(y['passed']=='True' for y in hits)
save('audits/SDR460A.tsv',u)
print('冻结B32',collections.Counter(x['frozen_B32_pass'] for x in u))
print('投影以外',[(x['gene'],x['status']) for x in rows(P/'Annotation_Recovery_Pilot.tsv') if x['species']=='Aet'])
print('分组',collections.Counter(x['family'] for x in rows(P/'Annotation_Recovery_Pilot.tsv')))
print('复核',[(x['name'],x['top_gene']) for x in seqs if x['status']=='EXACT_UNIQUE'])
print('两蛋白首位差异')
for x in rows(P/'Annotation_Recovery_Pilot.tsv'):
 if x['translation_exact']=='False':
  k=x['gene'];pep=dict(fa(C/'Tdic.faa'))[k];cds=dict(fa(C/'Tdic.cds'))[k]
  print(k,cds[:3],str(Seq(cds).translate()).rstrip('*')[1:]==pep[1:])
print('第2群',sum(x['chrom'].startswith('2') for x in rows(P/'pilot/ranks.tsv')))
print('材料',collections.Counter(x['tier'] for x in resources))
