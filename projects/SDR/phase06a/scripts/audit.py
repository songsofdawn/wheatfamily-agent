from common import *
from openpyxl import load_workbook
from pypdf import PdfReader
import zipfile
a=rows(S/'phase04/04B/SDR460A_member_audit.tsv')
iso={x['protein_id']:x for x in rows(S/'phase04/04B/all_locus_isoform_evidence.tsv')}
cat=rows(S/'phase03b2/integration/Triticeae_SDR_gene_catalog.tsv')
assert len(cat)==5291 and len(allp)==2547 and len(core)==393 and len(strict)==316
assert len(a)==122
flow=[]
for fam in sorted(set(x['SDR_family'] for x in cat)):
 part=[x for x in allp if x['SDR_family']==fam]
 refs=sorted({x['species_id'] for x in part if x['family_confidence']=='formal_supported' and x['audited_identity_status']=='high_confidence'})
 reasons=collections.Counter(t for x in part if x['strict_comparison']=='False' for t in members[x['gene_id']]['strict_exclusion_reasons'].split(';'))
 ns=sum(x['strict_comparison']=='True' for x in part)
 flow.append(dict(family=fam,catalog=sum(x['SDR_family']==fam for x in cat),provisional=len(part),refs_high_formal=','.join(refs) or 'NA',n_refs=len(refs),strict=ns,failed=len(part)-ns,overlapping_reasons=json.dumps(reasons),gate='入选' if len(refs)==7 and ns else '无严格座' if len(refs)==7 else '未满足七参考高置信正式家族支持'))
save('audits/selection.tsv',flow)
print('七参考',[(x['family'],x['strict']) for x in flow if x['n_refs']==7])
bygene={x['gene_id']:x for x in allp}
out=[]
for x in a:
 k=x['gene_id'];y=iso[x['frozen_evidence_protein']];assert y['gene_id']==k and y['core_domain_passed']==y['far_pair']=='False'
 assert x['frozen_strict_exclusion_reasons']==members[k]['strict_exclusion_reasons']
 out.append(dict(gene=k,tree_protein=x['protein_id'],n_exclusions=1+x['frozen_strict_exclusion_reasons'].count(';'),exclusions=x['frozen_strict_exclusion_reasons'],competition=bygene[k]['family_competition'],isoforms=bygene[k]['isoform_count'],independent='未取得座特异独立序列，家族参照不解决本座',**y))
save('audits/SDR460A.tsv',out)
print('异构体不同',sum(x['tree_protein']!=x['protein_id'] for x in out))
for i in range(1,4):
 f=C/f'aws{i}';md=hashlib.md5(f.read_bytes()).hexdigest();assert md in (C/'dvorak.xml').read_text(encoding='utf8')
w=load_workbook((C/'aws2').open('rb'));sh=w.worksheets[0]
blocks=[]
for i,r in enumerate(sh.iter_rows(min_row=3),3):
 if r[5].value==7 or i==3380:
  blocks.append(dict(sheet_row=i,number=r[0].value,chrom=r[1].value,transcript=r[2].value,start=r[3].value,end=r[4].value,block=r[5].value,Aet4D=r[9].value or 'NA',Aet7D=r[12].value or 'NA',M_fill=r[12].fill.fgColor.value))
assert sh['C3486'].value=='TRIDC4AG058480.5' and sh['F3486'].value==7
save('literature/Dvorak_S1.tsv',blocks)
print('S1行数与首尾',len(blocks),blocks[1],blocks[-1])
print('与长度匹配记录',[x for x in blocks if x['end']-640877889 in [81791654,81791655] or x['start']-640877889 in [81791654,81791655]])
gff=[]
for l in gzip.open(dna('Tdic','gff3'),'rt'):
 if any(k in l for k in ['TRIDC4AG056470','TRIDC4AG056510','TRIDC4AG058480','TRIDC7AG010200']) and l.split('\t')[2] in ['gene','mRNA']:
  t=l.strip().split('\t');gff.append(dict(chrom=t[0],type=t[2],start=t[3],end=t[4],strand=t[6],attrs=t[8]))
save('audits/Zavitan_GFF.tsv',gff)
coords=rows(S/'phase04e/SDR117E_Locus_Coordinates.tsv')
save('audits/focus.tsv',[dict(**x,frozen=core.get(x['locus'].split('|')[1],{}).get('evidence_protein_id','外部或外围'),strict=core.get(x['locus'].split('|')[1],{}).get('strict_comparison','NA')) for x in coords])
bp=rows(S/'phase04e/SDR117E_Breakpoint_Evidence.tsv')
save('audits/projections.tsv',bp)
print('端点',len(bp),sum(x['independent_resolution']=='both_endpoints_lifted_separately' for x in bp),sum(bool(set([x['independent_left_anchor_end'],x['independent_right_anchor_start']])&{'655906287','655906311','655906459'}) for x in bp))
ms=(R/'manuscript/manuscript_revised.md').read_text(encoding='utf8').splitlines()
sent=[]
for i,l in enumerate(ms,1):
 if i in [7,15,17,19,41,51,53,133,135,137,139,141,149,159,161,179,181,183,187,189,195,300] or (i>240 and re.search(r'4A|7BS',l)):
  for j,t in enumerate(re.split(r'(?<=[.?!])\s+(?=[A-Z(])',l),1):
   rec='保留原有限定，不扩大证据范围'
   if 'overlap with the published' in t: rec='必须改。焦点不重叠断点。S1 编号3484已将 .5 置于区块7。按审计稿替换'
   elif i==137 or 'Published 4AL' in t or 'Zavitan interval' in t:rec='分开起点差、注释基因间空隙与区块，补充原表转录本号及版本'
   elif i==183:rec='冻结集仍无B近缘。新增探索比较须分层，不把共享首命中当作极化'
   elif i==135:rec='向读者说明 S1 .5 与冻结 .4，保留组装和尺度限定'
   elif 'homoeolog' in t or 'tetraploid' in t:rec='只称相容，引用2026四倍体先例，勿推断日期、供体或重复数'
   elif i in [149,187]:rec='限汇总表达，注明多重映射与材料限制'
   elif 'TaFAR' in t:rec='保留构建体层级；Shi 名称已恢复，成员对应未决'
   sent.append(dict(line=i,sentence=j,text=t,recommendation=rec))
save('audits/manuscript_sentences.tsv',sent)
names='1-D 1-A 1-B 8-A 8-B 8-D 3-D 3-B 3-A 4-B 5-B 5-D 18-D 18-A 10-A 17-A 17-B 17-D 6-A 6-D 16-B 16-D 16-A 7-A 7-D 7-B 13-B 13-A 9-B 9-D 21-D 22-D 11-B 12-B 14-A 14-D 15-B 2-B 2-D 19-B 20-B'.split()
assert len(set(names))==41
pdf=PdfReader(C/'shi.pdf');assert len(pdf.pages)==28 and not list(pdf.attachments)
print('Shi页',[(i+1,len(x.images)) for i,x in enumerate(pdf.pages) if x.images])
log=[x for b in ['initial','target','retry','metadata','links','comparison'] for x in rows(P/f'logs/{b}.tsv') if x['file'].startswith(('shi','aetf','far','sraShi','nov')) or re.fullmatch('s[1-7]',x['file'])]
save('prior_FAR_source_manifest.tsv',log)
cross=[dict(direction='Shi_to_current',row=i,old='TaFAR'+k,source='10.1101/424739v1 Fig.1 p25',accession='NA',assembly='EnsemblPlants 未注明版本',aa_len='NA',sequence='NA',functional='未核对到特定构建体',current='NA',tier='NA',identity='NA',qcov='NA',scov='NA',competitors='NA',status='SOURCE_UNAVAILABLE') for i,k in enumerate(names,1)]
for i,x in enumerate(rows(D/'Ta117E.tsv'),1):
 cross.append(dict(cross[0],direction='current_to_Shi',row=i,old='NA',current=x['current_gene'],source='05E-3B supplement/revision/Ta117E.tsv',tier='strict' if x['strict']=='True' else 'provisional',assembly=x['assembly'],sequence=x['E_protein']))
save('prior_FAR_gene_crosswalk.tsv',cross)
save('prior_FAR_mapping_summary.tsv',[dict(scope=k,n=len(v),**{t:sum(x['status']==t for x in v) for t in 'EXACT_UNIQUE EXACT_MULTIPLE NEAR_MATCH AMBIGUOUS NO_CONFIRMED_MATCH SOURCE_UNAVAILABLE'.split()}) for k,v in [('Shi_to_current',cross[:41]),('current_to_Shi',cross[41:]),('independent_to_current',list({x['construct']:x for x in rows(P/'pilot/construct_map.tsv')}.values()))]])
print('历史名称后缀',collections.Counter(k[-1] for k in names))
print('文献检索',[(k,json.load(open(C/k,encoding='utf8'))['hitCount']) for k in ['nov1','nov2','nov3','nov4','shi17']])
