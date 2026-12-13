from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase06g_1'))
from base import *
csv.field_size_limit(50000000)
for p in [G/'logs',G/'qa']:p.mkdir(exist_ok=True)
z=F/'supplement'
idx=[];fields=[];seen={};removed=[];book=json.loads(load(F/'logs/workbook.json'))
defs={(r['file'],r['field']):r['meaning'] for r in rows(z/'dictionary.tsv')}
def meaning(path,p,k):
 source=p.relative_to(z).as_posix() if z in p.parents else ''
 if path.endswith(('RNA_segments.tsv','F5B.tsv','Transcript_Followup.tsv')):
  d=dict(p='Projected start of oriented read on candidate CDS before clipping, zero based',end='Read mate R1 or R2',run='Sequence read archive run',screened='Number of read ends screened',read='Original fragment identifier',length='Retained segment length in nt',orientation='Read orientation with respect to candidate CDS',mismatch='Mismatches in the retained segment',added='Bases overlapping the proposed extension')
  if 'Followup' in path:d.update(specific='Distinct fragments with no detected rival',first83='Specific segments covering at least one of the first 83 nt',J1='Projected starts of specific reads spanning junction 1',J2='Projected starts of specific reads spanning junction 2',both='Specific segments spanning both junctions',plausible='Segments retained before rival exclusion')
  if k in d:return d[k]
 if path.endswith(('F2A.tsv','additional_tip.tsv')) and k!='length_bp':return next(v for (f,key),v in defs.items() if 'Opportunity_Set' in f and key==k)
 if path.endswith(('F2B.tsv','F2C.tsv','F3A.tsv')):source=next(f for f,key in defs if f.endswith('Spatial_Null_Model_Results.tsv') and key=='scenario')
 if path.endswith('expectations.tsv'):return dict(analytic='Exact matched expectation as a proportion',mcse='Standard error of the simulated mean',z='Simulated minus exact expectation divided by mcse',n='Number of labels',simulated='Mean simulated proportion').get(k,k.replace('_',' '))
 if path.endswith('F5A.tsv') and k=='track':return 'Old (旧), candidate (候选), new annotation (NT GTF) or assembly comparison (v6 DNA)'
 return defs.get((source,k),k.replace('_',' '))
def add(b,name,p,cols=None,rr=None):
 path=f'S{b}/'+name
 if '.tsv' in name:
  stream=iter(rr if rr!=None else rows(p));first=next(stream)
  ks=cols.split() if cols else [k for k in first if k not in ('qseq','sseq')]
  out=io.StringIO();w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(ks)
  for count,r in enumerate(itertools.chain([first],stream),1):w.writerow([r[k] for k in ks])
  content=out.getvalue().encode()
  if re.search(rb'[\t\n][ACGTN]{38,}[\t\n]',content):raise Exception(name)
 else:content=p.read_bytes();count=1
 key=hashlib.sha256(content).hexdigest()
 if key in seen:removed.append([path,seen[key]]);return
 seen[key]=path
 if '.tsv' in name:
  for i,k in enumerate(ks,1):fields.append([path,i,k,meaning(path,p,k)])
 idx.append([path,count,p.as_posix(),key])
 pack.writestr(path,content)
def copy(b,pattern):
 for patt in pattern.split():
  paths=list((z/('S'+str(b))).glob(patt));assert paths,patt
  for p in sorted(paths):
   name=re.sub(r'^(?:S\d+_\d+_|data_|trees_|revision_|phase06c_s_|phase06[a-z_]+?_)','',p.name.removesuffix('.gz'))
   add(b,name,p)
def table(rr,cols):
 ks=cols.split();return [{k:v[k] for k in ks} for v in rr]
with zipfile.ZipFile(G/'Derived_Evidence.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as pack:
 p=S/'phase03b2/datasets/provisional_accepted_set.tsv'
 cohort=[r for r in rows(p) if r['SDR_family'] in fam];assert len(cohort)==393
 keys='species_id assembly_version annotation_version gene_id chromosome subgenome start end strand SDR_family strict_comparison isoform_count evidence_transcript_id evidence_protein_id representative_protein_id audited_identity_status family_confidence model_integrity model_flags isoform_conflict family_competition non_SDR_conflict'
 add(1,'Members.tsv',p,keys,cohort)
 copy(1,'revision_family_calibration.tsv revision_family_entry.tsv revision_dual_domains.tsv S1_11* expansion_chromosome* phase06c_SDR460A* data_architecture_panel.tsv')
 copy(2,'S2_04* S2_06* S2_09* S2_15* *_ml.nwk *_members.tsv *_branch_support.tsv tree_sensitivity*')
 copy(3,'S3_03* S4_03* revision_downgraded* revision_triad* revision_edge* phase06d_Cluster*')
 copy(4,'S5_05* S5_07* S5_12* S5_14* revision_rate_flow*')
 copy(5,'S7_05* S7_06* S8_02* S8_04* S8_05* S9_01* S9_06* S9_09* revision_atlas* revision_conflicts* phase06a_prior_FAR_mapping_summary*')
 copy(6,'S6_01* S6_02* S6_03* revision_splits* revision_Independent_* pilot_spel_reverse*')
 copy(7,'phase06d_*tsv data_*tsv data_main_draws.npz')
 copy(8,'data_*.tsv trees_*.tsv *.treefile *.nwk *Reconciliation* *Material_Validation*')
 copy(9,'phase06c_Independent_ORF* phase06c_Candidate_Locus* phase06c_Evidence* phase06c_Family_Count* phase06c_Frozen* data_AL8* data_RNA_segments* phase06c_s_Transcript*')
 copy(10,'*Offset_Pattern* *Control_Results* *CDS_Extraction* *Consistency*')
 for b,p in [(7,T/'expectations.tsv'),(7,T/'unique_blocks.tsv'),(7,T/'unique_members.tsv'),(8,R/'splits.tsv'),(8,T/'additional_tip.tsv'),(9,R/'loci.tsv'),(9,T/'competition.tsv')]:add(b,('projected_' if p.name=='splits.tsv' else '')+p.name,p)
 for p in (G/'Source').glob('*.tsv'):add([1,7,7,8,9,6][int(p.name[1])-1],p.name,p)
 for p in [R/'base.py',R/'biology.py',R/'space.py',T/'check.py',T/'resolve.py']:
  pack.writestr('checks/'+p.parent.name+'/'+p.name,p.read_bytes())
 for name,data,head in [('Catalogue',idx,'file records repository_source sha256'),('Fields',fields,'file column field description')]:
  tab(G/(name+'.tsv'),data,head);pack.write(G/(name+'.tsv'),name+'.tsv')
 pack.write(G/'verify_evidence.py','verify_evidence.py')
 pack.write(G/'Readme.txt','Readme.txt')
with zipfile.ZipFile(G/'Opportunity_Set.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as zz:
 zz.write(D/'Opportunity_Set.tsv','Opportunity_Set.tsv')
 tab(G/'Opportunity_Fields.tsv',[[k,v] for (f,k),v in defs.items() if 'Opportunity_Set' in f],'field meaning')
 zz.write(G/'Opportunity_Fields.tsv','Opportunity_Fields.tsv')
tab(G/'Omitted_duplicates.tsv',removed,'file retained')
print('证据',len(idx),'去重',len(removed))
def sheet(n,title,p,keys,labels,nums='',rr=None):
 data=[]
 for v in rr if rr is not None else rows(p):
  data.append([float(v[k]) if k in nums.split() and v[k] not in ['NA','-'] else v[k] for k in keys.split()])
 book[n-1]=dict(title=title,source=p.name,header=labels.split('|'),data=data)
sheet(1,'Strict and provisional membership',Path('Members.tsv'),'species_id gene_id SDR_family chromosome start end strict_comparison','Ref|Original locus|Family|Chromosome|Start (bp)|End (bp)|Strict','start end',cohort)
sheet(3,'Relationship interpretation',z/'S3/revision_edge_interpretation.tsv','pair_id family gene_a gene_b revised_class','Pair|Family|First locus|Second locus|Class')
sheet(9,'Candidate coding intervals',R/'loci.tsv','gene chromosome strand annotated_aa candidate_aa span_bp v6_record v6_start v6_end','Gene|Chr|Strand|Old aa|New aa|Span (bp)|v6 record|Start (bp)|End (bp)','annotated_aa candidate_aa span_bp v6_start v6_end')
for i,name in [(3,'edge_interpretation.tsv'),(2,'tree_comparison.tsv'),(4,'family_rate_summary.tsv'),(5,'atlas_sensitivity.tsv'),(8,'order_pairs.tsv'),(10,'Offset_Pattern_Recheck.tsv')]:book[i-1]['source']=name
save(G/'logs/workbook.json',json.dumps(book,ensure_ascii=False))
