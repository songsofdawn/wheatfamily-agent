"""Package frozen tables losslessly. The small review workbook is a projection, never a test filter."""
from pathlib import Path
import gzip,hashlib,csv,json,re,shutil,io
L=Path(__file__).resolve().parents[1];E=L.parent;D=E.parent;R=D.parents[1];S=L/'supplement';S.mkdir(exist_ok=True)
csv.field_size_limit(20000000)
def rows(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def table(p,v):
 with p.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(v[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(v)
def digest(b):return hashlib.sha256(b).hexdigest()
def typed(t):
 if re.fullmatch(r'-?(0|[1-9]\d*)',t):return int(t)
 if re.fullmatch(r'-?\d+\.\d+(e[+-]?\d+)?',t):return float(t)
 return t
sel=[
('cohort_membership','species_id SDR_family gene_id chromosome in_S in_P in_P_only','Reference|Family|Gene ID|Chr|Strict|Core|Core only'),
('species_family_summary','species_id family frozen_loci unplaced_n coding_denominator strict_per_1000_coding','Reference|Family|Strict loci|Unplaced|Coding loci|Per 1,000'),
('relationships_before_after','run family cohort relationship count','Run|Family|Cohort|Relationship|Pairs'),
('duplication_family_summary','family species candidate_pairs strict_denominator unique_participating_loci local_clusters formal_rate_pairs','Family|Reference|Edges|Strict loci|Participants|Local clusters|Rate edges'),
('family_rate_summary','family metric unit n median ci025 ci975','Family|Metric|Unit|Units|Median|Lower 95%|Upper 95%'),
('SDR117E_Locus_Coordinates','species chromosome transcript_id gene_start_1based gene_end_1based gene_strand exon_count','Reference|Chr|Transcript ID|Start (bp)|End (bp)|Strand|Exons'),
('family_expression_summary','family frozen_loci complete max_ge1 all_zero low_nonzero median_breadth_ge1','Family|Strict loci|Complete|Peak ≥1 TPM|All zero|Low nonzero|Median breadth'),
('cis_element_summary','species_id family window_bp sequence_loci acgt_bp tf_class hit_n','Reference|Family|Window (bp)|Usable loci|ACGT (bp)|TF class|Matches'),
('annotation_coverage_summary','species family loci GO_loci Pfam_GA_loci KO_linked pathway_linked KEGG_assessment','Reference|Family|Loci|GO loci|Pfam GA|KO loci|Pathway loci|KEGG status')]
units=[
'catalogue|resource file|cross-file check|protocol|configuration|candidate locus|strict locus|admitted locus|core locus|cohort stratum|exclusion record',
'reference and family|distribution stratum|chromosome or subgenome and family|locus|transcript|trait and contrast|profile hit|motif match|tree tip|claim|paired model comparison|tree scenario|run|scenario|tree comparison|split comparison',
'historical pair|primary pair|run and relation|saturated query|candidate group|group reconciliation|group|lineage combination',
'historical slot|slot audit|slot stratum|candidate pair|reference and family|local connected cluster',
'sequence mapping|registered pair|eligibility record|alignment|estimation record|coverage stratum|family metric and unit|group summary|relation stratum|method stratum|lineage stratum|filter setting|version contrast|divergence stratum',
'locus model|flanking match and scale|independent alignment|candidate interval|candidate transcript|junction|scenario and split|focal evidence|shared codon comparison',
'public input|atlas sample|identifier mapping|gene by 15 stages|gene|family|family and organ|triad audit|triad and stage|gene and stage|gene and stage|entry and sample|sample|ENA run|ENA run',
'matrix|target and window|target and window|window and class stratum|multiplicity stratum|gene presence record',
'assembly and family|GO annotation|KO link|assembly|cohort|background stratum|GO test|pathway test|construct mapping|similarity comparison|provider resource|EMBL record|EMBL record|EMBL record']
extra={1:['phase03b2/integration/sequences/Triticeae_SDR_'+f+'.fasta' for f in ['evidence_proteins','evidence_CDS','representative_proteins','accepted_proteins']],
2:['phase03c/'+f+'/strict/'+p for f in ['SDR114C','SDR117E','SDR119C','SDR368C']for p in ['input.fasta','alignment.fasta','ml.treefile','members.tsv','branch_support.tsv','iqtree_plan.json']],
8:['phase05d/final_analysis/'+p for p in ['cis_element_occurrences.tsv.gz','promoter_sequences_1000bp.fasta','promoter_sequences_2000bp.fasta']],9:['phase05d/final_analysis/FAR_constructs.faa']}
terms=dict(species='Material code in Table 1',species_id='Material code in Table 1',family='SDR family or aggregate as indicated',SDR_family='Frozen SDR family',gene_id='Official gene identifier within assembly',stable_locus_key='Material | assembly accession | gene ID',in_S='Membership in 316 strict loci',in_P='Membership in nested 393 core provisional loci',in_P_only='Core membership with strict exclusion',chromosome='Assembly sequence identifier, including unplaced scaffolds',strand='Genomic orientation',run='Versioned analysis run',cohort='Comparison set defined by source stage',relationship='Candidate pair classification under the indicated run',count='Number of observations in this stratum',candidate_pairs='Distinct candidate duplication edges',strict_denominator='Strict loci in this stratum',unique_participating_loci='Distinct loci on at least one candidate edge',local_clusters='Connected components of tandem and proximal edges',formal_rate_pairs='Edges passing formal rate criteria',frozen_loci='Frozen strict loci',coding_denominator='Deduplicated same-release coding loci',strict_per_1000_coding='Strict count × 1,000 / coding denominator',unplaced_n='Loci outside primary chromosomes',metric='Rate or trait being summarized',unit='Observation used for aggregation',n='Number of contributing units',median='50th percentile of the named measure',ci025='Group bootstrap 2.5th percentile when eligible',ci975='Group bootstrap 97.5th percentile when eligible',dN='Nonsynonymous substitutions per nonsynonymous site',dS='Synonymous substitutions per synonymous site',Ka_Ks='Ratio dN/dS under the row-specific model',effective_codons='Comparable ungapped codons',complete='Complete atlas profiles or source completion flag',max_ge1='Genes reaching 1 TPM in one or more conditions',low_nonzero='Genes with 0 < peak TPM < 1',all_zero='All condition means equal zero',median_breadth_ge1='Median number of conditions with mean TPM ≥1',window_bp='Nominal upstream window length in bases',sequence_loci='Loci with usable sequence',acgt_bp='Unambiguous A/C/G/T bases',tf_class='JASPAR transcription-factor class or pooled label',hit_n='Retained sequence-model hits',loci='Loci in stratum',GO_loci='Loci with GO links',Pfam_GA_loci='Loci with Pfam gathering-threshold matches',KO_linked='Loci linked to KEGG Orthology',pathway_linked='Loci linked to pathways',KEGG_assessment='Eligibility of assembly-specific pathway evidence',study_effective='Eligible annotated study loci in this test family',background_effective='Eligible annotated background loci in this test family',study_hits='Study loci linked to the term',background_hits='Background loci linked to the term',study_total='Study size before annotation restrictions',background_total='Coding background before annotation restrictions',p_value='Unadjusted probability under the stated test',BH_FDR='Benjamini–Hochberg adjusted p within reference, cohort and domain or pathway set',bh_q='BH-adjusted probability by matrix and window',tail_p='Discrete score upper-tail probability',FDR_le_0_05='Adjusted probability ≤0.05',gene_start_1based='First genomic base of gene, inclusive',gene_end_1based='Last genomic base of gene, inclusive',gene_strand='Genomic strand of gene',transcript_id='Source transcript identifier, version retained',exon_count='Number of exons in stated transcript',sh_alrt='SH-aLRT branch support (%)',ufboot='Ultrafast bootstrap support (%)',mean_TPM='Provider mean transcripts per million',provider_SD='Provider standard deviation in TPM',RF_normalized='Normalized Robinson–Foulds distance',formal_exclusion='Recorded reason for failing formal rate eligibility',formal_rate_qc='Formal eligibility after alignment and model diagnostics')
terms.update(domain='GO namespace or KEGG pathway family used for multiplicity adjustment',term_id='Accession for the tested GO term or pathway',term_name='Archived label attached to term_id',fold_enrichment='(Study hits / eligible study) divided by (background hits / eligible background)',hit_gene_ids='Identifiers of study genes contributing to the hit count',background_evidence='Provenance of eligibility for this annotation universe',pair_id='Join identifier for one comparison across the 05C eligibility, alignment and rate files',pair_key='Unordered pair of assembly-qualified locus keys',layer_batch='Analysis stratum separating priority relationships, duplication and sensitivity records',model_QC='Whether the paired frozen models pass sequence prerequisites',relation_primary='Whether the candidate relation is in the primary analysis',relation_review_status='Review outcome attached to the candidate relationship',alignment_completed='Whether the recorded pair produced an alignment',alignment_qc='Assessment of comparable length and coverage after removing gapped columns',primary_alignment='Meets the main alignment criteria (≥150 codons and ≥80% of each model)',estimated='A rate estimate was obtained, before formal filtering',finite_ratio='Whether the estimated dN/dS is finite',primary_relationship_and_rate='Intersection of primary relationship eligibility and formal rate qualification',coverage_A='Fraction of model A represented by comparable codons',coverage_B='Fraction of model B represented by comparable codons',group_id='Within-version group identifier. Use cohort and family when joining',cluster_id='Connected local duplication component within reference, chromosome and cohort',formal_exclusion='Recorded reason for failing formal rate eligibility',codon_eligible='Meets the source sequence and reading-frame rules for codon use',tip_id='Newick leaf name for this family and scenario',tree_transcript_id='Actual T transcript contributing to the archived tree',evidence_transcript_id='E transcript providing frozen classification evidence',representative_transcript_id='Official R transcript selected by representative rule',model_window_valid_tests='Number of valid placements for BH adjustment across both strands and all eligible references',q_le_0_05='Whether the profile and window adjusted probability is at most 0.05',relative_strand='Motif orientation with respect to the annotated transcript',distal_offset_bp='Match boundary farther upstream from the annotated E start (bp)',proximal_offset_bp='Match boundary nearer to the annotated E start (bp)',clipped_bp='Retained bases after assembly boundary and coding-neighbor clipping',raw_bp='Available bases before coding-neighbor clipping',effective_codons='Codons aligned without gaps in either model after stop processing',total_TPM='Sum of A, B and D condition means',peak_ge1='Number of profiles peaking at ≥1 TPM',stages_ge1='Number of the 15 organ-stage means reaching ≥1 TPM',tau_5_organs='Descriptive specificity over five organ means, undefined for all-zero profiles',start='First coordinate in the indicated reference or model',end='Last coordinate in the indicated reference or model')
def meaning(k):
 if k in terms:return terms[k]
 if re.fullmatch(r'\w+_Z\d+',k):return 'Mean TPM at '+k.replace('_',' ')
 if k in ['A_share','B_share','D_share']:return k[0]+' fraction of total mean TPM when total ≥1'
 name=k.replace('_',' ')
 for code,model in [('E ','frozen evidence'),('R ','representative'),('T ','archived tree')]:
  if name.startswith(code):name=model+' model '+name[2:]
 for a,b in [(' aa',' amino acids'),(' nt',' nucleotides'),(' bp',' bases'),(' sha256',' SHA-256 fingerprint'),(' id',' identifier'),(' qc',' quality assessment'),(' ge1',' ≥1'),(' 1based',' (1-based inclusive)'),(' 0based',' (zero-based)'),(' 04D',' (primary 04D)'),(' 04A',' (historical 04A)')]:name=name.replace(a,b)
 if name.endswith(' n'):name='number of '+name[:-2]
 return name[0].upper()+name[1:]+' for the indicated record'
spec=rows(E/'supplement/sources.tsv');catalog=[];dictionary=[];sheets=[];readme=['# Supplementary materials','[Review workbook](Tables_S1-S9.xlsx) · [Full file catalogue](index.tsv) · [Column dictionary](fields.tsv) · [All legends](../figure_legends_final.md) · [Source panels](../figure_index_final.tsv)','## Figures','[All ten figures in a bookmarked PDF](Figures_S1-S10.pdf)']
legs=[x for x in (L/'figure_legends_final.md').read_text(encoding='utf-8').splitlines() if x.startswith('**Figure S')]
for j,line in enumerate(legs,1):readme.append(f'[Open Figure S{j}](../figures/supplementary/Figure_S{j}.pdf)  \n'+line)
readme+=['## How to read the data','The nine workbook sheets show selected columns, in source order, from one table per bundle. Consult the full UTF-8 tab-separated files for precision, original headers, missing values and all tests. Uncompress .gz before parsing. The file catalogue records each source version, row unit and SHA-256. The field dictionary uses the same relative paths and column order. The accepted draft and analysis links are preserved in the [historical register](../../supplement/README.md).','The seven reference codes and releases are defined in Table 1. Join on assembly-qualified locus keys and complete versioned IDs. E denotes the frozen evidence transcript, R the representative and T the archived tree input. Unless a field specifies otherwise, genomic positions are 1-based inclusive, sequence lengths use bp, nt or amino acids, phases use 0/1/2, fractions span 0–1, percentages span 0–100 and strand signs refer to the indicated reference. Treat NA, blank, unresolved and BLOCKED as unavailable or inapplicable according to the companion status. Zero is observed. Do not add aggregate rows to their constituents. Counts refer to the record unit and stratum in the catalogue. The full raw archives listed in genome_manifest.tsv remain protected local inputs and are excluded from the distribution. The legacy panel archive is link-only.','The S8 occurrence file contains 200,424 scan records including q failures. Filter q_le_0_05 = True to recover 8,247 hits at 2 kb and 4,489 at 1 kb. A hit is a model, strand and position combination. The S9 result tables preserve all 38,977 GO and 655 KEGG tests, including unadjusted p and adjusted BH_FDR. Only compare adjusted values within the recorded test family.','## Tables']
notes=(E/'supplement/README.md').read_text(encoding='utf-8').split('### Table ')[1:]
for j,r in enumerate(spec,1):
 k=r['table_id'];folder=S/k;folder.mkdir(exist_ok=True);paths=[R/p.replace('@','projects/SDR/') for p in r['repo_paths'].split(';')];n=len(paths);u=units[j-1].split('|');assert n==len(u)
 paths.extend(D/p for p in extra.get(j,[]));key,cols,labels=sel[j-1]
 readme.extend(['### Table '+k+'. '+r['title'],notes[j-1].split('\n\n')[1]])
 for i,p in enumerate(paths):
  version=p.relative_to(D).parts[0] if D in p.parents else 'Phase 01'
  if version=='phase04':version='04A'
  if version=='phase04d':version='04D'
  fam=p.parent.parent.name+'_' if p.parent.name=='strict'else ''
  name=f'{i+1:02}_'+fam+p.name.replace('.treefile','.nwk');raw=p.read_bytes();b=gzip.decompress(raw)if p.suffix=='.gz'else raw
  if p.suffix=='.tsv' and len(b)>750000:name+='.gz';raw=gzip.compress(b,compresslevel=6,mtime=0)
  target=folder/name;target.write_bytes(raw);rel=target.relative_to(S).as_posix()
  unit=u[i] if i<n else {'members.tsv':'tree tip','branch_support.tsv':'unrooted split','ml.treefile':'Newick tree','iqtree_plan.json':'tree settings','cis_element_occurrences.tsv.gz':'scan hit before q filtering'}.get(p.name,'FASTA sequence')
  total=1
  if '.tsv' in p.name:
   f=csv.reader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t');head=next(f);sample=next(f);total=1+sum(1 for line in f if line)
   for a,h in enumerate(head,1):dictionary.append(dict(file=rel,column=a,field=h,record=unit,definition=meaning(h),first_value=sample[a-1] if len(sample[a-1])<=72 and not sample[a-1].startswith(('=','+','-','@')) else '[see first record]'))
  elif p.suffix in ['.fasta','.faa']:total=b.count(b'\n>')+int(b.startswith(b'>'))
  role='historical' if version=='04A' else 'external overlay' if version=='phase04e' else 'study record'
  catalog.append(dict(bundle=k,file=rel,record=unit,records=total,role=role,stage=version,source=p.relative_to(R).as_posix(),source_sha256=digest(p.read_bytes()),uncompressed_sha256=digest(b),file_sha256=digest(raw)))
  if p.stem==key:
   data=rows(p);sheets.append(dict(name=k,title=r['title'],source=rel,columns=cols.split(),labels=labels.split('|'),data=[[x[c] if c=='chromosome' else typed(x[c])for c in cols.split()]for x in data]))
   readme.append(f'[Workbook source]({rel}) · [All {len(paths)} files]({k}/)  \nFields in workbook order — '+', '.join(cols.split())+'.')
assert len(sheets)==9
table(S/'index.tsv',catalog);table(S/'fields.tsv',dictionary)
(S/'README.md').write_text('\n\n'.join(readme)+'\n',encoding='utf-8')
(L/'figure_data/workbook.json').write_text(json.dumps(sheets,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
from pypdf import PdfWriter
out=PdfWriter()
for i,line in enumerate(legs,1):out.append(L/f'figures/supplementary/Figure_S{i}.pdf',outline_item=line.split('**')[1])
out.write(S/'Figures_S1-S10.pdf');out.close()
print(len(catalog),len(dictionary),[(x['name'],len(x['data'])) for x in sheets])

