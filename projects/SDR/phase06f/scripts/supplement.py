from common import *
csv.field_size_limit(100000000)
bund=read(E/'Supplementary_Material_Plan.tsv')
claims=read(E/'Final_Claim_Traceability.tsv')
titles=['Family membership','Tree sensitivity','Locus relationships','Coding divergence','Organ profiles','Chromosome 4A','Spatial tests','Local copy order','Candidate models','Offset diagnostics']
figs=['1','1,4','2,3','4','1','6','2,3','4','5,6','5']
units=['Locus and model','Tree, tip and split','Pair, group or target slot','Eligible pair or group','Locus, window or term','Model or anchor','Coding locus, draw or block','Tip, interval or comparison','Candidate, segment or run','Record, segment or locus']
notes=['Strict is nested in provisional. See strict_exclusion_reasons and architecture panel.','T and E may differ. Restrict splits to comparable tips.','04D primary. Separate P1995 and P2652. Slots can reuse targets.','Inspect eligibility, comparable codons and dS boundaries before rates.','Exclude conflicts in sensitivity. Use domain-specific backgrounds.','Published block 7 assignment takes precedence. Never transfer breakpoint positions across assemblies.','Primary chromosomes only. See unplaced and strata. Main draws differ from sensitivity draws.','Strict tips only for projected counts. Repeated references to longissima are a single material.','Six focal candidates. Revised 2B calls override all earlier read summaries.','Left endpoint primary. No coordinate correction. Same-release genomic DNA unavailable.']
src=V/'supplement'
defs={(r['file'],r['field']):r['definition'] for r in rows(src/'fields.tsv')}
known=dict(zip('num n obs mean ratio p holm delta low high draws exceed stat mode group rank relative quality strict provisional N sub sp chr gene gene_id left right start end first83 added J1 J2 rivals specific support tree_n pass_mode right_end_mode expected L0 L1 L2 L3 L4 L5'.split(),'Observed numerator|Eligible denominator|Observed proportion|Null mean|Observed divided by null mean|One-sided probability|Holm-adjusted probability|Observed minus expected fraction|Lower interval limit|Upper interval limit|Configurations sampled|Upper tail count including equality|Group number or partner statistic|A group allocation or B fixed chromosome|Homoeologous group|Ordered coding position or test rank|Normalized midpoint|Sequence quality stratum|Strict family assignment|Provisional assignment|Unresolved bases|Subgenome|Material code|Chromosome|Original locus ID|Original locus ID|Genomic left boundary|Genomic right boundary|Start coordinate or start codon|End coordinate or stop codon|Bases covered within first 83 nt|Overlap with extension or added members|First junction|Second junction|Competing locus within one mismatch|No detected rival at tested tolerance|Bootstrap percentage|Number of tree tips|Left-end modal agreement|Right-end sensitivity|Predicted offset or matched expectation|Provisional membership|Complete ORF|Independent DNA|Transcript evidence|Targeted rule replay|Direct functional evidence'.split('|')))
known.update(dict(density='Coding midpoints within 1 Mb on either side',decile='Bin of relative midpoint within the chromosome',quintile='Local density bin with ties kept together',lineage_block='Component after same-lineage links',broad_block='Component after cross-lineage links',local='Local component or local validation status',rank_limit='Maximum difference in coding ranks',opportunities='Size of the eligible coding pool',occupied_cells='Strata carrying target labels',min_pool='Smallest occupied stratum size',frozen='Fixed labels or fully occupied cell flag',log10_space='Base-10 log of configuration count',exchangeable_labels='Labels in nonfixed strata',edges='Unordered local pairs',clusters='Nonsingleton components or their identifiers',mcse='Monte Carlo standard error',wilson_low='Lower Wilson bound on tail frequency',wilson_high='Upper Wilson bound on tail frequency',null025='2.5th percentile of simulated fractions',null975='97.5th percentile of simulated fractions',m='Number of eligible positions in stratum',group2='Group 2 positions in this cell',cell='Relative position and density cell',base='Index of the initial matched stratum',merge='Level of stratum pooling applied',mapping='Definition of linkage among components',blocks='Number of equally weighted components',iterations='Number of whole-block resamples',outer_L='Left flanking matched gene pairs outside the cluster',outer_R='Right flanking matched gene pairs outside the cluster',partners_a='Focal alternatives for endpoint a',partners_b='Focal alternatives for endpoint b',I='Original gene in copy group I',II='Original gene in copy group II',left1='Group I genomic start in bp',left2='Group II genomic start in bp',intergenic_bp='Bases strictly between consecutive gene spans',intervening='Coding loci strictly between cluster neighbors',UFBoot='Number of ultrafast bootstrap replicates',ge95='Splits with support of at least 95 percent',B10='Profile score for external candidate',reverse_best='Best reverse protein hit by locus',N_window='Unresolved bases across the sequence window',N_gene='Unresolved bases across the gene span',old_aa='Length in residues of the historical protein',aa='Protein length in residues',ref_aa='Guide protein length in residues',same_06A='Agreement with original projection coordinates and CDS',old_first='First triplet in the previous model',shift_nt='Start displacement in nucleotides',span='Length of matched genomic interval in bp',occupied='Number of references represented out of seven',four_families='All four families in the specified scenario',official='Frozen set if true, hypothetical scenario otherwise',left0='Included start on candidate CDS, zero based',right0='Excluded end on candidate CDS, zero based',homoeolog_mismatch='Mismatch count to homoeologous sequence',final_J2='Current interpretation of second junction evidence',final_full='Current full transcript status',dedup_mode='Primary test after collapsing repeated segment offsets within locus',right_end_mode='Post hoc test using right endpoints',dots='Period characters in exported translation',left_delta='Projection displacement at left boundary in bp',right_delta='Projection displacement at right boundary in bp',unique_hits='Segments with a unique genomic placement in the search window'))
cat=[];fields=[];done=set()
def put(i,p,old=None):
 if (i,p) in done:return
 done.add((i,p))
 b='S'+str(i);folder=Z/b;folder.mkdir(exist_ok=True)
 rp=src/old['file'] if old else p
 assert rp.exists(),rp
 name=old['file'].replace('/','_') if old else p.parent.name+'_'+p.name
 if (folder/name).exists() and any(r['file']==b+'/'+name for r in cat):name=p.parent.parent.name+'_'+name
 dest=folder/name
 if not old and p.stat().st_size>1000000 and p.suffix=='.tsv':
  dest=folder/(name+'.gz')
  with gzip.GzipFile(str(dest),'wb',mtime=0) as h,p.open('rb') as g:shutil.copyfileobj(g,h)
 else:
  if p.name=='transcript_summary.tsv':
   tab(dest,[dict(v,final_J2='UNRESOLVED_2A_COMPETITOR' if '2BG049700' in v['gene'] else 'See RNA_segments',final_full='UNRESOLVED') for v in rows(p)])
  else:shutil.copyfile(rp,dest)
 file=dest.relative_to(Z).as_posix()
 assert not any(r['file']==file for r in cat),file
 if old:assert sha(dest)==old['file_sha256']
 count=old['records'] if old else 1
 if '.tsv' in dest.name:
  with (gzip.open if dest.suffix=='.gz' else open)(dest,'rt',encoding='utf-8-sig',newline='') as h:
   data=csv.reader(h,delimiter='\t');head=next(data);count=sum(1 for r in data if r)
  for j,k in enumerate(head):
   explanation=defs.get((old['file'],k)) if old else None
   if p.name=='Family_Count_Sensitivity.tsv' and k in species:explanation='SDR368C loci in '+k+' under the given inclusion rule'
   if p.name=='RNA_segments.tsv' and k=='end':explanation='Read mate R1 or R2'
   if p.name=='effects.tsv' and k=='obs':explanation='Observed per-locus binary indicator'
   if 'strata' in p.name and k=='n':explanation='Target labels sampled without replacement in this stratum'
   fields.append([file,j+1,k,explanation or known.get(k) or k.replace('_',' ')+' — '+units[i-1],p.as_posix()])
 bq=bund[i-1]['claim_ids']+{1:',Q04',3:',Q07'}.get(i,'')
 cat.append(dict(bundle=b,file=file,source=p.as_posix(),copied_from=rp.as_posix(),records=count,unit=old['record'] if old else units[i-1],primary_key='file + record ordinal (1-based, no header)' if '.tsv' in dest.name else 'file + native record order',version='Table 1 / S1 + accession fields and source manifest',denominators=bq,exclusions=notes[i-1],missing='README.md',figure=figs[i-1],sha256=sha(dest)))
for r in rows(src/'index.tsv'):put([1,2,3,3,4,6,5,5,5][int(r['bundle'][1:])-1],Path(r['source']),r)
for i,b in enumerate(bund,1):
 for name in b['evidence'].split(';'):put(i,Path(name))
for n,i in [(4,1),(7,3)]:
 for name in claims[n-1]['evidence'].split(';'):put(i,Path(name))
for p in Y.glob('*.tsv'):
 i=next((k for k,s in enumerate(['cohort domain_exception dual_domains family_calibration family_entry','leaf_key splits','downgraded repeated_targets slots edge_counts edge_interpretation triad_crosswalk chromosome_peaks','rate_flow rates','atlas_sensitivity conflicts FAR_peptides GO_selection GO_tails intervals_1000 intervals_2000 KEGG_tails motifs Ta_GO Ta117E','anchors Independent_Flank_Summary Independent_Locus_Models'],1) if p.stem in s.split()),None)
 if i:put(i,p)
for p in (D/'trees').iterdir():
 if p.suffix in ['.fa','.faa','.nwk','.treefile','.tsv']:put(8,p)
for p in [C/'data/reconstructed.fna',C/'data/reconstructed.faa',A/'pilot/ORF_check.tsv']:put(9,p)
for p in [D/'scripts']:
 for q in p.glob('*.py'):
  if q.name in ['base.py','blocks.py','opportunity.py','spatial.py'] or p.parent==D and any(k in q.read_text(encoding='utf8') for k in ['main_draws','99999']):put(7,q)
tab(Z/'catalogue.tsv',cat);tab(Z/'dictionary.tsv',fields,'file column field meaning source')
tab(Z/'denominators.tsv',claims,'claim_id proposed_english denominator method support contrary prohibited')
tab(F/'Supplementary_Index.tsv',[dict(b,title=titles[i],figure=figs[i],directory='supplement/'+b['bundle'],files=sum(x['bundle']==b['bundle'] for x in cat),worksheet=b['bundle']) for i,b in enumerate(bund)])
print(len(cat),len(fields))
sheets=[]
def sheet(p,ks,labels,conv='',rr=None):
 i=len(sheets);data=[]
 for r in rr if rr!=None else rows(p):
  vs=[]
  for k in ks.split():
   s=r[k]
   if k in conv.split() and re.fullmatch(r'-?\d+(\.\d+)?([Ee][-+]?\d+)?',s):s=round(float(s),7)
   vs.append(s)
  data.append(vs)
 sheets.append(dict(title=titles[i],source=p.name,header=labels.split('|'),data=data))
sheet(P/'F1A.tsv','reference family strict provisional','Reference|Family|Strict loci|All provisional','strict provisional')
sheet(S/'phase05b/tree_sensitivity/tree_comparison.tsv','family contrast tips RF retained_splits replaced_tips','Family|Comparison|Tips|RF distance|Retained splits|Replacements','tips RF retained_splits replaced_tips')
sheet(S/'phase05c/full_analysis/duplication_pair_registry.tsv','family gene_a gene_b rank_distance','Family|First locus|Second locus|Rank distance','rank_distance')
sheet(S/'phase05c/full_analysis/family_rate_summary.tsv','family metric unit n median q25 q75','Family|Metric|Unit|N|Median|Q1|Q3','n median q25 q75')
sheet(Y/'atlas_sensitivity.tsv','family scope loci peak_ge1 root stem leaf spike grain','Family|Subset|Loci|Eligible|Root|Stem|Leaf|Spike|Grain','loci peak_ge1 root stem leaf spike grain')
sheet(P/'F6B.tsv','object start end','Zavitan feature|Start (bp)|End (bp)','start end')
sheet(P/'F2B.tsv','family stat num n obs mean ratio holm','Family|Test|Count|Placed|Observed|Expected|O/E|Holm P','num n obs mean ratio holm')
sheet(D/'data/order_pairs.tsv','material chrom I II orientation','Material|Chr|Copy I|Copy II|Orientation')
sheet(C/'Independent_ORF_Validation.tsv','gene strand old_aa aa same_06A','Original locus|Strand|Old aa|Candidate aa|Concordant', 'old_aa aa',rr=[r for r in rows(C/'Independent_ORF_Validation.tsv') if r['gene'] in {v['gene'] for v in rows(A/'pilot/ORF_check.tsv')}])
sheet(U/'Offset_Pattern_Recheck.tsv','gene expected pass_mode dedup_mode right_end_mode','Original locus|Offset (bp)|Left test|Deduplicated|Right test','expected')
save(L/'workbook.json',json.dumps(sheets,ensure_ascii=False))
