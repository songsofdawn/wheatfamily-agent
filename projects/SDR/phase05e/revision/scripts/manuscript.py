from pathlib import Path
import re,csv,json,shutil
U=Path(__file__).resolve().parents[1];E=U.parent;A=E/'review';L=E/'layout';M=U/'manuscript';M.mkdir(exist_ok=True)
def read(p):return p.read_text(encoding='utf-8-sig')
def write(p,t):p.write_text(t.strip()+'\n',encoding='utf8',newline='\n')
old=['']+read(L/'manuscript/manuscript_review.md').splitlines()
def block(i,j):return '\n'.join(old[i:j+1])
def cite(url):return '['+url+'](https://www.ebi.ac.uk/ena/browser/view/'+url+')'
refs=block(170,189)+'\n21. European Nucleotide Archive. Published wheat FAR coding sequences. '+', '.join(map(cite,['KJ675403.1','KT963076.1','KT963077.1']))+'.'
extra=[]
for n,i in enumerate([1,2,4,16,5,6,7,14,13,10,15],22):
 r=json.loads(read(A/'literature'/f'L{i:02}.json'))
 title=' '.join(re.sub('<[^>]+>',' ',r['title'][0]).split()).replace('( ','(').replace(' )',')').replace(' ‐ ','–')
 journal=r['container-title'][0] if i!=2 else 'bioRxiv preprint'
 yr=(r['published-print']or r['issued'])['date-parts'][0][0]
 first=r['authors'][0].split()
 ref=f"{n}. {first[0]} {first[1][0]} et al. ({yr}). {title}. *{journal}*. [DOI](https://doi.org/{r['DOI']})"
 refs+='\n'+ref
 extra.append([n,f'L{i:02}',r['DOI'],title,journal,yr,' | '.join(r['authors'])])
with (U/'references/added.tsv').open('w',encoding='utf8',newline='') as h:
 w=csv.writer(h,delimiter='\t');w.writerow('citation review_id doi title source year authors'.split());w.writerows(extra)
write(U/'references/bibliography.md',refs)
t=f"""# Gene organization and model-dependent variation in four short-chain dehydrogenase/reductase families across seven Triticeae genomes

*Revised manuscript. Author details, contributions, funding and disclosures await confirmation.*

## Abstract

Chromosome rearrangements can separate the physical location of a gene from its subgenome of origin. In polyploid wheat, incomplete gene models further complicate comparisons of family size. We asked which patterns of composition and genomic organization persist across annotation and protein choices in four short-chain dehydrogenase/reductase (SDR) families. We compared 316 strictly supported loci with an inclusive set of 393 loci in seven Triticeae references. SDR117E had the longest median proteins in both sets, whereas two apparent absences of SDR368C disappeared under broader inclusion. SDR114C contributed 79 of 123 local candidate relationships. Of the 123, 54 met coding-divergence criteria in 31 connected clusters. Two additional SDR117E pairs on chromosomes 4A and 7A had conserved neighborhoods but unresolved ancestry. Across seven phylogenetic comparisons, the supported 4A side comprised two leaves and the 7A side four. The distributions are consistent with coexistence of both configurations in the tetraploid wheat lineage. The known 4AL–7BS exchange makes retention of a relocated homoeolog a plausible explanation. One Chinese Spring protein exactly matched the experimentally studied TaFAR4 sequence. These comparisons distinguish recurrent gene organization from inferences about copy origin that depend on chromosome history.

**Keywords** — Triticeae, short-chain dehydrogenase/reductase, homoeology, collinearity, gene models, fatty acyl-CoA reductase

## Introduction

Related enzymes can share a nucleotide-binding fold despite substantial differences in sequence and substrate use. Numbered SDR families provide a framework for comparing this diversity [1,2]. An inventory across ten plant genomes already placed the four families examined here in a broader evolutionary context and linked SDR117E to fatty acyl-CoA reductases (FARs) [22]. How well their relative representation survives changes in cereal gene annotation remains less clear.

Previous work reported 41 wheat FAR genes in six groups in a preprint [23] and ten candidates in *Aegilops tauschii* [24]. Wheat studies have mapped TaFAR1 to 4AL [25], characterized TaFAR2–4 and TaFAR6–8 in heterologous systems [8,26], and implicated TaFAR5 and TaFAR3 in wax production and TaFAR9 and TaFAR10 in fertility responses [27,28]. A useful comparative question is whether particular reference proteins can be linked to those tested sequences. A related question is how to interpret similar copies at different chromosomal locations.

Bread wheat combines the A, B and D subgenomes. Durum wheat and wild emmer carry A and B. The genomes differ in annotation history as well as ploidy [3,4,7], and expression of related copies varies among tissues [5]. Chromosome 4A is particularly informative because its history includes exchanges involving 5A and 7B [6,29–32]. Sequence normally sought on 7BS can occur on 4AL [29]. Physical assignment to 4A and 7A alone therefore provides little evidence for duplication within the A lineage.

We asked which differences in SDR family composition, gene structure and local organization persist when locus inclusion and protein models change. We compared four families with qualifying models in a common screen, examined coding divergence within well-aligned regions and evaluated the distribution of two SDR117E configurations against the history of 4A. Developmental profiles and sequence matches to published FAR constructs provide biological context for the reference loci.

## Materials and Methods

### Reference genomes and family selection

{old[24].replace('The archived provisional v0.3 screen','The v0.3 screen').replace('Full rules and per-locus evidence are in Table S1.','Table S1 supplies locus evidence and the execution snapshot.')}

Five numbered families had at least one high-confidence SDR assignment with formal family support in each reference. SDR460A had 122 provisional loci but no strict locus. SDR114C, SDR117E, SDR119C and SDR368C constituted the four families with strict members across the pooled collection. The broader set retained all provisionally accepted loci from these four families. This selection does not sample the SDR superfamily at random.

Family support integrated family profile and sequence-similarity evidence with competing assignments. In family order, development comparisons for models B10, B12, B13 and B27 included 11, 2, 4 and 3 target clusters. B12 had too few for reliable calibration. The other three separated targets in development data. These comparisons do not establish equal sensitivity in Triticeae. We used the historical Chinese Spring search (03A), the Tdic, Aet and Hv batch (03B1), and the Td, Tu and Sc batch (03B2). Supplementary Table S1 and the accompanying family entry and calibration tables distinguish assignment from model completeness.

{block(26,34)}

{old[36].replace('Within-lineage pairs','Pairs assigned to the same lineage by physical chromosome').replace('eligible segmental candidates.', 'assigned the historical segmental candidate label. We retained this label for reproducibility and separated the two cross-chromosome pairs from local edges because chromosome history can confound lineage assignment.')}

We deduplicated targets across verified slots by reference and locus, compared changes in candidate status by unordered endpoint pair across the nested cohorts and matched triads to complete groups by exact equality of their Ta gene sets. We counted local edges per connected component to assess concentration.

{block(38,44)}

For each candidate group we retained only eligible pairs and repeated the family summary omitting one contributing group at a time. We compared support for each full-tree bipartition using its actual leaf set. A quartet obtained by restricting the tree to the four Ta and Td loci was used only to describe their relative grouping. For the Zavitan interval we compared the published anchor IDs [6] to release 63 gene starts using 1-based coordinates.

{block(46,56)}

We repeated atlas summaries after excluding provider model conflicts. For each upstream window size we also counted distinct combinations of locus, genomic start and end across retained models and strands. For GO we partitioned each effective target set by family, counting each gene once within a domain. To compare inventories we sought the earlier wheat FAR list [23] by DOI, author, preprint and supplementary records through 12 December 2026. We required traceable sequence or cross-version identifiers for individual assignments.

## Results

### Protein architecture persisted where abundance rankings changed

SDR117E was the largest strict family in each reference, but the ranking of references depended on the denominator and inclusion rule. The screen identified 5,291 candidates and accepted 2,547 provisional SDR loci. The four comparison families accounted for 393 provisional loci, including 316 strict loci (Table 1). Chinese Spring had the most strict loci, whereas Lo7 had the highest strict abundance per 1,000 coding loci. Including provisional models moved Morex to first place (Figures 1 and S1).

{block(64,75)}

Strict counts relative to core provisional totals were 95/103 in Ta, 61/71 in Td, 29/65 in Tdic, 29/40 in Tu, 20/29 in Aet, 41/44 in Hv and 41/41 in Sc. Zavitan alone accounted for 36 of 77 additional loci. Its abundance rose from 0.463 to 1.039 per 1,000 coding loci. SDR368C had zero strict models in Zavitan and AL8/78 but four and two provisional models, respectively. All six lacked confirmed completeness.

The 316 strict loci had 784 annotated transcripts. In family order, median E-model exon counts were 5, 10, 6 and 1 and median protein lengths were 308, 498, 351 and 290.5 residues (Figure 2). SDR117E retained the longest median protein under broader inclusion, although its median exon count fell to nine. SDR368C retained a single-exon median.

All 142 strict SDR117E E models met the two-domain FAR rule. Among 171 provisional models, 157 had both Pfam gathering-threshold hits and 156 met both coverage thresholds. PF07993 covered 49.225% of the model for TRITD3Av1G001870.1. The fixed cofactor-like pattern matched 107/111 SDR114C and 33/45 SDR119C proteins and none in the other two strict families.

### Model choice affected some parts of the trees more than others

In family order, the four unrooted trees contained 114, 145, 48 and 21 leaves, each including three reference sequences. Dual support occurred on 67/111, 99/142, 26/45 and 6/18 nontrivial internal edges. On common leaves, 65, 94, 22 and 5 shared splits retained dual support across strict and provisional trees (Figure S2).

At 56 strict loci the T and E proteins differed in sequence. Replacing 22 SDR114C, 24 SDR117E and 10 SDR119C proteins gave normalized RF distances of 0.225, 0.120 and 0.378 against matched realigned controls. Of their strongly supported splits, 58/68, 90/99 and 15/26 retained dual support. SDR368C had no T-to-E sequence changes (Figures S3–S4).

### SDR114C formed dense local groups on chromosome group 2

Of 316 strict loci, 306 were placed and eight of the ten unplaced loci belonged to SDR117E. Five chromosomes shared the highest SDR114C count of nine loci. Ta 2A, Ta 2B, Td 2A, Tu 2 and Hv 2H had 5,789, 6,098, 5,200, 6,464 and 5,808 coding loci, respectively. Lo7 4R carried six strict SDR117E loci among 4,837 coding loci (Figures 3A and S6A).

The historical rule classified 125 candidate edges incident on 121 loci. Of these, 40 tandem and 83 proximal edges linked 117 loci in 44 local clusters. The other two edges, P1995 and P2652, connect 4A and 7A and have unresolved homology class and mechanism. SDR114C accounted for 79 of the 123 local edges, connecting 55/111 loci in 17 clusters. Three clusters on Tu 2, Sc 2R and Ta 2A contributed 15, 10 and 10 edges, or 35/79. SDR117E accounted for 33 local edges involving 43 loci, compared with 35 edges and 47 loci under the historical classification. SDR119C and SDR368C contributed seven and four local edges (Figure 3C, Table S4).

### Recovery of competitors changed individual relationships more than group membership

Removing the search cap increased bilaterally supported pairs from 1,426 to 1,445 in the strict set and from 2,459 to 2,487 in the core provisional set. Candidate orthologous pairs decreased from 353 to 350 and from 537 to 533, respectively. Three strict downgrades recurred among four provisional downgrades. These seven records represent four distinct SDR117E pairs with additional competitors. Candidate group membership remained unchanged within each cohort (Table S3).

Among 187 strict and 227 provisional groups including singletons, complete subgenome representation occurred in 12 and 15 groups in Ta, 7 and 12 in Td, and 5 and 15 in Tdic. Ten of the 12 complete strict Ta sets matched ten of the 15 three-edge expression triads. Each remaining triad spanned three groups.

The 3,939 projection records resolved to 2,946 audit units. We verified 179 reciprocal slot detections at 176 distinct targets. Strict detections represented 143 loci in 143 slots. The 36 provisional-only detections represented 33 loci because three targets recurred across groups. An additional 261 searched units lacked a confirmed detection (Figure 3B, Table S4).

### Alignment and divergence filters sampled different parts of the two pair sets

Among 394 priority homology pairs from 26 candidate groups, 380 yielded estimates, 336 passed the main alignment criteria and 288 from 19 groups qualified for formal comparison. The seven groups without eligible pairs comprised two SDR114C and five SDR117E groups. Median group ratios ranged from 0.0677 to 0.1288 across families (Table 2).

{block(95,102).replace('Percentile intervals use 2,000 draws over groups.', 'Percentile intervals describe variation across 2,000 resamples of observed groups. They do not test differences between families.')}

Leaving out one group at a time gave median ranges of 0.1097–0.1479, 0.1204–0.1254, 0.0943–0.1245 and 0.0632–0.0722. The final range reflects just two individual groups. {old[106].split(' Under the same')[0]}

Among 125 historically classified edges, 117 yielded estimates, 112 passed the main alignment criteria and 56 qualified. High dS was flagged on 58 edges, alone on 52, with alignment failure on five and with a convergence or starting-value conflict on one. Of the 56 qualified edges, 54 were local, distributed across 31 of 44 clusters. The 18 tandem and 36 proximal edges occupied 16 and 23 clusters, with eight shared. Medians across relation-specific cluster medians were 0.2458 and 0.2657 for dN/dS. The two remaining comparisons were the unresolved 4A and 7A pairs (Figure S5, Table S5).
"""


t+=f"""
### SDR117E occupies two positions in tetraploid and hexaploid wheat

Chromosomes 4A and 7A carry corresponding SDR117E loci in Chinese Spring and Svevo. In the full strict tree the 4A side contains Ta and Td (L014 and L055, SH-aLRT/UFBoot 99.6/100). The 7A side contains Ta, Td, Tu and Tdic (L026, L064, L091 and L080, 99.8/100). Across seven scenarios SH-aLRT ranged from 99.5 to 100 for 4A and 98.2 to 99.9 for 7A, with UFBoot 100 throughout (Figure 4A, Figures S2B and S4). Restricting the tree to Ta and Td recovers same-chromosome grouping, but the complete tree gives no exclusive Ta–Td sister pair on 7A. The larger side containing both 4A leaves and the Ta and Aet 7D leaves fell below the joint threshold (73.8/93).

Zavitan has a strict 7A counterpart, TRIDC7AG010200, and a provisional 4A model, TRIDC4AG058480, whose completeness remains unconfirmed. Within ±50 coding genes the left/right counts of ordered anchors between the two neighborhoods were 20/18 in Ta, 12/12 in Td and 12/10 in Tdic. With a fixed ±1 Mb window they were 2/2, 3/3 and 0/4. Both Svevo v1 genomic spans aligned at full identity and coverage to Svevo Rel.2.0, overlapping TrturSVE4A02G01089160 and TrturSVE7A02G01874580, respectively. The corresponding neighborhoods retained 34 and 22 anchors against v1. This comparison tests assembly dependence within one cultivar (Figure 4B–C, Table S6).

The Zavitan comparison with rye recovered the same flanking genes that Dvorak et al. [6] reported for the 4AL–7BS boundary. The published positions of TRIDC4AG056470 and TRIDC4AG056510 were 640,594,166 and 640,877,889 bp. The first gene starts 90 bp earlier in release 63, at 640,594,076 bp. The second start is unchanged. The gap between the two anchor genes is 281,526 bp. The focal 4A gene starts at 650,758,562 bp, 9,880,673 bp beyond the right anchor start (Figure 4D).

On the separate Svevo Rel.2.0 coordinate system, both endpoints mapped individually for 11 of 14 comparisons. Nine comparisons reused just three nearby endpoint positions at 655,906,287, 655,906,311 and 655,906,459 bp. The focal 4A alignment lies near 668.749 Mb. The projected endpoints do not resolve a continuous junction (Figure S6).

Within Ta and Td the 4A versus 7A dN/dS ratios were 0.194 and 0.164, respectively. Both comparisons passed the rate criteria, irrespective of their unresolved ancestry. Across Ta and Td the compared 4A coding segments were identical, leaving dN/dS undefined. The historical Td 7A pairing and tree used TRITD7Av1G026230.1, whereas structure and primary rates used .8. The corresponding cross-reference dS estimates were 0.00507 and 0.00895. Within 478 shared codons, the two Td models differed only at codon 32 (GTG in .1 and GTC in .8). Their respective ratios were 0.372 and 0.208, both below the dS eligibility floor in terms of synonymous divergence.

### Family peaks differed across the Chinese Spring developmental atlas

{old[116].replace('BLOCKED','unavailable')}

Although all 95 loci had reciprocal official identifiers and an older translation matching the E protein, six retained provider flags. Three involved strand discrepancies and three involved names for unplaced sequences. Excluding these loci changed median SDR117E breadth from two to three conditions, while spike remained the most frequent peak organ (18/32 eligible loci). Gene correspondence alone cannot resolve isoform-specific abundance.

Eight of 15 triads shared a peak organ across all three genes, including six of the ten whose genes matched complete strict groups. Of 225 triad–condition totals, 117 reached 1 TPM (Figure S8). The 4A candidate peaked in stem at Z30 (2.543 TPM) and the 7A candidate in leaf at Z10 (2.108 TPM). In a separate cultivar, Kronos, the two matching Svevo v1 transcript entries had zero reported TPM in all 24 endosperm samples. We could not assess expression in native Svevo or replicate the sample-level analysis for PRJNA780107.

The two window sizes yielded usable upstream sequence at 311 of 316 loci. Neighboring coding genes occupied the other five windows. The 2 kb scan returned 8,247 model, strand and position hits in 301 loci, representing 6,044 distinct intervals. The 1 kb scan returned 4,489 hits in 288 loci and 3,445 intervals. At Ta 4A and 7A, 36 and 25 hits in the longer windows collapsed to 28 and 22 intervals (Figure S9, Table S8).

### SDR117E accounted for the strongest functional annotation signals

Of the 316 strict loci, 283 had GO annotations (Table S9). For Chinese Spring the effective study and background sizes differed by domain. Biological process (BP) included 39 and 56,664 genes, molecular function (MF) 95 and 69,910, and cellular component (CC) 21 and 49,754. SDR117E contributed all 39 BP genes, 39 MF genes and no CC genes. All 39 targets carrying the alcohol-forming very-long-chain fatty acyl-CoA reductase term GO:0080019 belonged to SDR117E (39/95 versus 45/69,910, adjusted q = 1.31 × 10⁻¹⁰⁶). Electronic and phylogenetically inferred evidence codes (IEA and IBA) refer to the same 39 genes. The combined BP signal therefore represents just one family. Wild emmer lacked eligible targets in BP and CC. We evaluated 38,977 GO terms across 26 test families.

{old[126]}

Only TaFAR4 among the three published constructs had an exact match in the Chinese Spring proteome. {old[128].replace('The 507-residue','The 507-residue')}

The best hits for TaFAR2 and TaFAR3 were TraesCS7D03G0194700.3 and TraesCS4B03G0020500.1. Both Ta focal proteins were also near-best TaFAR2 matches, with complete coverage and identities of 95.951% on 4A and 95.344% on 7A. The product preferences of the tested constructs remain unverified for these two reference proteins.

## Discussion

### Family architecture and copy number have different sensitivities

The long, multi-exon proteins of SDR117E and the single-exon median of SDR368C persisted when incomplete models entered the comparison. The FAR domain pattern in the strict set partly reflects selection for a compatible core or a qualified FAR architecture. The small SDR117E calibration set further limits comparisons of detection sensitivity. The absence of strict SDR368C models in two references proved especially sensitive to completeness. With one principal assembly per material, differences in strict retention such as 29/65 in Zavitan and 41/41 in Lo7 cannot measure biological loss.

The earlier wheat FAR survey reported 41 genes [23]. We identified 39 strict and 41 core provisional SDR117E loci in Ta. We could verify the published count but could not retrieve a complete accession list with an unambiguous assembly and sequence crosswalk. The correspondence remains unresolved. Equal totals do not establish equal membership. Similarly, ten reported candidates in *Ae. tauschii* [24] lie between our nine strict and eleven provisional loci. No individual locus can be designated newly discovered from these count comparisons.

### Local organization and coding divergence describe different aspects of retention

Nearly half the strict SDR114C loci participated in local relationships. The repeated concentration on chromosome group 2 across wheat and barley is compatible with retention of clustered family members. Three large clusters contribute many edges because a single gene can have several neighbors. Neither an edge nor a connected component uniquely identifies an evolutionary event. Complete subgenome patterns likewise indicate present-day representation without specifying ancestral dosage.

The low group-level dN/dS medians are consistent with coding constraint over the regions compared. Excluding very similar priority pairs removes shallow comparisons, whereas the upper dS cutoff removes many historically classified edges. Omitting gapped columns can also favor conserved regions. These differences, shared ancestry, possible gene conversion and small group counts limit comparisons of selection across families or relation types. The sharp response to one synonymous codon at Td 7A illustrates why a stable phylogenetic split need not yield a stable rate ratio.

### Chromosome history changes the interpretation of the two SDR117E positions

The combined gene order, sequence and tree evidence is consistent with coexistence of the 4A and 7A configurations in the tetraploid wheat lineage. The two extant tetraploid materials provide evidence about distribution today. They cannot directly date ancestral coexistence. The second Svevo assembly reduces concern about a single assembly artifact without adding a separate germplasm replicate.

The group-7 affinity of the 4A neighborhood and the overlap with the published 4AL–7BS interval give a concrete alternative to duplication within the A lineage. A homoeolog could have been retained on a relocated chromosome segment [6,29–32]. Earlier comparisons of 7BS and 7DS [29], ancestral reconstruction supporting reciprocal exchange [30] and chromosome-scale sequence comparisons [31,32] constrain the history of the region. They do not by themselves identify the path of this SDR locus. A duplication with subsequent movement or differential retention of older copies remains possible.

Our sample lacks a direct diploid B-lineage comparator. The unrooted trees do not polarize the relationship, and projection of separate anchors does not connect the gene to a particular exchange junction. Thus the specific donor, direction, number of events and formation mechanism remain open. The two within-reference rate estimates could reflect shared evolutionary history.

### Sequence correspondence sets limits on functional interpretation

Organ peaks provide hypotheses about developmental context. Stage sampling, tissue composition and read assignment among similar copies could each affect the 4A and 7A profiles [5]. Provider means and standard deviations do not support a test of differential expression. Zeros in Kronos endosperm apply only to the measured entries and samples.

The published 4AL localization of TaFAR1 [25] already establishes a FAR precedent on this arm. That location alone cannot identify the focal 4A gene. The exact TaFAR4 match connects a specific reference protein to a tested sequence [8]. Its spike profile cannot establish the active isoform or endogenous product spectrum. The two near matches to TaFAR2 illustrate why similar sequences can motivate functional questions without resolving them.

Overlapping upstream intervals, correlated TF matrices, annotation-derived boundaries and the uniform sequence background limit interpretation to model matches. The correction applies within each of 1,610 matrix and window combinations. GO and KEGG enrichment describes eligible annotated subsets. Sequence evidence can contribute both to family assignment and to annotation transfer, so the strong FAR and wax signals supply limited independent evidence of enzyme function.

## Conclusions

The most persistent contrasts were the architecture of SDR117E and SDR368C and the concentration of local SDR114C relationships on chromosome group 2. Apparent absences and some tree and rate comparisons depended on annotation and protein choice. The 4A and 7A configurations are consistent with coexistence in the tetraploid lineage, but chromosome history leaves their homology class unresolved. Sequence identity links one reference protein to published TaFAR4 activity.

## Data Availability

Table 1 identifies the assemblies. The atlas and endosperm data are available under PRJEB5314 and GSE216253. Tables S1–S9 retain the archived fields. The accompanying [revision tables](../supplement/revision/README.md) provide the interpretation and crosswalks. The analysis baseline is b47783203f023b82e1a64482fa4135d3b8f42e04 and the original layout is 047c2016188162e8a37fbb077717c652a224d85e. The present local revision (05E-3B) derives from review snapshot 4b1274f5015ec7d5e0c25594757f9f21b65897e7 and is identified by its own file manifest. Large provider archives require separate retrieval.

## Code Availability

The [WheatFamily-Agent repository](https://github.com/songsofdawn/wheatfamily-agent) contains the historical analyses. The revision package contains the plotting, table and validation scripts, [execution record](../run_manifest.json) and [file checksums](../sha256_manifest.tsv). The release test checks designated text inputs under LF and CRLF conventions and all binary inputs byte for byte.

## References

{refs}
"""


leg=[x for x in read(L/'figure_legends_final.md').splitlines()if x.startswith('**Figure')]
leg[0]+=' Strict and core counts by material appear together in Figure S1.'
leg[1]+=' E denotes the evidence model and T the historical tree input.'
leg[2]='**Figure 3. Chromosome distribution and local relationships.** (A) Positions of 306 strict loci. The other ten were unplaced. (B) Complete subgenome sets and verified reciprocal detections. The 179 slots represent 176 distinct loci (143 strict slots at 143 loci and 36 provisional-only slots at 33 loci). Ten strict Ta sets also occur among the 15 expression triads. (C) The 125 historically classified edges involve 121 loci. The 123 local edges connect 117 loci in 44 clusters. Two other pairs have unresolved ancestry. Edges and clusters cannot be equated to evolutionary events.'
leg[3]='**Figure 4. SDR117E on wheat chromosomes 4A and 7A.** (A) Full-tree leaf sets, SH-aLRT ranges and UFBoot support across seven scenarios. Row numbers refer to Figure S2B. The 7A side contains four leaves. (B) Exons of evidence models. The Td 7A tree uses .1 and the primary rate comparison uses .8. (C) Genomic counterparts and ordered flanks. Svevo versions represent one cultivar. (D) Published 4AL–7BS bounds [6] located by anchor starts in Zavitan release 63. These observations are consistent with coexistence in the tetraploid lineage. They leave the origin of the two copies unresolved.'
leg[4]+=' The peak denominators in family order are 30, 37, 15 and 3. Z denotes Zadoks growth stage.'
leg[6]+=' In S2B the colored bands mark rows 51–52 (Ta and Td 4A) and 55–58 (Ta, Td, Tu and Tdic 7A). Display rows start at 1. T denotes tree input and E the evidence model.'
leg[7]+=' E denotes the evidence model, R the official representative and T the tree model.'
leg[8]=leg[8].replace('Phase 05B-4 focal','Full-tree focal')+' Rows 51–52 and 55–58 of S2B identify the respective two- and four-leaf sides. A1 repeats the alignment, A3 changes the Td 7A model and A4 applies a paired mask.'
leg[10]=leg[10].replace('Phase 04E comparative','Comparative')+' The two unresolved edges retain their historical labels in Table S4. Panel D includes 11 of 14 comparisons with both endpoints mapped separately. Nine reuse three nearby coordinates. Zavitan versus rye recovers the published bounds [6].'
leg[12]=leg[12].replace('three stage means','three copy means in the same condition')+' Grey denotes a total below 1 TPM. Asterisks mark the ten exact Ta gene-set matches to complete strict groups. Z denotes Zadoks stage.'
leg[13]=leg[13].replace('Candidate positions','Model hits').replace('Coincident positions','Coincident hits')+' Model, strand and position define each hit. The 8,247 and 4,489 hits collapse to 6,044 and 3,445 distinct locus and endpoint combinations, respectively. Overlapping intervals may remain.'
leg[14]+=' In B, the first three significant Ta combined terms in source order were combined with GO:0080019, GO:0016491, GO:0047928, GO:0006629 and GO:0005829 if significant, deduplicated, sorted by q and capped at six. This selection excludes GO:0102965 despite its third-place q rank. Panel C shows up to six significant pathways ordered by q. SDR117E supplies all 39 effective BP targets and all 39 MF hits for GO:0080019.'
write(U/'figure_legends_final.md','# Figure legends\n\n'+'\n\n'.join(leg))
with (U/'figure_index_final.tsv').open('w',encoding='utf8',newline='')as h:
 w=csv.writer(h,delimiter='\t');w.writerow('figure PDF SVG PNG drawing evidence'.split())
 for k in '1 2 3 4 5 S1 S2A S2B S2C S2D S3 S4 S5 S6 S7 S8 S9 S10'.split():
  changed=k.startswith('S2')or k in '3 4 S4 S6 S8 S9 S10'.split()
  root='figures/'+('main/'if k.isdigit()else 'supplementary/')+'Figure_'+k
  w.writerow([k,*[root+'.'+x for x in ('pdf','svg','png')],('' if changed else '../layout/')+'scripts/figures.py',(''if changed else '../layout/')+'figure_data/'+k+'.json'])
s=read(L/'supplement/README.md')
s='# Supplementary materials\n\nThe [revision tables](revision/README.md) accompany all nine historical bundles. Historical segmental labels denote the two unresolved cross-chromosome pairs. Refer to the revised interpretation when using the archived workbook and tables.\n\n'+s.split('\n',2)[2]
for j,c in enumerate(leg[5:],1):
 s=re.sub(r'^\*\*Figure S'+str(j)+r'\..*$',lambda m:c,s,flags=re.M)
s=s.replace('Candidate duplication edges,','The 125 archived edges include 123 local candidates and two unresolved pairs. The 179 verified slots represent 176 distinct loci. Edges,').replace('Both nominal lengths are included.', 'Distinct intervals number 6,044 at 2 kb and 3,445 at 1 kb.')
write(U/'supplement/README.md',s)
o=U/'supplement/revision'
write(o/'README.md',"""# Interpretation and crosswalks

Use these tables with the archived S1–S9 files and field dictionary. Each file is tab-delimited. Missing, unresolved and untested are distinct from measured zero. Reference codes follow Table 1.

- S1–S2. Family entry and calibration describe selection. Cohort counts include strict loci in the broader set. GA domain hits and 50% model coverage are separate criteria. The Ta117E list contains current loci only. Shi et al. [23] membership is unresolved for all rows. Leaf display rows equal source order plus one.
- S3–S4. Downgraded pairs recur across nested cohorts. Slots may reuse targets. The interpretation table retains the archived pair identifier and label. P1995 and P2652 are cross-chromosome relationships of unresolved origin. Only local edges enter connected clusters.
- S5–S6. Rate flow flags can overlap. Leave-one-group ranges are descriptive. Model .1 is the original Td 7A pairing and T sequence, .8 the E model. Published anchor coordinates [6] refer to Zavitan. The independent locus and flank tables refer to the same Svevo cultivar in a second assembly. Separate liftovers are not continuous junction evidence.
- S7–S9. Compare the atlas with and without six flagged mappings. The triad crosswalk records exact equality to Ta members of complete strict groups. Intervals merge identical genomic endpoints at one locus, irrespective of strand and model. GO selection identifies plotted terms within significant combined Ta terms. Each FAR peptide row compares a specific construct and reference protein.

"""+'\n'.join('- ['+p.stem.replace('_',' ')+']('+p.name+')' for p in sorted(o.glob('*.tsv'))))
t+="""
## Supplementary Materials Index

[Supplementary files](../supplement/README.md) include nine archived data bundles, a workbook, full field definitions, revised crosswalks and a combined figure PDF. Figure S2 spans four sheets. The complete [legends](../figure_legends_final.md) give display rules.

### Supplementary figures

"""
for c in leg[5:]:t+=c.split('**')[1]+'\n\n'
t+='### Supplementary tables\n\n'
for r in csv.DictReader((E/'supplement/sources.tsv').open(encoding='utf-8-sig'),delimiter='\t'):t+='Table '+r['table_id']+'. '+r['title'].replace('duplication edges','historical candidate edges')+'.\n\n'
for i,c in enumerate(leg[:5],1):t+=f'![Figure {i}](../figures/main/Figure_{i}.png)\n\n'+c+'\n\n'
t=t.replace('each segmental comparison retained the pair as unit','we reported the two unresolved comparisons individually').replace('both below the dS eligibility floor in terms of synonymous divergence','with dS below the eligibility floor in both comparisons').replace('Phase 04A','04A').replace('Phase 04D','04D').replace('Phase 04E','04E').replace('in family order','in family order')
write(M/'manuscript_revised.md',t)
