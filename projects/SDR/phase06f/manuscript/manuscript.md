# Spatial organization and annotation-dependent inference of short-chain dehydrogenase/reductase family evolution in Triticeae

## Abstract

A cluster of genes can survive several speciation events, whereas a single incomplete model can make a family appear absent from a genome. How much of the variation in short-chain dehydrogenase/reductase (SDR) organization across Triticeae reflects recurrent observations of inherited neighborhoods or differences in annotation?

We compared four families across seven reference genomes, tracing 316 strict loci within a core provisional set of 393. We sampled from 375,806 coding loci, matching material, subgenome, local coding density, relative position and sequence quality. We additionally fixed chromosome totals when testing proximity.

Of 110 placed SDR114C loci, 78 occupied homoeologous group 2 (70.91% versus 18.08% expected).

Half had a family member within ten coding ranks on the same chromosome (55/110, 50.00% versus 9.73% expected). Both tests gave Holm-adjusted P = 0.00032.

Concentration persisted after removal of three large clusters. When we merged neighborhoods across lineages into 14 equally weighted blocks, both 95% resampling intervals included zero.

Two well-supported gene-tree splits spanned multiple lineages. All eight segments containing both copy groups retained the same relative order after orientation correction, supporting inheritance of neighboring copies.

For SDR368C, six loci in two references with zero strict assignments yielded complete candidate reading frames. A separate assembly of Aegilops tauschii AL8/78 reproduced both local intervals exactly, spanning 2,471 and 885 bp.

Including just these two candidates would raise strict-based occupancy from five to six references. Full transcript structures remain unresolved for all six candidates.

These observations connect the spatial concentration of SDR114C to the persistence of local copy order while showing why strict counts alone cannot establish evolutionary loss of SDR368C.

**Keywords** Triticeae, short-chain dehydrogenase/reductase, microsynteny, homoeology, gene duplication, structural annotation

## Introduction

Short-chain dehydrogenases/reductases (SDRs) couple a conserved framework for cofactor binding to diverse substrate interactions [1, 2]. This combination makes family membership informative about evolutionary relationships but often insufficient to predict the reaction of an individual protein. Plant inventories have traced the diversification of numbered SDR families across deep splits in land plants [3]. Within grasses, closely related genomes offer a different opportunity. They allow comparison of the positions of family members relative to their neighbors and of the coding models assigned to corresponding stretches of DNA.

Fatty acyl-CoA reductases (FARs) illustrate both the biological interest of these comparisons and the difficulty of linking names to sequences. Experiments in wheat and its relatives connect individual FAR proteins to the production of primary alcohols [4, 5, 6, 7]. An earlier preprint catalogued wheat FAR genes and compared expression profiles [8]. A family name, chromosome arm or expression peak alone cannot identify the reference isoform corresponding to a previously assayed construct. The same distinction matters for evolutionary comparisons, where alternative transcripts can change a protein alignment without changing the underlying number of loci.

Genome duplication and hybridization bring related chromosomal segments together in polyploid wheat [9, 10, 11]. Local duplication can also increase copy number within a segment, as suggested by genome-wide analyses of gene duplication in Triticeae [12]. These processes leave superficially similar patterns in a catalogue. A neighboring pair in a diploid can recur on related chromosomes in several polyploids if the pair predates their divergence. Conversely, separate local gains can place similar proteins near the same conserved genes. Rearrangements involving wheat chromosome 4A further complicate the use of physical chromosome labels to assign ancestry [13, 14, 15, 16].

Two spatial questions arise. Does a chromosome group contain more family members than expected given the distribution of coding genes? Within chromosomes, do those members lie unusually close to one another? A high count on one chromosome increases opportunities for proximity even if positions are otherwise exchangeable. The second comparison therefore needs to preserve the observed chromosome totals. Neither comparison alone distinguishes many independent gains from repeated sampling of a single inherited array. That distinction requires information about local gene order and the relationships among the copies.

Apparent absence poses the complementary problem. A screen that requires complete coding models can exclude a locus when a start site shifts, an exon is missing or a sequence gap interrupts a gene. Updated assemblies of durum wheat, the wheat D-genome relative Aegilops tauschii and wild emmer provide opportunities to examine these possibilities [17, 18, 19]. A second assembly can establish the presence of a stretch of DNA in the same accession. Its agreement with a predicted open reading frame leaves open which exon boundaries and translation start are used in vivo.

We asked which features of SDR organization persist across seven Triticeae references as the unit of comparison changes from protein to locus to linked neighborhood. We compared four families under nested inclusion criteria. Initial inspection drew our attention to the spatial concentration of SDR114C and the absence of strict SDR368C assignments in two references. We revisited those patterns in the same genomes, using matched genomic opportunities and local phylogenetic comparisons for the former and testing alternative coding structures against independent sequence evidence for the latter.

## Materials and Methods

### References and assignment of protein models to loci

We used official Ensembl Plants release 63 assemblies, GFF3 annotations, coding sequences (CDS) and protein sets (Table 1) [20]. We identified a locus by reference material, assembly and original gene ID. The v0.3 screen used profile and sequence-similarity evidence across all official protein isoforms before integrating assignments at the locus level. We screened profiles with PyHMMER 0.12.3 and used BLASTP 2.17.0+ for sequence comparisons where applicable. S1 documents the separate Chinese Spring search and reference sets. The strict subset required high-confidence identity, formal family support, an apparently intact protein and complete CDS, no disqualifying residue-integrity warning or unresolved family, isoform or non-SDR competition, and a compatible core domain or FAR architecture. The latter required both PF07993 and PF03015 at the archived Pfam gathering cutoffs with ≥50% model coverage each. The 316 strict loci constituted the primary cohort. We used the larger core provisional set of 393 loci to test sensitivity to inclusion criteria.

We selected families with at least one high-confidence assignment carrying formal family support in each reference and at least one strict member in the pooled collection. We retained all provisionally accepted loci of the selected families for sensitivity analyses. The assignment step combined sequence similarity, family profiles and competition among assignments. Development data for models B10, B12, B13 and B27, in the order shown in Table 1, contained 11, 2, 4 and 3 target clusters. We distinguished reconstructed profiles from original models and kept development comparisons separate from independent controls (S1). For SDR460A we compared the original architecture criterion with a requirement for B32 support and PF05368 above the gathering threshold at ≥60% model coverage, then removed the architecture requirement. All other exclusions remained in force.

Gene, transcript and protein identities were linked through official GFF3 ID and Parent fields and the sequence registry. We used the frozen evidence model (E) for structure summaries and tracked the official representative model (R) and historical tree model (T) separately. Exon and CDS segments were reconstructed strand-wise with GFF3 phase and checked against official CDS and peptide translations. Archived Pfam gathering-threshold calls and fixed sequence motifs were assessed in each model's own coordinates. Abundance used a denominator of 1,000 deduplicated same-release coding loci or one megabase of matching assembly sequence. A coding locus required a same-sequence, same-strand transcript with valid CDS phase fields and linked official CDS and protein IDs. Primary-chromosome densities used matched chromosome lengths and coding counts, with unplaced loci tabulated separately.

Archived unrooted maximum-likelihood (ML) trees included selected protein models and documented reference tips. Alignments used MAFFT v7.526 with `--auto --thread 1`. IQ-TREE 2.4.0 ModelFinder chose among LG, WAG, JTT, VT, Dayhoff and PMB with optional site-rate models by BIC [21, 22, 23]. Strict-tree models in family order were JTT+I+G4, JTT+R4, JTT+R2 and WAG+G4. Joint support required SH-aLRT ≥80 and ultrafast bootstrap ≥95, each from 1,000 replicates. Model sensitivity compared realigned controls with E replacement under fixed substitution models and seed 31523, using normalized unrooted Robinson–Foulds (RF) distance and split retention. The Td 7A paired mask retained shared residue-coordinate columns with ≥80% occupancy among unchanged tips and a residue in both alternative Td models. Tip-linked displays use the actual T model (S2).

### Homology evidence and local relationships

The initial screen queried longest official proteins at up to 12 coding loci flanking either side of a focal locus. Candidate flanking matches required ≥50% identity and ≥70% reciprocal coverage. We evaluated unique reciprocal flanking matches and required at least two ordered anchors on each side, allowing reverse order. Focal-family loci were excluded as anchors. Target proteins required ≥35% identity and ≥55% reciprocal coverage. Candidate orthology combined bilateral collinearity with the archived tree and evaluation of provisional competing copies. We replayed the 19,847 query–database combinations reaching the output cap using DIAMOND 2.2.9 with uncapped target output, retaining the original settings and unsaturated rows [24]. We used the uncapped analysis for pair inference and retained the original results for sensitivity comparisons.

We collapsed repeated records to unordered pairs of assembly-qualified loci. On each chromosome we sorted coding genes by start, end and original identifier. We distinguished adjacent pairs from those separated by two to ten ranks. An edge linked the endpoints of a local relationship, and a cluster comprised a connected component with at least two members. We retained the two historical cross-chromosome assignments separately because the ancestral identity of the segments was ambiguous. A locus could participate in multiple edges but contributed only once to the fraction of loci with a partner. We also compared complete subgenome representation within candidate groups with the more restrictive three-link criterion for bread wheat expression triads (S3).

Priority homology pairs had strict endpoints, bilateral collinearity, shared candidate-group membership and no unresolved closer competitor under the archived evidence rule. E sequences were checked by hash. After removal of verified terminal stops, proteins were aligned using MAFFT v7.526 (`--globalpair --maxiterate 1000 --thread 1`) and back-translated. Columns with a gap in either sequence were removed. Main criteria required ≥150 comparable codons and ≥80% coverage of each model, with a diagnostic floor of 100 codons and 70%. Pairwise CODEML in PAML v4.10.10 used runmode −2, F3×4 codon frequencies and free kappa and omega [25]. The best likelihood of three runs (starting kappa/omega 2.0/0.4, 1.2/0.1 and 5.0/1.5) was retained with start-point, convergence, boundary and precision checks. Formal rates required 0.01 ≤ dS < 2 and at least five synonymous changes averaged across shortest stop-free codon paths. Ratios were undefined for identical compared CDS or zero dS. We compared YN00 and Biopython 1.88 NG86 on the same alignments.

We first summarized eligible priority pairs by their median within each candidate group, then took the median across contributing groups. We evaluated local relationships within clusters and recorded exclusions due to shallow divergence or high synonymous divergence separately (S4).

### Matched tests of chromosome occupancy and proximity

For spatial comparisons we used primary chromosomes and restricted the opportunity set to coding loci with protein information and evaluable genomic sequence. Relative position was the gene midpoint divided by chromosome length. Local density counted coding midpoints within 1 Mb on either side. We assigned relative positions to deciles and density to quintiles within material and subgenome, keeping equal densities together by their lower rank. A high-quality locus had no N in its span and at least one protein beginning with methionine, containing standard residues and lacking internal stops. We retained other evaluable loci in a separate stratum. These criteria approximate the opportunity to detect an intact model.

For each family, model A preserved its counts within combinations of material, subgenome, position, density and quality. Within each stratum we sampled that many distinct coding loci uniformly without replacement. We recorded the fraction of sampled loci on each of seven homoeologous chromosome groups. Model B also held chromosome identity fixed and recorded the fraction with another sampled locus at a coding-rank distance of one to ten on that chromosome. We allowed the same configuration to recur across draws. A trial of 199 draws and checks of stratum capacity preceded the main simulations. No occupied cell required pooling in the main tests.

We estimated one-sided probabilities from 99,999 draws per family and model as the number of draws reaching or exceeding the observation plus one, divided by 100,000. Holm adjustment covered the 28 group comparisons and four partner comparisons together. We report observed fractions relative to simulation means. The protocol followed exploratory sampling of the same seven references. Its fixed choices therefore assess conditional robustness. For SDR114C we ran 9,999 draws per model in each of 41 sensitivity settings, including tied choices of large clusters, omitted lineages, altered rank limits and broader inclusion (S7). For cluster deletions we excluded the entire interval between outermost members from eligible positions while retaining the original coding ranks.

### Accounting for linked neighborhoods

We began with local clusters and singleton loci. Between materials or subgenomes we linked same-group neighborhoods with compatible orientation and ordered anchors on both sides outside the cluster. We excluded provisional SDRs from anchors and rejected conflicting one-to-many local anchor matches. Competing focal assignments remained admissible. We considered local components alone, merged connected components within A, B, D, H or R lineages, then allowed all qualifying links across lineages. We assigned T. urartu to A and Ae. tauschii to D for these comparisons.

For each SDR114C locus we subtracted its matched simulation expectation from its indicator for group 2 or partner presence. Within a simulation stratum, labels were randomly assigned to sampled positions. We averaged differences within each connected block and then across blocks with equal weight. We resampled whole blocks with replacement 2,000 times per definition and used the 2.5th and 97.5th percentiles of the resulting means. This changes the target from the average locus to the average block under a specified linkage rule. We lacked a comparable map of inherited blocks for the entire genomic background.

### Gene trees, local order and additional materials

For the group 2 comparison we aligned the 78 strict SDR114C proteins with MAFFT, retained sites with ≥70% occupancy and projected their codons onto the retained columns. We fitted amino acid and nucleotide models with IQ-TREE, comparing JTT, WAG and LG or HKY and GTR, with equal rates or four gamma categories. BIC selected JTT+G4 for 306 of 470 protein columns and GTR+F+G4 for 918 aligned nucleotides. We included identical sequences as separate tips and repeated tree inference with alternative isoforms and with 104 provisional group 2 loci plus ten external candidates. Each analysis used 1,000 ultrafast bootstrap replicates.

We examined splits containing either of two neighboring T. urartu copies and spanning the A, H and R lineages. To compare trees of unequal size we restricted the sides of actual splits to the strict tip set, recording additional leaves separately. We compared order in segments containing both groups using flanking anchors to orient each segment. For least-common-ancestor reconciliation we collapsed branches below 95% bootstrap support and varied barley and rye rooting choices and two simplified lineage topologies. We also inspected three consecutive 102-column windows without bootstrap tests and compared alignments after selecting more complete isoforms (S8).

We examined two additional materials for local correspondence, Ae. longissima SAMC490532 (GWHBFXT00000000.1) and bread wheat cultivar Jagger (GCA_903993795.1, chromosome 2A sequence LR862511.1) [26, 27]. We required both sequence and domain thresholds of the B10 profile. Flanking comparisons extended 20 coding ranks on either side of focal clusters. Reciprocal best protein matches had to span ≥60% of both sequences without a tie across genes. Two or more distinct candidate loci between bilateral anchors constituted local support. The forward Jagger search was restricted to chromosome 2A. We checked its candidate translations against genomic DNA, including strand and CDS phase.

### Candidate coding structures and count scenarios

We examined six prespecified SDR368C candidates from a screen of 36 provisional-only core loci in Zavitan and two in AL8/78. Three further loci served as exploratory checks and 29 were outside the targeted reconstruction. For each focal locus we compared the initial Chinese Spring-guided coding projection with a local protein-to-genome alignment of both strands of the original interval. The second algorithm received the guide protein and sequence window without the initial exon boundaries. It scored identical and different residues +3 and −3, respectively, penalized amino acid gaps by 7 and allowed GT–AG introns of at least 40 nt at a cost of 12. It considered all three splice phases and extended the alignment by up to 300 nt at either end to seek an in-frame start and stop without crossing ambiguous bases or intervening stops.

We required agreement in segment coordinates and nucleotide sequence, an ATG start, an in-frame stop and no ambiguous or internal stop codons. We reapplied relevant identity, architecture, competition and completeness criteria to the candidates. We checked interval sequence and flanking correspondence in AL8/78 v6.0 (GCA_002575655.3) [18]. For the newer Zavitan resource (GWHHHUI00000000.1) we distinguished lifted annotations, overlapping gene predictions and released sequence files from direct extraction of genomic DNA [19]. We checked recurring coordinate offsets against both projected endpoints, keeping the left endpoint as the primary comparison (S10).

For the focal Zavitan 2B model we searched prefixes of ten read files from eight runs, comprising 2,849,511 read ends. We seeded alignments in both directions with exact 21-mers and retained the longest continuous segments of at least 60 nt with base qualities ≥20 and at most one mismatch. We searched both halves of each segment for alternative placements in same-material cDNAs and candidate sequences, allowing one mismatch across the segment. This screen misses unannotated or gapped competitors. Selective sampling precludes expression estimates. We required distinct fragment starts for replicated junction support and assessed evidence for a complete transcript separately from local matches.

We counted each original locus once. The first scenario added to the strict set only candidates with concordant reconstructions, passing targeted rule checks and independent assembly support. A second scenario assumed that all six qualified. We kept the original provisional set as a separate comparison. Neither scenario altered the reference annotations or the underlying classification (S9).

### Chromosomal and functional context

We integrated local 4A and 7A tree splits and isoform sensitivity with flanking gene order, locus coordinates and independent Svevo Rel.2.0 alignments [17]. The local workflow examined ±20, ±50 and ±100 coding genes or ±1 and ±5 Mb, with reciprocal unique top-scoring anchors requiring ≥50% identity and ≥70% reciprocal coverage. An extended ±260-gene screen for chromosome-group switches was compared with separately aligned endpoints in Svevo Rel.2.0 (S6). All main durum denominators derive from Svevo v1.

We compared the transcript starts in the original wild emmer block table [13] with release 63 gene coordinates, retaining transcript suffixes and one-based positions. We measured the displacement of the published focal transcript from the distal of the two starts bracketing the rearrangement.

For Chinese Spring we compared peak organs across 15 developmental condition means in the WheatOmics atlas (PRJEB5314) [28], retaining complete profiles with a maximum of at least one transcript per million. We counted tied organs once each and repeated the summary after removing model conflicts. Supporting analyses used strand-aware 1 and 2 kb upstream windows truncated at coding neighbors, JASPAR plant profiles [29], and eligible annotation backgrounds for Gene Ontology and KEGG [20, 30]. We controlled false discovery rates by the Benjamini–Hochberg method within each profile and window size or each reference, cohort and annotation domain [31]. S5 gives background counts, profile thresholds and separate developmental comparisons [32, 33].

We translated archived ENA CDS features for the published TaFAR2, TaFAR3 and TaFAR4 constructs (AIZ97193.1, AMR68893.1 and AMR68894.1), checked full peptide identity against the official Chinese Spring proteome and screened for near matches with BLASTP 2.17.0+ (SEG, one HSP per target, E ≤10⁻¹⁰, cap of 50) [4, 34]. Near-best hits required ≥95% of the best bit score and ≥90% coverage of both proteins. We used the original experimental assay context for each tested sequence.

We compared this construct panel with an expanded sequence collection and examined the names in the earlier wheat FAR preprint [8]. We required an original sequence or a traceable identifier across releases for individual assignments.

## Results

### Family composition and genomic architecture

Four families met the pooled selection criteria. Of 5,291 candidates, 2,547 loci were provisionally accepted across the broader screen. The four focal families accounted for 393 of these loci, including 316 that passed the strict criteria (Table 1, Figure 1). SDR117E contributed the largest number of strict members and SDR368C the fewest. The difference between inclusion rules was particularly pronounced in wild emmer, where 29 of 65 provisional focal loci passed the strict screen. Across all materials, 306 strict and 381 core provisional loci mapped to primary chromosomes.

**Table 1. Reference versions, strict locus counts and coding denominators.** Family counts include unplaced loci. Coding denominators are deduplicated within the matching release.

| Reference, assembly and annotation | 114C | 117E | 119C | 368C | Total | Coding loci |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| *Triticum aestivum*, Chinese Spring (Ta), IWGSC RefSeq v2.1, GCA_018294505.1, 2018-04-IWGSC/2023-06 | 35 | 39 | 15 | 6 | 95 | 106,190 |
| *T. turgidum* subsp. *durum*, Svevo (Td), Svevo v1, GCA_900231445.1, 2017-05-Svevo.v1 | 22 | 30 | 6 | 3 | 61 | 66,545 |
| *T. turgidum* subsp. *dicoccoides*, Zavitan (Tdic), WEWSeq v1.0, GCA_002162155.1, 2017-05-WEWSeq | 11 | 13 | 5 | 0 | 29 | 62,569 |
| *T. urartu*, G1812 (Tu), Tu2.0, GCA_003073215.1, IGDB_Final | 11 | 12 | 5 | 1 | 29 | 41,449 |
| *Aegilops tauschii*, AL8/78 (Aet), Aet v4.0, GCA_002575655.1, 2017-10-UCD/2017-10 | 7 | 9 | 4 | 0 | 20 | 39,614 |
| *Hordeum vulgare*, Morex (Hv), Morex V3, GCA_904849725.1, 2021-04-JHI | 14 | 19 | 5 | 3 | 41 | 35,825 |
| *Secale cereale*, Lo7 (Sc), Lo7, GCA_902687465.1, Feb2019.HC | 11 | 20 | 5 | 5 | 41 | 34,441 |
| **Strict total** | **111** | **142** | **45** | **18** | **316** | — |

The four families differed in the way their coding sequences were partitioned. Across 784 transcript models associated with the strict loci, we used one evidence model per locus to avoid weighting genes by the number of annotated isoforms. Median exon counts were 5, 10, 6 and 1 for SDR114C, SDR117E, SDR119C and SDR368C, respectively. Corresponding median protein lengths were 308, 498, 351 and 290.5 residues. SDR117E retained the longest median protein and SDR368C a single-exon median under broader inclusion. Both FAR domains met the coverage criteria in all 142 strict SDR117E members by design and in 156 of 171 provisional members. For 56 strict loci the historical family-tree protein differed in sequence from the evidence model. Support for individual splits varied under replacement (S2).

The exclusion of a fifth family depended strongly on the architecture criterion. Among 122 provisional SDR460A loci, none passed all original filters, 98 passed with the alternative domain rule and 105 passed when architecture was ignored. The alternative architecture test alone admitted all six known positive examples examined, compared with none under the original rule. Limited independent negative controls and the use of prior family knowledge in choosing the alternative prevented independent calibration. We therefore kept SDR460A outside the four-family comparison.

The homology comparisons also depended on how competing sequences were handled. Removing the search output cap increased bilateral strict matches from 1,426 to 1,445 but reduced candidate orthology assignments from 353 to 350. Membership of the candidate groups remained stable within each cohort. Ten Chinese Spring groups were shared between the 12 complete strict groups and 15 expression triads. Of 394 priority pairs, 288 passed the alignment and divergence criteria, representing 19 of 26 groups. Family medians of group-level nonsynonymous to synonymous rate ratios ranged from 0.0677 to 0.1288 over eligible aligned regions (S3, S4).

### Non-random spatial organization of SDR114C

Group 2 carried 78 of the 110 placed SDR114C loci (Figure 2). One of 111 strict members, TuG1812S0002844800.01, was unplaced. Against 375,806 coding opportunities on 77 chromosomes, the observed group 2 fraction of 70.91% was 3.92 times the matched expectation of 18.08%. Thus the concentration exceeded that expected from the distribution of coding genes in comparable genomic settings.

Clustering remained evident when each chromosome retained its observed SDR114C count. Of 110 loci, 55 had another member within ten coding ranks, giving 50.00% against a mean of 9.73% and an observed-to-expected ratio of 5.14. The 55 loci formed 17 clusters joined by 79 local edges. These edges represent overlapping pairs. Across the four families, separating two unresolved cross-chromosome relationships from 125 historical pairs left 123 local edges involving 117 loci in 44 clusters.

For each of the two SDR114C comparisons, none of the 99,999 sampled configurations reached the observed fraction. Both one-sided probabilities were 0.00001 before adjustment and 0.00032 after Holm adjustment. Nine of 32 adjusted probabilities were below 0.05. SDR119C also showed enrichment on group 2 (17/44, adjusted P = 0.0105). Both SDR119C and SDR117E showed excess local partners (14/44 and 43/134, respectively, adjusted P = 0.00032 for each). For SDR368C the corresponding group 2 and partner tests gave adjusted P = 0.30734 and 0.08763.

Three clusters on T. urartu chromosome 2, rye 2R and Chinese Spring 2A accounted for 35 of the 79 SDR114C edges. Removing their spans excluded 18 coding opportunities, including 16 target loci. Among the remaining 94 loci, 62 occurred on group 2 and 39 had a partner, against expectations of 18.56% and 6.49%, respectively (Figure 3). The remaining 44 edges joined 14 clusters. All six choices among tied leading clusters yielded the same observed counts. Widening inclusion to 144 placed provisional loci gave 104 on group 2 and 79 with partners. At rank limits of five and twenty, 55 and 57 strict loci, respectively, had partners (S7).

### Shared ancestry and retention of neighboring SDR114C copies

The estimated excess declined as linked neighborhoods were given a single vote. With 72 local blocks, including singletons, the mean excess was 37.40 percentage points for group 2 (95% resampling interval 26.05 to 48.55) and 19.24 for partners (10.53 to 28.72). We used 853 qualifying links to examine broader definitions of shared history. Merging within lineages left 43 blocks, with excesses of 33.25 (18.83 to 47.77) and 16.90 (7.75 to 27.93) percentage points. Allowing links across lineages left 14 blocks, one containing 42 loci. Both intervals then included zero, at 17.81 (−3.46 to 44.59) and 10.76 (−0.96 to 25.66) percentage points (Figure 3). Large arrays and their relatives thus contributed disproportionately to the locus-level pattern.

The group 2 trees distinguished two sets of copies that each spanned several lineages (Figure 4). Group I comprised 11 strict loci from A, B, D, H and R. Group II comprised eight from A, B, H and R. In the main protein, codon-projected nucleotide, isoform and expanded trees, with 78, 78, 116 and 114 tips, respectively, support for group I was 100% throughout. Group II received 99%, 100%, 100% and 99%. The absence of a strict D representative from group II leaves its history in D unresolved.

The two groups occurred together in eight segments. In each, both members belonged to the same local cluster and group I preceded group II after orientation correction. Barley 2H carried them in reverse genomic order relative to T. urartu, consistent with the orientation of the flanks. The remaining group I members were AET2Gv20830900, TRIDC2BG056480 and TraesCS2D03G0841800. The joint occurrence of corresponding splits and conserved relative order supports retention of neighboring ancestral copies across lineages.

Individual assignments were less secure. Both focal T. urartu genes shared four anchors on each side with TraesCS2A03G0902900. That Chinese Spring locus had six T. urartu candidates, and each T. urartu copy had five A-subgenome candidates in Chinese Spring. The 121,359 bp between the T. urartu genes included 1,000 unresolved bases. Across the clustered SDR114C loci, five of 55 gene spans and 14 of 38 intervals between consecutive members contained Ns. These ambiguities limit the resolution of local order into unique orthologous pairs or continuous sequence across an array.

Sequence choice affected finer relationships. The T. urartu 4205 model ending in .T02 differed from the Chinese Spring 0903600 protein at 12 of 305 comparable residues. The .T01 protein was identical, with one nucleotide difference in the coding sequence excluding the stop. A post hoc coverage comparison replacing 17 proteins and dropping one low-coverage locus retained support of 100% and 99% for the two groups. One internal six-tip split within group II had only 93% support in the main tree. Across 68 reconciliations, candidate duplication nodes ranged from ten to eleven for protein trees and ten to twelve for nucleotide trees. Root choice and missing representatives precluded a unique event count (S8).

Additional genomes supported local recurrence. Of 37,152 Ae. longissima proteins screened, the B10 matches represented ten loci, seven on Chr02. Three occupied coding ranks 3626, 3627 and 3629 between conserved flanks. Jagger chromosome 2A contained seven distinct candidates flanked by 13 and 18 anchors. All seven coding sequences reconstructed from the chromosome agreed with the annotated translations. Two reverse matches led to provisional-only Chinese Spring loci, TraesCS2A03G0903000 and TraesCS2A03G0903800. Applying different inclusion criteria to the two cultivars would therefore inflate the apparent contrast. Neither additional material supplied an independent genome-wide test of enrichment.

### Model-dependent apparent absences of SDR368C

Zavitan and AL8/78 had no strict SDR368C assignments, yet all six of their provisional members lay between corresponding flanking genes. Two algorithms recovered the same candidate coding coordinates and nucleotide sequences at all six loci (Figure 5). Each reading frame began with ATG and ended in frame without an internal stop. Both procedures used the same underlying genomic sequence and Chinese Spring guides, so their agreement addresses the reproducibility of the coding projection.

The largest changes involved two wild emmer loci. At TRIDC2AG047110 the 163-residue model already had its own start and stop, but the candidate encoded 284 residues. At TRIDC2BG049700 a 282 nt extension increased the predicted length from 190 to 284 residues. The two chromosome 5 candidates, TRIDC5AG001910 and TRIDC5BG001660, shifted the proposed start downstream by 18 and 42 nt, changing predicted lengths from 300 to 294 and 303 to 289 residues. In AL8/78, AET2Gv20730300 and AET5Gv20030600 shifted by 24 and 36 nt, from 292 to 284 and 306 to 294 residues. For these last four loci, the original cDNAs already contained the candidate coding sequences. Sequence containment cannot identify which ATG initiates translation.

Only the two AL8/78 candidates had support from a second genomic assembly of the same material. The entire 2,471 bp interval on 2D and 885 bp interval on 5D matched v6.0 exactly. For the four Zavitan loci, newer annotation tracks contained corresponding structures, but we lacked matching independent genomic DNA for direct extraction. A recurring coordinate offset in released segments had counterexamples and changed with the projection endpoint (S10). We left its cause unresolved and applied no coordinate correction.

Short reads supported part of the extension at TRIDC2BG049700. One segment covered positions 84–184 in one-based candidate CDS coordinates, leaving the first 83 nt unsupported. Two distinct starts supported the first junction. A read matching the second junction exactly also matched the 2A candidate with one mismatch. Its locus of origin therefore remains ambiguous. Both junctions already occurred in the old model and were 160 nt apart, beyond the span of one 150 nt read end. The available reads cannot establish continuity from the proposed start through both junctions.

The consequence for family occupancy depends on the evidence threshold (Figure 6). SDR368C comprised 18 of 316 strict loci in five references. Adding only the two assembly-supported candidates would yield 20 of 318 in six references. Accepting all six would give an upper bound for this targeted exercise of 24 of 322 in seven. The original provisional set already contained all six, plus one further non-strict locus each in Svevo and T. urartu, giving 26 of 393. Requiring complete transcript support would add none. Full transcript structures and specific protein functions remain unresolved for all six candidates.

### Chromosomal history and functional context

SDR117E illustrates why chromosomal position requires an explicit coordinate reference. Across seven tree settings, a two-tip 4A group from Chinese Spring and Svevo and a four-tip 7A group including T. urartu and Zavitan retained support. Windows of 50 coding loci per side yielded 20 and 18 flanking anchors in Chinese Spring, 12 and 12 in Svevo, and 12 and 10 in Zavitan. Both positions occur in extant tetraploid material, although the Zavitan 4A member was provisional and the 7A member strict. In Zavitan a fixed 1 Mb window yielded zero and four anchors, illustrating sensitivity to local gene density (S6).

Dvorak et al. [13] already assigned TRIDC4AG058480.5 to block 7 in their supplementary table S1, entry 3484. Its transcript starts at 650,758,886 bp on Zavitan 4A, 9,880,997 bp beyond the right bracketing transcript start at 640,877,889 bp (Figure 6). The release 63 gene starts at 650,758,562 bp, giving a displacement of 9,880,673 bp. Our evidence model carries suffix .4. The left anchor gene starts 90 bp before the published .2 transcript. Both coordinates lie distal to the bracket. The local correspondence is compatible with retention on a rearranged segment, while competing matches to 7D, 4A and 7A leave the donor and direction unresolved.

Of the original three published wheat constructs, only the 507-residue TaFAR4 sequence (AMR68894.1) matched a Chinese Spring protein exactly, TraesCS5A03G1240000.1.CDS. The published yeast assay produced primary alcohols with C24 as the predominant chain length [4]. A wider panel of eight published wheat sequences also yielded a unique exact match for TaFAR5. Although all 41 names in the earlier FAR preprint [8] were identifiable, the retrieved records provided no traceable source sequence for any of those names. Individual correspondence to that list remains unresolved.

The spike was the most frequent peak organ among eligible Chinese Spring SDR117E loci, including 18 of 32 after exclusion of model conflicts. All 39 Chinese Spring strict targets with biological-process annotations belonged to SDR117E. Upstream motif hits often shared genomic intervals. We therefore treat the expression, motif and annotation summaries as context for selecting loci for further study (S5).

## Discussion

### An inherited neighborhood can contribute many observations

A concentration on group 2 and an excess of nearby partners describe different aspects of SDR114C organization. The first places much of the family in one homoeologous group. The second shows that even within chromosomes carrying many copies, those copies occupy a restricted set of neighborhoods. Removing the leading arrays left both patterns visible. The occurrence of local clustering in SDR117E and SDR119C makes proximity alone a poor diagnostic of a distinctive evolutionary history for SDR114C.

The dependence on block definition helps explain how a conspicuous pattern can carry limited information about the number of evolutionary changes. Each member of a large array contributes a positive partner indicator. If descendants inherit the array, each descendant contributes another set of positive indicators. Equal weighting of local components reduces the influence of array size. Connecting corresponding components across lineages also reduces the influence of repeated inheritance. Under the broadest rule the data accommodate no mean excess across blocks. This result limits the case for repeated independent concentration across lineages.

Broad merging has a cost. A focal copy with several plausible partners can connect arrays whose histories overlap only in part. A chain of such links can give one very large component the same weight as an isolated gene. Neither the local nor the broad definition identifies a known set of ancestral units. The three estimates describe how much the inference depends on which neighborhoods are treated together. Resolving the intervening sequence and distinguishing alternative homology assignments would allow a more discriminating test of shared history.

### What conserved order adds to gene trees

Genome-wide evidence of recent duplication in Triticeae [12] makes local gains plausible. At this particular neighborhood, however, a model of exclusively recent, separate gains would also have to account for two cross-lineage splits and consistent copy order relative to the surrounding genes. Inheritance of neighboring copies provides a joint explanation. Subsequent gain, loss or exchange could have changed the rest of the array. The evidence identifies a recurring relationship between two groups of copies without specifying the size or boundaries of the ancestral cluster.

Several features constrain that interpretation. The search focused on splits containing the T. urartu pair and spanning selected lineages. Tree variants share sequences, and the flanks used to orient segments also helped identify comparable neighborhoods. Their agreement cannot be counted as a series of independent replications. Isoform choice changes some of the closest sequence comparisons, and unresolved bases interrupt several joins. The local matches in Ae. longissima and Jagger extend the observation to other materials, although shared haplotypes and annotation transfer remain plausible sources of similarity.

Individual members of the region also occur in trait-oriented studies. Zhu et al. [35] discussed expression of TraesCS2A03G0903900 in their analysis of a wheat kernel-number interval. That report places a named gene in a biological context. Our comparison concerns the positions and relative order of multiple copies across references. Neither the spatial excess nor the presence of a gene in a mapped interval identifies the causal gene for a trait.

### Interpreting a zero in a family inventory

The SDR368C comparison exposes two routes to a strict zero. A short model can omit sequence that aligns to a longer relative. Alternatively, a longer annotation can include an upstream extension that prevents it from meeting the same completeness criteria. In the latter case the candidate can be shorter than the published protein. Selecting the longest isoform would therefore leave a systematic ambiguity about coding boundaries.

The improved AL8/78 assembly was developed in part to distinguish assembly discrepancies from biological differences [18]. Here agreement across assemblies anchors the proposed reading frames to genomic DNA in that accession. For wild emmer, the availability of a newer genome study [19] did not by itself supply matched sequence for the intervals evaluated here. Agreement of predicted exon structures can reflect common homology evidence. Even a read that spans a junction exactly may come from a different homoeologue, as the second 2B junction illustrates.

These distinctions matter for ancestral-state inference. Encoding a strict zero as an observed loss would make a reconstruction depend on the treatment of alternative starts and partial models. A more informative record would retain a provisional locus, its local DNA support and the uncertainty in transcript structure as separate observations. A complete transcript spanning the proposed extension and discriminating positions could resolve continuity and locus assignment. Evidence of translation would still be required to identify the start used by the protein.

### Coordinate and functional evidence have distinct limits

The 4A example illustrates a related problem of scale. Work on the 7BS/4AL rearrangement already places the wild emmer model in the relevant block [13, 14]. Our comparison connects that annotation to two present-day positions with unequal support and compares the surrounding genes across materials. Rearrangements reconstructed across Triticeae [15] and accession-specific assemblies [36] also caution against transporting a breakpoint coordinate directly from one assembly to another. The position of the gene within a known block cannot establish the direction of transfer or the ancestral copy state.

Exact sequence identity gives a narrower and more useful connection to experiments. The TaFAR4 match links one reference protein to an assayed construct. Experiments on other FAR proteins address distinct substrates, tissues and genetic backgrounds [5, 6, 7, 37, 38]. Extending the TaFAR4 assay result to neighboring or coexpressed genes would conflate these contexts. The restriction of the Chinese Spring biological-process target set to a single family likewise explains why pooled annotation enrichment provides little independent evidence of a shared function across all four families.

Finally, the four-family comparison is conditional on the available profiles and the architecture rules. The change in SDR460A eligibility shows how strongly those rules can shape which families reach comparative analysis. A broadly representative survey would require independent family-specific controls and comparable annotation quality across materials. The present samples also represent particular accessions and ploidy levels. They cannot estimate population frequencies of structural variants.

## Conclusions

SDR114C occupies unusually concentrated genomic neighborhoods in seven Triticeae references. Conserved relative order and two cross-lineage splits support the persistence of neighboring ancestral copies. The sensitivity to broad linkage leaves the number of independent gains unresolved.

For SDR368C, two candidate coding intervals persist across assemblies of an accession with no strict assignments. A strict zero alone cannot establish biological loss. Together these cases show why comparisons of gene families benefit from recording which neighborhoods share a history and which coding structures remain uncertain.

## Data Availability

Table 1 and S1 identify the public assemblies and annotations. Additional accessions and interval coordinates are given in Methods and S6–S10. The accompanying tables contain derived records, original identifiers and source manifests. Large genome files, downloaded archives and partial read files remain local and may require retrieval from the providers. Matching DNA for the newer Zavitan annotation was unavailable for this comparison. Redistribution permissions and the scope of a permanent public deposit await author review.

## Code Availability

The [WheatFamily-Agent repository](https://github.com/songsofdawn/wheatfamily-agent/tree/fc33aba82b53700e7fe0a3f917dc25bcc660b2d7) identifies the analysis snapshot. The accompanying [reproduction guide](../Reproduction_Guide.md) lists local rendering scripts, required inputs and version checks. The review package has no separate archival DOI. Licensing and release of the manuscript files remain subject to author approval.

## Author Contributions

Author names, order, affiliations, correspondence, ORCID identifiers and CRediT roles await confirmation.

## Funding

Funding sources and grant identifiers await confirmation.

## Acknowledgements

Acknowledgements and any required disclosure of writing assistance await author and journal review.

## Competing Interests

The authors’ declaration is pending.

## References

1. Kallberg Y et al. (2002). Short-chain dehydrogenases/reductases (SDRs). *Eur J Biochem* 269:4409-4417. [DOI](https://doi.org/10.1046/j.1432-1033.2002.03130.x)

2. Persson B et al. (2009). The SDR (short-chain dehydrogenase/reductase and related enzymes) nomenclature initiative. *Chem Biol Interact* 178:94-98. [DOI](https://doi.org/10.1016/j.cbi.2008.10.040)

3. Moummou H et al. (2012). The Plant Short-Chain Dehydrogenase (SDR) superfamily: genome-wide inventory and diversification patterns. *BMC Plant Biology*. [DOI](https://doi.org/10.1186/1471-2229-12-219)

4. Wang M et al. (2016). Three TaFAR genes function in the biosynthesis of primary alcohols and the response to abiotic stresses in Triticum aestivum. *Sci Rep* 6:25008. [DOI](https://doi.org/10.1038/srep25008)

5. Wang M et al. (2017). Five Fatty Acyl-Coenzyme A Reductases Are Involved in the Biosynthesis of Primary Alcohols in Aegilops tauschii Leaves. *Frontiers in Plant Science*. [DOI](https://doi.org/10.3389/fpls.2017.01012)

6. Wang Y et al. (2015). Molecular Characterization of TaFAR1 Involved in Primary Alcohol Biosynthesis of Cuticular Wax in Hexaploid Wheat. *Plant and Cell Physiology*. [DOI](https://doi.org/10.1093/pcp/pcv112)

7. Chai G et al. (2018). Three endoplasmic reticulum-associated fatty acyl-coenzyme a reductases were involved in the production of primary alcohols in hexaploid wheat (Triticum aestivum L.). *BMC Plant Biology*. [DOI](https://doi.org/10.1186/s12870-018-1256-y)

8. Shi S et al. (2018). Genome-wide identification and expression analysis of the FAR gene family in hexaploid wheat (Triticum aestivum L.). *bioRxiv preprint*. [DOI](https://doi.org/10.1101/424739)

9. International Wheat Genome Sequencing Consortium (2018). Shifting the limits in wheat research and breeding using a fully annotated reference genome. *Science* 361:eaar7191. [DOI](https://doi.org/10.1126/science.aar7191)

10. Zhu T et al. (2021). Optical maps refine the bread wheat Triticum aestivum cv. Chinese Spring genome assembly. *Plant J* 107:303-314. [DOI](https://doi.org/10.1111/tpj.15289)

11. Ramírez-González RH et al. (2018). The transcriptional landscape of polyploid wheat. *Science* 361:eaar6089. [DOI](https://doi.org/10.1126/science.aar6089)

12. Wang X et al. (2022). A recent burst of gene duplications in Triticeae. *Plant Communications*. [DOI](https://doi.org/10.1016/j.xplc.2021.100268)

13. Dvorak J et al. (2018). Reassessment of the evolution of wheat chromosomes 4A, 5A, and 7B. *Theor Appl Genet* 131:2451-2462. [DOI](https://doi.org/10.1007/s00122-018-3165-8)

14. Berkman PJ et al. (2012). Sequencing wheat chromosome arm 7BS delimits the 7BS/4AL translocation and reveals homoeologous gene conservation. *Theoretical and Applied Genetics*. [DOI](https://doi.org/10.1007/s00122-011-1717-2)

15. Yan X et al. (2025). Ancestral genome reconstruction and the evolution of chromosomal rearrangements in Triticeae. *Journal of Genetics and Genomics*. [DOI](https://doi.org/10.1016/j.jgg.2024.12.017)

16. Ma J et al. (2013). Sequence-Based Analysis of Translocations and Inversions in Bread Wheat (Triticum aestivum L.). *PLoS ONE*. [DOI](https://doi.org/10.1371/journal.pone.0079329)

17. Mazzucotelli E et al. (2026). Durum Wheat cv. Svevo Reference Genome Rel.2.0: A Comprehensive Tool for Wheat Genomics. *Plant Biotechnol J* 24:5460-5479. [DOI](https://doi.org/10.1111/pbi.70673)

18. Maratikyathanahalli Srikanta R et al. (2025). Aegilops tauschii genome assembly v6.0 with improved sequence contiguity differentiates assembly errors from genuine differences with the D subgenome of Chinese Spring wheat assembly IWGSC RefSeq v2.1. *G3: Genes, Genomes, Genetics*. [DOI](https://doi.org/10.1093/g3journal/jkaf042)

19. Yi C et al. (2026). Near-complete assembly of wild emmer wheat unveils centromere reorganization during polyploid evolution. *Nature Genetics*. [DOI](https://doi.org/10.1038/s41588-026-02808-3)

20. Ensembl Plants. Ensembl Plants release 63 BioMart archive. [Provider](https://jun2026-plants.ensembl.org/biomart/martview)

21. Katoh K and Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol* 30:772-780. [DOI](https://doi.org/10.1093/molbev/mst010)

22. Minh BQ et al. (2020). IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. *Mol Biol Evol* 37:1530-1534. [DOI](https://doi.org/10.1093/molbev/msaa015)

23. Kalyaanamoorthy S et al. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587-589. [DOI](https://doi.org/10.1038/nmeth.4285)

24. Buchfink B et al. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nat Methods* 18:366-368. [DOI](https://doi.org/10.1038/s41592-021-01101-x)

25. Yang Z (2007). PAML 4: phylogenetic analysis by maximum likelihood. *Mol Biol Evol* 24:1586-1591. [DOI](https://doi.org/10.1093/molbev/msm088)

26. Genome Warehouse. Aegilops longissima SAMC490532. [GWHBFXT00000000.1](https://ngdc.cncb.ac.cn/gwh/Assembly/24533/show)

27. European Nucleotide Archive. Triticum aestivum cultivar Jagger. [GCA_903993795.1](https://www.ebi.ac.uk/ena/browser/view/GCA_903993795.1), [LR862511.1](https://www.ebi.ac.uk/ena/browser/view/LR862511.1)

28. WheatOmics 2.0 and ENA. Chinese Spring developmental atlas PRJEB5314. [Provider](https://wheatomics.sdau.edu.cn/expression/)

29. Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, Castro-Mondragon JA et al. (2024). JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. *Nucleic Acids Res* 52:D174-D182. [DOI](https://doi.org/10.1093/nar/gkad1059)

30. KEGG. KEGG REST and organism-specific gene and pathway records. [Provider](https://www.kegg.jp/kegg/rest/)

31. Benjamini Y and Hochberg Y (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 57:289-300. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

32. VanGessel C et al. (2022). Transcriptional signatures of wheat inflorescence development. *Sci Rep* 12:17224. [DOI](https://doi.org/10.1038/s41598-022-21571-z)

33. Chen J, Watson-Lazowski A et al. (2023). Gene expression profile of the developing endosperm in durum wheat provides insight into starch biosynthesis. *BMC Plant Biol* 23:363. [DOI](https://doi.org/10.1186/s12870-023-04369-7)

34. European Nucleotide Archive. Published wheat FAR coding sequences. [KJ675403.1](https://www.ebi.ac.uk/ena/browser/view/KJ675403.1), [KT963076.1](https://www.ebi.ac.uk/ena/browser/view/KT963076.1), [KT963077.1](https://www.ebi.ac.uk/ena/browser/view/KT963077.1).

35. Zhu M et al. (2026). Fine mapping and candidate gene analysis of qKnps-2A for kernel number per spike in wheat. *BMC Plant Biology*. [DOI](https://doi.org/10.1186/s12870-026-09727-9)

36. Liu S et al. (2025). A telomere-to-telomere genome assembly coupled with multi-omic data provides insights into the evolution of hexaploid bread wheat. *Nature Genetics*. [DOI](https://doi.org/10.1038/s41588-025-02137-x)

37. Liu Y et al. (2025). TaFAR5–TaFAR3 module regulates cuticular wax biosynthesis and drought tolerance in wheat. *New Phytologist*. [DOI](https://doi.org/10.1111/nph.70512)

38. Niu F et al. (2025). TaFAR9 and TaFAR10 synergistically regulate fertility conversion of photo-thermo-sensitive genic male sterility lines in wheat by modulating ROS homeostasis. *International Journal of Biological Macromolecules*. [DOI](https://doi.org/10.1016/j.ijbiomac.2024.138269)

## Figure Legends

![Figure 1](../figures/main/Figure_1.png)

**Figure 1. Composition and architecture of four SDR families.** (A) Each cell gives strict loci followed by all core provisional loci, including the strict subset. Unplaced genes contribute to both counts. (B) Median exon counts and protein lengths use one evidence transcript per strict locus. Each horizontal map shows the protein at the lower median length after sorting by length and gene ID. Stacked bars mark overlapping Pfam hits above gathering thresholds on a shared residue scale. These examples illustrate features used in selection.

![Figure 2](../figures/main/Figure_2.png)

**Figure 2. Chromosome occupancy and local proximity.** (A) Ticks can overlap. Each tick locates a strict SDR114C midpoint along a group 2 chromosome, scaled to its own length. Counts sum to 78. (B) Observed fractions divided by simulation means for seven group tests (A model) and the within-chromosome partner test (B model). Asterisks mark Holm-adjusted P < 0.05 across 32 tests. (C) Observations and means for 110 placed SDR114C loci. The simulations used 375,806 eligible positions and 99,999 draws per model.

![Figure 3](../figures/main/Figure_3.png)

**Figure 3. Sensitivity to large arrays and shared ancestry.** (A) Filled circles show observed proportions and open squares matched means for selected SDR114C comparisons. The denominator changes with exclusions. Lineage omissions include related diploids. (B) Each block receives equal weight. G2 denotes group 2 and Near denotes partner presence. Points show mean observed minus expected proportions in percentage points. Lines span percentile intervals from 2,000 whole-block resamples. The vertical reference marks zero. Both intervals include zero after broad merging.

![Figure 4](../figures/main/Figure_4.png)

**Figure 4. Conserved order of two SDR114C copy groups.** (A) Four neighborhoods use separate physical axes in Mb. Arrowheads mark strand at gene midpoints. Barley is reversed to align flanks. I and II denote the focal splits. (B) Strict tip membership and ultrafast bootstrap support for the two splits in four trees. The complete protein tree and alternative leaf sets are supplied with S8. (C) Additional B10 candidates between flanking anchors in two materials. Each line has its own scale. These comparisons test local correspondence.

![Figure 5](../figures/main/Figure_5.png)

**Figure 5. Candidate coding structures and independent evidence.** (A) Upper and lower tracks compare annotated and candidate coding segments, measured from each local left boundary. Signs denote genomic strand. Only AL8/78 has an exact span match in a second assembly. (B) Selected read segments on the proposed TRIDC2BG049700 CDS use zero-based, half-open coordinates. Dashed lines indicate junctions. The first 83 nt lack support. The second junction read differs by only one nucleotide from a 2A alternative. Separate segments do not establish a full transcript.

![Figure 6](../figures/main/Figure_6.png)

**Figure 6. Sensitivity of family counts and chromosomal interpretation.** (A) The two observed sets overlap. Each hypothetical count starts from the strict set, with additions restricted to the six target loci. Occupancy counts references with at least one SDR368C member. (B) The shaded bracket spans transcript starts in the published Zavitan chromosome 4A analysis [13]. The focal .5 transcript was assigned to block 7 in that study. Its gene and transcript starts lie distal to the bracket. The labels give both starts in base pairs.

## Supplementary Material Index

The [workbook](../supplement/Tables.xlsx) provides reader tables. The [file catalogue](../supplement/catalogue.tsv) links each group to full records and field definitions. The [supplementary figures](../figures/supplementary/Figures.pdf) retain the original family-tree panel labels.

**S1.** Reference versions, selection, identity and architecture criteria, including reference-sensitive SDR73C and SDR7C assignments and the SDR460A comparison.

**S2.** Unrooted family trees, model substitutions and split retention.

**S3.** Chromosome records, competing homology assignments, copy slots, separate Svevo model checks, triads and local edges.

**S4.** Coding alignments, divergence estimates, filter outcomes and the Svevo 7A comparison.

**S5.** Expression, upstream windows, annotation backgrounds and published FAR sequences.

**S6.** SDR117E flanking matches, assembly projections and published block coordinates.

**S7.** Opportunity set, exclusions, simulation counts, sensitivity analyses and block effects.

**S8.** Local gene order, alignments, trees, reconciliation, gaps and additional materials.

**S9.** Candidate coding segments, assembly checks, revised read evidence and count scenarios.

**S10.** Released Zavitan files, offset diagnostics, counterexamples and unresolved dependencies.
