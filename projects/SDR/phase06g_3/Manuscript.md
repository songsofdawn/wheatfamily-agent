# SDR114C clustering and model-dependent absences of SDR368C in seven Triticeae reference genomes

**Research article**

Authors and order [AUTHOR CONFIRMATION REQUIRED]

Affiliations and full institutional addresses [AUTHOR CONFIRMATION REQUIRED]

Corresponding author, email and ORCID identifiers [AUTHOR CONFIRMATION REQUIRED]

## Abstract

**Background** A family can appear abundant when related genomes share an array of genes, or absent when coding models fail an inclusion criterion. We asked which features of short-chain dehydrogenase/reductase (SDR) organization persist when comparisons account for local genomic context, shared ancestry and uncertainty in gene boundaries. We examined four families in seven Triticeae reference genomes.

**Results** Of 393 provisional loci, 316 met strict criteria. We sampled matched positions among 375,806 coding loci. Of 110 chromosome-placed SDR114C loci, 78 occurred on homoeologous group 2 (70.91% versus 18.08% expected). After conditioning on chromosome totals, 55 had a family member within ten coding ranks (50.00% versus 9.73%). Both excesses persisted after removing three large clusters. Giving equal weight to 14 broadly linked blocks yielded intervals spanning zero for both contrasts. Two gene-tree splits each spanned several lineages, and their relative order agreed in all eight segments carrying both sets of strict copies after orientation correction. In two references with no strict SDR368C assignments, six provisional loci contained complete candidate reading frames. A second assembly of *Aegilops tauschii* AL8/78 reproduced both candidate intervals exactly (2,471 and 885 bp). Including only these two loci would increase the number of represented references from five to six. Full transcript structures remain unresolved for all six candidates.

**Conclusions** The concentration of SDR114C is clear at the locus level. Conserved order supports inheritance of neighboring copies, although the number of independent gains remains uncertain. For SDR368C, a strict count of zero can depend on model boundaries and alone provides insufficient evidence for gene loss.

**Keywords** Triticeae, short-chain dehydrogenase/reductase, microsynteny, homoeology, gene duplication, structural annotation

## Background

A gene family inventory usually counts each accepted locus once. That convention is useful for describing a genome, but its evolutionary interpretation depends on how the copies arose and which sequences the annotation represents. The short-chain dehydrogenase/reductase (SDR) superfamily offers a useful test. Diverse substrates are accommodated within a shared structural framework [1, 2]. The plant SDR classification separates families with different evolutionary distributions [3], allowing the same questions about gene order and coding structure to be asked across several families.

In wheat, experiments on individual fatty acyl-CoA reductases (FARs) and their relatives have connected specific proteins to primary alcohol production [4, 5, 6, 7]. An earlier preprint catalogued wheat FAR genes and compared expression profiles [8]. Connecting a family inventory to these studies requires a way to distinguish an assayed sequence from a close relative and alternative protein models at the same gene. The distinction also matters for phylogeny, where changing an exon can alter the grouping of a copy without changing its position.

Genome duplication and hybridization bring related chromosomal segments together in polyploid wheat [9, 10, 11]. Local duplication can also increase copy number within a segment, as suggested by genome-wide analyses of gene duplication in Triticeae [12]. These processes leave superficially similar patterns in a catalogue. A neighboring pair in a diploid can recur on related chromosomes in several polyploids if the pair predates their divergence. Conversely, separate local gains can place similar proteins near the same conserved genes. Rearrangements involving wheat chromosome 4A further complicate the use of physical chromosome labels to assign ancestry [13, 14, 15, 16].

Two spatial questions arise. Does a chromosome group contain more family members than expected given the distribution of coding genes? Within chromosomes, do those members lie unusually close to one another? A high count on one chromosome increases opportunities for proximity even if positions are otherwise exchangeable. The second comparison therefore needs to preserve the observed chromosome totals. Neither comparison alone distinguishes many independent gains from repeated sampling of a single inherited array. That distinction requires information about local gene order and the relationships among the copies.

Apparent absence poses the complementary problem. A screen that requires complete coding models can exclude a locus when a start site shifts, an exon is missing or a sequence gap interrupts a gene. Updated assemblies of durum wheat, the wheat D-genome relative *Aegilops tauschii* and wild emmer provide opportunities to examine these possibilities [17, 18, 19]. A second assembly can establish the presence of a stretch of DNA in the same accession. Its agreement with a predicted open reading frame leaves open which exon boundaries and translation start are used in vivo.

These uncertainties meet in a polyploid genome. A conserved array can be counted repeatedly across related references, yet one member can disappear from the comparison if its model is incomplete. We compared four SDR families under two inclusion rules. An initial survey drew attention to the concentration of SDR114C on group 2 and the absence of strict SDR368C assignments in two references. We returned to the same genomes to test whether matched locations could explain the first pattern, whether the same copies occurred in corresponding neighborhoods, and whether the second pattern persisted when the underlying coding intervals were examined.

## Methods

### References and assignment of protein models to loci

We used matched Ensembl Plants release 63 assemblies, GFF3 annotations, coding sequences (CDS) and protein sets (Table 1) [20]. We identified a locus by reference material, assembly and original gene ID. The classification screen used profile and sequence-similarity evidence across all official protein isoforms before integrating assignments at the locus level. We screened profiles with PyHMMER 0.12.3 and used BLASTP 2.17.0+ for sequence comparisons where applicable. The study tables (Additional file 1), complete focal tree and supporting plots (Additional file 2), derived data and analysis records (Additional file 3) and genomic opportunity table (Additional file 4) accompany the analysis. S1–S10 below denote evidence groups in these files. The strict subset required high-confidence identity, formal family support, an apparently intact protein and a complete CDS, no disqualifying residue-integrity warning or unresolved family, isoform or non-SDR competition, and a compatible core domain or FAR architecture. The latter required both PF07993 and PF03015 at the archived Pfam gathering cutoffs with ≥50% model coverage each. The 316 strict loci constituted the primary cohort. We used the larger core provisional set of 393 loci to test sensitivity to inclusion criteria.

We selected families with at least one high-confidence assignment carrying formal family support in each reference and at least one strict member in the pooled collection. We retained all provisionally accepted loci of the selected families for sensitivity analyses. The assignment step combined sequence similarity, family profiles and competition among assignments. Development data for models B10, B12, B13 and B27, in the order shown in Table 1, contained 11, 2, 4 and 3 target clusters. We distinguished reconstructed profiles from original models and kept development comparisons separate from independent controls (S1). For SDR460A we compared the original architecture criterion with a requirement for B32 support and PF05368 above the gathering threshold at ≥60% model coverage, then removed the architecture requirement. All other exclusions remained in force.

Gene, transcript and protein identities were linked through official GFF3 ID and Parent fields and the sequence registry. We used the transcript supporting the retained family assignment (evidence model, E) for structure summaries and tracked the official representative model (R) and historical tree model (T) separately. Exon and CDS segments were reconstructed strand-wise with GFF3 phase and checked against official CDS and peptide translations. Archived Pfam gathering-threshold calls and fixed sequence motifs were assessed in each model's own coordinates. A coding locus required a same-sequence, same-strand transcript with valid CDS phase fields and linked official CDS and protein IDs. Primary-chromosome densities used matched chromosome lengths and coding counts, with unplaced loci tabulated separately.

The family-wide unrooted maximum-likelihood (ML) trees included selected protein models and documented reference tips. Alignments used MAFFT v7.526 with `--auto --thread 1`. IQ-TREE 2.4.0 ModelFinder chose among LG, WAG, JTT, VT, Dayhoff and PMB with optional site-rate models by the Bayesian information criterion (BIC) [21, 22, 23]. Strict-tree models in family order were JTT+I+G4, JTT+R4, JTT+R2 and WAG+G4. Joint support required SH-aLRT ≥80 and ultrafast bootstrap ≥95, each from 1,000 replicates. Model sensitivity compared realigned controls with E replacement under fixed substitution models and seed 31523, using normalized unrooted Robinson–Foulds (RF) distance and split retention. Tip-linked displays use the actual T model (S2).

### Homology evidence and local relationships

The initial screen queried longest official proteins at up to 12 coding loci flanking either side of a focal locus. Candidate flanking matches required ≥50% identity and ≥70% reciprocal coverage. We evaluated unique reciprocal flanking matches and required at least two ordered anchors on each side, allowing reverse order. Focal-family loci were excluded as anchors. Target proteins required ≥35% identity and ≥55% reciprocal coverage. Candidate orthology combined bilateral collinearity with the archived tree and evaluation of provisional competing copies. We replayed the 19,847 query–database combinations reaching the output cap using DIAMOND 2.2.9 with uncapped target output, retaining the original settings and unsaturated rows [24]. We used the uncapped analysis for pair inference and retained the original results for sensitivity comparisons.

We collapsed repeated records to unordered pairs of assembly-qualified loci. On each chromosome we sorted coding genes by start, end and original identifier. We distinguished adjacent pairs from those separated by two to ten ranks. An edge linked the endpoints of a local relationship, and a cluster comprised a connected component with at least two members. We retained the two historical cross-chromosome assignments separately because the ancestral identity of the segments was ambiguous. A locus could participate in multiple edges but contributed only once to the fraction of loci with a partner. We also compared complete subgenome representation within candidate groups with the more restrictive three-link criterion for bread wheat expression triads (S3).

Priority homology pairs had strict endpoints, bilateral collinearity, shared candidate-group membership and no unresolved closer competitor under the archived evidence rule. E sequences were checked by hash. After removal of verified terminal stops, proteins were aligned using MAFFT v7.526 (`--globalpair --maxiterate 1000 --thread 1`) and back-translated. Columns with a gap in either sequence were removed. Main criteria required ≥150 comparable codons and ≥80% coverage of each model, with a diagnostic floor of 100 codons and 70%. Pairwise CODEML in PAML v4.10.10 used runmode −2, F3×4 codon frequencies and free kappa and omega [25]. The best likelihood of three runs (starting kappa/omega 2.0/0.4, 1.2/0.1 and 5.0/1.5) was retained with start-point, convergence, boundary and precision checks. Formal rates required 0.01 ≤ dS < 2 and at least five synonymous changes averaged across shortest stop-free codon paths. Ratios were undefined for identical compared CDS or zero dS. We compared YN00 and Biopython 1.88 NG86 on the same alignments.

We first summarized eligible priority pairs by their median within each candidate group, then took the median across contributing groups. We evaluated local relationships within clusters and recorded exclusions due to shallow divergence or high synonymous divergence separately (S4).

### Matched tests of chromosome occupancy and proximity

For spatial comparisons we used primary chromosomes and restricted the opportunity set to coding loci with protein information and evaluable genomic sequence. Relative position was the gene midpoint divided by chromosome length. Local density counted coding midpoints within 1 Mb on either side. We assigned relative positions to deciles and density to quintiles within material and subgenome, keeping equal densities together by their lower rank. A high-quality locus had no N in its span and at least one protein beginning with methionine, containing standard residues and lacking internal stops. We retained other evaluable loci in a separate stratum. These criteria approximate the opportunity to detect an intact model.

For each family, model A preserved its counts within combinations of material, subgenome, position, density and quality. Within each stratum we sampled that many distinct coding loci uniformly without replacement. We recorded the fraction of sampled loci on each of seven homoeologous chromosome groups. Model B also held chromosome identity fixed and recorded the fraction with another sampled locus at a coding-rank distance of one to ten on that chromosome. We allowed the same configuration to recur across draws. A trial of 199 draws and checks of stratum capacity preceded the main simulations. No occupied cell required pooling in the main tests.

We estimated one-sided probabilities from 99,999 draws per family and model as the number of draws reaching or exceeding the observation plus one, divided by 100,000. Holm adjustment covered the 28 group comparisons and four partner comparisons together. We report observed fractions relative to simulation means. The protocol followed exploratory sampling of the same seven references. The design tests robustness to specified features of these references. It provides no independent replication of the initial survey. For SDR114C we ran 9,999 draws per model in each of 41 sensitivity settings, including tied choices of large clusters, omitted lineages, altered rank limits and broader inclusion (S7). For cluster deletions we excluded the entire interval between outermost members from eligible positions while retaining the original coding ranks.

We used NumPy’s default random generator with the integer represented by the first 12 hexadecimal digits of the SHA-256 digest of the concatenated base seed (60611429), scenario, model and family labels. The realized seeds accompany each test in S7. We independently calculated expectations from the sampling design. For group 2 we multiplied the fraction of available group 2 positions in each stratum by its number of labels and summed across strata. For proximity we conditioned on selection of each eligible position. In its own stratum we removed that position and one label. For each stratum with m remaining positions, n labels and d positions within the focal neighborhood, the probability of avoiding all d positions was the ratio of the binomial coefficients C(m − d, n) and C(m, n). We multiplied these probabilities across strata, subtracted the product from one and weighted by the focal inclusion probability. We divided both expected counts by the total number of labels.

### Accounting for linked neighborhoods

We began with local clusters and singleton loci. Between materials or subgenomes we linked same-group neighborhoods with compatible orientation and ordered anchors on both sides outside the cluster. We excluded provisional SDRs from anchors and rejected conflicting one-to-many local anchor matches. Competing focal assignments remained admissible. We considered local components alone, merged connected components within A, B, D, H or R lineages, then allowed all qualifying links across lineages. We assigned *T. urartu* to A and *Ae. tauschii* to D for these comparisons.

For each SDR114C locus we subtracted its matched simulation expectation from its indicator for group 2 or partner presence. Within a simulation stratum, labels were randomly assigned to sampled positions. We averaged differences within each connected block and then across blocks with equal weight. We resampled whole blocks with replacement 2,000 times per definition and used the 2.5th and 97.5th percentiles of the resulting means. This changes the target from the average locus to the average block under a specified linkage rule. We lacked a comparable map of inherited blocks for the entire genomic background.

As a post hoc check on chaining through competing homologues, we repeated the across-lineage calculation using only links for which each endpoint had a single eligible match in the opposite material and subgenome. This filter concerns local alternatives within the comparison. It does not establish unique orthology. We retained all local edges and used the same block resampling scheme with seed 60611429.

### Gene trees, local order and additional materials

For the group 2 comparison we aligned the 78 strict SDR114C proteins with MAFFT, retained sites with ≥70% occupancy and projected their codons onto the retained columns. We fitted amino acid and nucleotide models with IQ-TREE (seed 60611429), comparing JTT, WAG and LG or HKY and GTR, with equal rates or four gamma categories. BIC selected JTT+G4 for 306 of 470 protein columns and GTR+F+G4 for 918 aligned nucleotides. We included identical sequences as separate tips and repeated tree inference with alternative isoforms and with 104 provisional group 2 loci plus ten external candidates. Each analysis used 1,000 ultrafast bootstrap replicates.

We examined splits containing either of two neighboring *T. urartu* copies and spanning the A, H and R lineages. To compare trees of unequal size we restricted the sides of actual splits to the strict tip set, recording additional leaves separately. We compared order in segments containing both groups using flanking anchors to orient each segment. For least-common-ancestor reconciliation we collapsed branches below 95% bootstrap support and varied barley and rye rooting choices and two simplified lineage topologies. We also inspected three consecutive 102-column windows without bootstrap tests and compared alignments after selecting more complete isoforms (S8).

We examined two additional materials for local correspondence, *Ae. longissima* SAMC490532 (GWHBFXT00000000.1) and bread wheat cultivar Jagger (GCA_903993795.1, chromosome 2A sequence LR862511.1) [26, 27]. We required both sequence and domain thresholds of the B10 profile. Flanking comparisons extended 20 coding ranks on either side of focal clusters. Reciprocal best protein matches had to span ≥60% of both sequences without a tie across genes. Two or more distinct candidate loci between bilateral anchors constituted local support. The forward Jagger search was restricted to chromosome 2A. We checked its candidate translations against genomic DNA, including strand and CDS phase.

### Candidate coding structures and count scenarios

We examined six prespecified SDR368C candidates from a screen of 36 provisional-only core loci in Zavitan and two in AL8/78. Three further loci served as exploratory checks and 29 were outside the targeted reconstruction. For each focal locus we compared the initial Chinese Spring-guided coding projection with a local protein-to-genome alignment of both strands of the original interval. The second algorithm received the guide protein and sequence window without the initial exon boundaries. It scored identical and different residues +3 and −3, respectively, penalized amino acid gaps by 7 and allowed GT–AG introns of at least 40 nt at a cost of 12. It considered all three splice phases and extended the alignment by up to 300 nt at either end to seek an in-frame start and stop without crossing ambiguous bases or intervening stops.

We required agreement in segment coordinates and nucleotide sequence, an ATG start, an in-frame stop and no ambiguous or internal stop codons. We reapplied relevant identity, architecture, competition and completeness criteria to the candidates. We checked interval sequence and flanking correspondence in AL8/78 v6.0 (GCA_002575655.3) [18]. For the newer Zavitan resource (GWHHHUI00000000.1) we distinguished lifted annotations, overlapping gene predictions and released sequence files from direct extraction of genomic DNA [19]. We checked recurring coordinate offsets against both projected endpoints, keeping the left endpoint as the primary comparison (S10).

For the focal Zavitan 2B model we searched prefixes of ten read files from eight runs, comprising 2,849,511 read ends. We seeded alignments in both directions with exact 21-mers and retained the longest continuous segments of at least 60 nt with base qualities ≥20 and at most one mismatch. We searched both halves of each segment for alternative placements in same-material cDNAs and candidate sequences, allowing one mismatch across the segment. This screen misses unannotated or gapped competitors. The run identifiers and sampled read counts are in S9. We checked the second junction directly against the cached first mate and the two candidate coding sequences. Selective sampling precludes expression estimates. We required at least 12 nt on either side of a junction and distinct fragment starts for replicated junction support and assessed evidence for a complete transcript separately from local matches.

We counted each original locus once. The first scenario added to the strict set only candidates with concordant reconstructions, passing targeted rule checks and independent assembly support. A second scenario assumed that all six qualified. We kept the original provisional set as a separate comparison. Neither scenario altered the reference annotations or the underlying classification (S9).

### Chromosomal and functional context

We integrated local 4A and 7A tree splits and isoform sensitivity with flanking gene order, locus coordinates and independent Svevo Rel.2.0 alignments [17]. The local workflow examined ±20, ±50 and ±100 coding genes or ±1 and ±5 Mb, with reciprocal unique top-scoring anchors requiring ≥50% identity and ≥70% reciprocal coverage. An extended ±260-gene screen for chromosome-group switches was compared with separately aligned endpoints in Svevo Rel.2.0 (S6). All main durum denominators derive from Svevo v1.

We compared the transcript starts in the original wild emmer block table [13] with release 63 gene coordinates, retaining transcript suffixes and one-based positions. We measured the displacement of the published focal transcript from the distal of the two starts bracketing the rearrangement.

For Chinese Spring we compared peak organs across 15 developmental condition means in the WheatOmics atlas (PRJEB5314) [28], retaining complete profiles with a maximum of at least one transcript per million. We counted tied organs once each and repeated the summary after removing model conflicts. Supporting analyses used strand-aware 1 and 2 kb upstream windows truncated at coding neighbors, JASPAR plant profiles [29], and eligible annotation backgrounds for Gene Ontology and KEGG [20, 30]. We controlled false discovery rates by the Benjamini–Hochberg method within each profile and window size or each reference, cohort and annotation domain [31]. The comparisons were descriptive. We considered the atlas alongside published wheat developmental studies [32, 33]. S5 gives the eligible backgrounds and promoter summaries.

We translated archived ENA CDS features for the published TaFAR2, TaFAR3 and TaFAR4 constructs (AIZ97193.1, AMR68893.1 and AMR68894.1), checked full peptide identity against the official Chinese Spring proteome and screened for near matches with BLASTP 2.17.0+ (SEG, one HSP per target, E ≤10⁻¹⁰, cap of 50) [4, 34]. Near-best hits required ≥95% of the best bit score and ≥90% coverage of both proteins. We used the original experimental assay context for each tested sequence.

We compared this construct panel with an expanded sequence collection and examined the names in the earlier wheat FAR preprint [8]. We required an original sequence or a traceable identifier across releases for individual assignments.

### Use of generative artificial intelligence

OpenAI Codex assisted with organizing evidence, writing and checking analysis code, drafting and revising English text, and preparing plots and document layouts. The figures were plotted from recorded data. [AUTHOR CONFIRMATION REQUIRED: verify the scope of use, model details, source checks and responsibility for the final text and analyses.]

## Results

### Family composition and genomic architecture

Four families met the pooled selection criteria. Of 5,291 candidates, 2,547 loci were provisionally accepted across the broader screen. The four focal families accounted for 393 of these loci, including 316 that passed the strict criteria (Table 1, Fig. 1). SDR117E contributed the largest number of strict members and SDR368C the fewest. The difference between inclusion rules was particularly pronounced in wild emmer, where 29 of 65 provisional focal loci passed the strict screen. Across all materials, 306 strict and 381 core provisional loci mapped to primary chromosomes.

**Table 1. Reference versions, strict locus counts and coding denominators.** Family counts include unplaced loci. Family headings omit the prefix SDR. Coding counts use the full assembly, including sequences outside the spatial opportunity set.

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

Removing the search output cap increased bilateral strict matches from 1,426 to 1,445 and reduced candidate orthology assignments from 353 to 350. The candidate groups retained the same members within each cohort. Of 394 priority pairs, 288 passed alignment and divergence filters, representing 19 of 26 groups. We restrict rate comparisons to those aligned regions (S3, S4).

### Non-random spatial organization of SDR114C

Group 2 carried 78 of the 110 placed SDR114C loci (Fig. 2). One of 111 strict members, TuG1812S0002844800.01, was unplaced. Against 375,806 coding opportunities on 77 chromosomes, the observed group 2 fraction of 70.91% was 3.92 times the matched expectation of 18.08%. Thus the concentration exceeded that expected from the distribution of coding genes in comparable genomic settings.

Clustering remained evident when each chromosome retained its observed SDR114C count. Of 110 loci, 55 had another member within ten coding ranks, giving 50.00% against a mean of 9.73% and an observed-to-expected ratio of 5.14. The 55 loci formed 17 clusters joined by 79 local edges. These edges represent overlapping pairs. Across the four families, separating two unresolved cross-chromosome relationships from 125 historical pairs left 123 local edges involving 117 loci in 44 clusters.

For each of the two SDR114C comparisons, none of the 99,999 sampled configurations reached the observed fraction. Both one-sided probabilities were 0.00001 before adjustment and 0.00032 after Holm adjustment. Nine of 32 adjusted probabilities were below 0.05. SDR119C also showed enrichment on group 2 (17/44, adjusted P = 0.0105). Both SDR119C and SDR117E showed excess local partners (14/44 and 43/134, respectively, adjusted P = 0.00032 for each). For SDR368C the corresponding group 2 and partner tests gave adjusted P = 0.30734 and 0.08763.

The analytical expectations for SDR114C were 18.095% on group 2 and 9.726% with a partner. The corresponding simulated means differed from these values by less than one Monte Carlo standard error each. Across the eight family-by-model checks the largest absolute difference was 2.13 standard errors (S7).

Three clusters on *T. urartu* chromosome 2, rye 2R and Chinese Spring 2A accounted for 35 of the 79 SDR114C edges. Removing their spans excluded 18 coding opportunities, including 16 target loci. Among the remaining 94 loci, 62 occurred on group 2 and 39 had a partner, against expectations of 18.56% and 6.49%, respectively (Fig. 3). The remaining 44 edges joined 14 clusters. All six choices among tied leading clusters yielded the same observed counts. Widening inclusion to 144 placed provisional loci gave 104 on group 2 and 79 with partners. At rank limits of five and twenty, 55 and 57 strict loci, respectively, had partners (S7).

### Shared neighborhoods and the order of SDR114C copies

The estimated excess declined as linked neighborhoods were given a single vote. With 72 local blocks, including singletons, the mean excess was 37.40 percentage points for group 2 (95% resampling interval 26.05 to 48.55) and 19.24 for partners (10.53 to 28.72). We used 853 qualifying links to examine broader definitions of shared history. Merging within lineages left 43 blocks, with excesses of 33.25 (18.83 to 47.77) and 16.90 (7.75 to 27.93) percentage points. Allowing links across lineages left 14 blocks, one containing 42 loci. Both intervals then included zero, at 17.81 (−3.46 to 44.59) and 10.76 (−0.96 to 25.66) percentage points (Fig. 3).

The treatment of competing matches affected the comparison. Requiring a single eligible partner at each end of a link retained 117 of 853 links and produced 28 blocks. The largest contained 11 loci. The estimated excesses were then 50.15 percentage points for group 2 (32.72 to 66.20) and 43.60 for partners (27.70 to 59.61). This restricted comparison and the broad linkage analysis assign very different weights to the same 110 loci (S7).

The group 2 trees distinguished two sets of copies that each spanned several lineages (Fig. 4). Group I comprised 11 strict loci from A, B, D, H and R. Group II comprised eight from A, B, H and R. In the main protein, codon-projected nucleotide, isoform and expanded trees, with 78, 78, 116 and 114 tips, respectively, support for group I was 100% throughout. Group II received 99%, 100%, 100% and 99%. The absence of a strict D representative from group II leaves its history in D unresolved.

The two groups occurred together in eight segments. In each, both members belonged to the same local cluster and group I preceded group II after orientation correction. Barley 2H carried them in reverse genomic order relative to *T. urartu*, consistent with the orientation of the flanks. The remaining group I members were AET2Gv20830900, TRIDC2BG056480 and TraesCS2D03G0841800.

One apparent gap depended on the inclusion rule. In the expanded tree, the group II side included the provisional wild emmer 2B locus TRIDC2BG056490 (tip P93). It occupied coding rank 3388, immediately after the strict group I locus TRIDC2BG056480 at rank 3387. We kept this pair separate from the eight strict segments (S8).

Individual assignments were less secure. Both focal *T. urartu* genes shared four anchors on each side with TraesCS2A03G0902900. That Chinese Spring locus had six *T. urartu* candidates, and each *T. urartu* copy had five A-subgenome candidates in Chinese Spring. The 121,359 bp between the *T. urartu* genes included 1,000 unresolved bases. Across the clustered SDR114C loci, five of 55 gene spans and 14 of 38 intervals between consecutive members contained Ns. These ambiguities limit the resolution of local order into unique orthologous pairs or continuous sequence across an array.

Sequence choice affected finer relationships. The *T. urartu* model TuG1812G0200004205.01.T02 differed from the Chinese Spring TraesCS2A03G0903600 protein at 12 of 305 comparable residues. The .T01 protein was identical, with one nucleotide difference in the coding sequence excluding the stop. A post hoc coverage comparison replacing 17 proteins and dropping one low-coverage locus retained support of 100% and 99% for the two groups. One internal six-tip split within group II had only 93% support in the main tree. Across 68 reconciliations, candidate duplication nodes ranged from ten to eleven for protein trees and ten to twelve for nucleotide trees. Root choice and missing representatives precluded a unique event count (S8).

Additional genomes supported local recurrence. Of 37,152 *Ae. longissima* proteins screened, the B10 matches represented ten loci, seven on Chr02. Three occupied coding ranks 3626, 3627 and 3629 between conserved flanks. Jagger chromosome 2A contained seven distinct candidates flanked by 13 and 18 anchors. All seven coding sequences reconstructed from the chromosome agreed with the annotated translations. Two reverse matches led to provisional-only Chinese Spring loci, TraesCS2A03G0903000 and TraesCS2A03G0903800. Applying different inclusion criteria to the two cultivars would therefore inflate the apparent contrast. Neither additional material supplied an independent genome-wide test of enrichment.

### Model-dependent apparent absences of SDR368C

Zavitan and AL8/78 had no strict SDR368C assignments, yet all six of their provisional members lay between corresponding flanking genes. Two algorithms recovered the same candidate coding coordinates and nucleotide sequences at all six loci (Fig. 5). Each reading frame began with ATG and ended in frame without an internal stop. Both procedures used the same underlying genomic sequence and Chinese Spring guides, so their agreement addresses the reproducibility of the coding projection.

The largest changes involved two wild emmer loci. At TRIDC2AG047110 the 163-residue model already had its own start and stop, but the candidate encoded 284 residues. At TRIDC2BG049700 a 282 nt extension increased the predicted length from 190 to 284 residues. The two chromosome 5 candidates, TRIDC5AG001910 and TRIDC5BG001660, shifted the proposed start downstream by 18 and 42 nt, changing predicted lengths from 300 to 294 and 303 to 289 residues. In AL8/78, AET2Gv20730300 and AET5Gv20030600 shifted by 24 and 36 nt, from 292 to 284 and 306 to 294 residues. For these last four loci, the original cDNAs already contained the candidate coding sequences. Sequence containment cannot identify which ATG initiates translation.

Only the two AL8/78 candidates had support from a second genomic assembly of the same material. The entire 2,471 bp interval on 2D and 885 bp interval on 5D matched v6.0 exactly. The matched intervals were CM008369.3 at 416,010,492–416,012,962 and CM008372.3 at 9,897,714–9,898,598, respectively (one-based, inclusive). For the four Zavitan loci, newer annotation tracks contained corresponding structures, but we lacked matching independent genomic DNA for direct extraction. A recurring coordinate offset in released segments had counterexamples and changed with the projection endpoint (S10). We left its cause unresolved and applied no coordinate correction.

Short reads supported part of the extension at TRIDC2BG049700. One segment covered positions 84–184 in one-based candidate CDS coordinates, leaving the first 83 nt unsupported. Two distinct starts supported the first junction. The 150 nt first mate of DRR842311.323373 matched the second junction on 2B exactly. The 2A candidate differed at just one base, with a Phred quality of 37 in the read. The read favors 2B but fails the specified locus-discrimination criterion. Both junctions already occurred in the old model and were 160 nt apart, beyond the span of one 150 nt read end. The available reads cannot establish continuity from the proposed start through both junctions.

The consequence for family occupancy depends on the evidence threshold (Fig. 6). SDR368C comprised 18 of 316 strict loci in five references. Adding only the two assembly-supported candidates would yield 20 of 318 in six references. Accepting all six would give an upper bound for this targeted exercise of 24 of 322 in seven. The original provisional set already contained all six, plus one further non-strict locus each in Svevo and *T. urartu*, giving 26 of 393. Requiring complete transcript support would add none. Full transcript structures and specific protein functions remain unresolved for all six candidates.

### Chromosomal history and functional context

SDR117E illustrates why chromosomal position requires an explicit coordinate reference. Across seven tree settings, a two-tip 4A group from Chinese Spring and Svevo and a four-tip 7A group including *T. urartu* and Zavitan retained support. Windows of 50 coding loci per side yielded 20 and 18 flanking anchors in Chinese Spring, 12 and 12 in Svevo, and 12 and 10 in Zavitan. Both positions occur in extant tetraploid material, although the Zavitan 4A member was provisional and the 7A member strict. In Zavitan a fixed 1 Mb window yielded zero and four anchors, illustrating sensitivity to local gene density (S6).

Dvorak et al. [13] already assigned TRIDC4AG058480.5 to block 7 in their supplementary table S1, entry 3484. Its transcript starts at 650,758,886 bp on Zavitan 4A, 9,880,997 bp beyond the right bracketing transcript start at 640,877,889 bp (Fig. 6). The release 63 gene starts at 650,758,562 bp, giving a displacement of 9,880,673 bp. Our evidence model carries suffix .4. The left anchor gene starts 90 bp before the published .2 transcript. Both focal starts lie distal to the bracket. The local correspondence is compatible with retention on a rearranged segment, while competing matches to 7D, 4A and 7A leave the donor and direction unresolved.

Of the original three published wheat constructs, only the 507-residue TaFAR4 sequence (AMR68894.1) matched a Chinese Spring protein exactly, TraesCS5A03G1240000.1.CDS. The published yeast assay produced primary alcohols with C24 as the predominant chain length [4]. A wider panel of eight published wheat sequences also yielded a unique exact match for TaFAR5. Although all 41 names in the earlier FAR preprint [8] were identifiable, the retrieved records provided no traceable source sequence for any of those names. Individual correspondence to that list remains unresolved.

The spike was the most frequent peak organ among eligible Chinese Spring SDR117E loci, including 18 of 32 after exclusion of model conflicts. All 39 Chinese Spring strict targets with biological-process annotations belonged to SDR117E. Upstream motif hits often shared genomic intervals. We therefore treat the expression, motif and annotation summaries as context for selecting loci for further study (S5).

## Discussion

### An inherited neighborhood can contribute many observations

A concentration on group 2 and an excess of nearby partners describe different aspects of SDR114C organization. The first places much of the family in one homoeologous group. The second shows that even within chromosomes carrying many copies, those copies occupy a restricted set of neighborhoods. Removing the leading arrays left both patterns visible. The occurrence of local clustering in SDR117E and SDR119C makes proximity alone a poor diagnostic of a distinctive evolutionary history for SDR114C.

The dependence on block definition helps explain how a conspicuous pattern can carry limited information about the number of evolutionary changes. Each member of a large array contributes a positive partner indicator. If descendants inherit the array, each descendant contributes another set of positive indicators. Equal weighting of local components reduces the influence of array size. Connecting corresponding components across lineages also reduces the influence of repeated inheritance. Under the broadest rule the data accommodate no mean excess across blocks. This result limits the case for repeated independent concentration across lineages.

The restricted linkage analysis shows why it would be misleading to select one block definition on the strength of its interval. Allowing a chain of competing matches can collapse distantly related arrays into one large block. Requiring a single partner at both ends preferentially removes links in duplicated regions and can leave related arrays separate. Both operations change which neighborhoods dominate the average. Resolving these alternatives requires better estimates of local ancestry, including the intervening sequence between copies.

### What conserved order adds to gene trees

Genome-wide evidence of recent duplication in Triticeae [12] makes local gains plausible. At this particular neighborhood, however, a model of exclusively recent, separate gains would also have to account for two cross-lineage splits and consistent copy order relative to the surrounding genes. Inheritance of neighboring copies provides a joint explanation. Subsequent gain, loss or exchange could have changed the rest of the array. The evidence identifies a recurring relationship between two groups of copies without specifying the size or boundaries of the ancestral cluster.

Several features constrain that interpretation. The search focused on splits containing the *T. urartu* pair and spanning selected lineages. Tree variants share sequences, and the flanks used to orient segments also helped identify comparable neighborhoods. Their agreement cannot be counted as a series of independent replications. Isoform choice changes some of the closest sequence comparisons, and unresolved bases interrupt several joins. The local matches in *Ae. longissima* and Jagger extend the observation to other materials, although shared haplotypes and annotation transfer remain plausible sources of similarity.

Individual members of the region also occur in trait-oriented studies. Zhu et al. [35] discussed expression of TraesCS2A03G0903900 in their analysis of a wheat kernel-number interval. That report places a named gene in a biological context. Our comparison concerns the positions and relative order of multiple copies across references. Neither the spatial excess nor the presence of a gene in a mapped interval identifies the causal gene for a trait.

The provisional neighbor in wild emmer illustrates a second limitation on reconstruction. Strict classification alone gives a segment with only group I. Its next coding locus appears on the group II side when the tree is expanded. That observation makes omission of a copy a viable explanation for this segment. It cannot establish that missing representatives elsewhere, including in the D lineage, have the same explanation.

### Interpreting a zero in a family inventory

The SDR368C comparison exposes two routes to a strict zero. A short model can omit sequence that aligns to a longer relative. Alternatively, a longer annotation can include an upstream extension that prevents it from meeting the same completeness criteria. In the latter case the candidate can be shorter than the published protein. Selecting the longest isoform would therefore leave a systematic ambiguity about coding boundaries.

The improved AL8/78 assembly was developed in part to distinguish assembly discrepancies from biological differences [18]. Here agreement across assemblies anchors the proposed reading frames to genomic DNA in that accession. For wild emmer, the availability of a newer genome study [19] did not by itself supply matched sequence for the intervals evaluated here. Agreement of predicted exon structures can reflect common homology evidence. Even a read that spans a junction exactly may come from a different homoeologue, as the second 2B junction illustrates.

These distinctions matter for ancestral-state inference. Encoding a strict zero as an observed loss would make a reconstruction depend on the treatment of alternative starts and partial models. A more informative record would retain a provisional locus, its local DNA support and the uncertainty in transcript structure as separate observations. A complete transcript spanning the proposed extension and discriminating positions could resolve continuity and locus assignment. Evidence of translation would still be required to identify the start used by the protein.

### Coordinate and functional evidence have distinct limits

The 4A example illustrates a related problem of scale. Work on the 7BS/4AL rearrangement already places the wild emmer model in the relevant block [13, 14]. Our comparison connects that annotation to two present-day positions with unequal support and compares the surrounding genes across materials. Rearrangements reconstructed across Triticeae [15] and accession-specific assemblies [36] also caution against transporting a breakpoint coordinate directly from one assembly to another. The position of the gene within a known block cannot establish the direction of transfer or the ancestral copy state.

Exact sequence identity gives a narrower and more useful connection to experiments. The TaFAR4 match links one reference protein to an assayed construct. Experiments on other FAR proteins address distinct substrates, tissues and genetic backgrounds [5, 6, 7, 37, 38]. Extending the TaFAR4 assay result to neighboring or coexpressed genes would conflate these contexts. The restriction of the Chinese Spring biological-process target set to a single family likewise explains why pooled annotation enrichment provides little independent evidence of a shared function across all four families.

Finally, the four-family comparison is conditional on the available profiles and the architecture rules. The change in SDR460A eligibility shows how strongly those rules can shape which families reach comparative analysis. A broadly representative survey would require independent family-specific controls and comparable annotation quality across materials. The present samples also represent particular accessions and ploidy levels. They cannot estimate population frequencies of structural variants.

## Conclusions

SDR114C clustering persists after matching local genomic context, but its magnitude across neighborhoods depends on how related copies are linked. Two conserved copy groups support inheritance of neighboring genes without resolving the full ancestral array. For SDR368C, concordant genomic intervals in AL8/78 show why coding potential, transcript structure and gene loss must be assessed separately.

## List of abbreviations

BIC, Bayesian information criterion. CDS, coding sequence. FAR, fatty acyl-CoA reductase. ML, maximum likelihood. SDR, short-chain dehydrogenase/reductase. TPM, transcripts per million. Reference abbreviations are defined in Table 1.

## Declarations

### Ethics approval and consent to participate

Not applicable. This computational study used public plant genome annotations and sequence records.

### Consent for publication

Not applicable. The study contains no individual participant data.

### Availability of data and materials

The public assemblies and annotations are identified in Table 1 and Methods. Read subsets came from DRR842310, DRR842311, DRR842313, DRR842314, DRR842316, DRR842318, SRR11514769 and SRR11514770. Derived tables, trees and genomic opportunities accompany this article as Additional files 1–4. The original sequence files must be obtained from their providers. We could not retrieve matching genomic DNA for direct extraction of the newer Zavitan models. [AUTHOR CONFIRMATION REQUIRED: confirm release permissions, repository access and any required permanent accession before submission.]

### Code availability

The original analysis scripts and reference outputs correspond to the versioned WheatFamily-Agent checkout [39]. Additional file 3 includes the scripts for the targeted checks. [AUTHOR CONFIRMATION REQUIRED: confirm public access, software licence and archival identifier.]

### Competing interests

[AUTHOR CONFIRMATION REQUIRED: obtain disclosures from every author.]

### Funding

[AUTHOR CONFIRMATION REQUIRED: list funding bodies, award numbers and funder roles.]

### Authors’ contributions

[AUTHOR CONFIRMATION REQUIRED: add individual contributions and confirm approval of the final version.]

### Acknowledgements

[AUTHOR CONFIRMATION REQUIRED: verify names and permissions or indicate that none apply.]

## References

1. Kallberg Y, Oppermann U, Jörnvall H, Persson B. Short‐chain dehydrogenases/reductases (SDRs). European Journal of Biochemistry. 2002;269(18):4409-4417. https://doi.org/10.1046/j.1432-1033.2002.03130.x

2. Persson B, Kallberg Y, Bray JE, Bruford E, Dellaporta SL, Favia AD, et al. The SDR (short-chain dehydrogenase/reductase and related enzymes) nomenclature initiative. Chemico-Biological Interactions. 2009;178(1-3):94-98. https://doi.org/10.1016/j.cbi.2008.10.040

3. Moummou H, Kallberg Y, Tonfack LB, Persson B, van der Rest B. The Plant Short-Chain Dehydrogenase (SDR) superfamily: genome-wide inventory and diversification patterns. BMC Plant Biology. 2012;12:219. https://doi.org/10.1186/1471-2229-12-219

4. Wang M, Wang Y, Wu H, Xu J, Li T, Hegebarth D, et al. Three TaFAR genes function in the biosynthesis of primary alcohols and the response to abiotic stresses in Triticum aestivum. Scientific Reports. 2016;6(1):25008. https://doi.org/10.1038/srep25008

5. Wang M, Wu H, Xu J, Li C, Wang Y, Wang Z. Five Fatty Acyl-Coenzyme A Reductases Are Involved in the Biosynthesis of Primary Alcohols in Aegilops tauschii Leaves. Frontiers in Plant Science. 2017;8:1012. https://doi.org/10.3389/fpls.2017.01012

6. Wang Y, Wang M, Sun Y, Hegebarth D, Li T, Jetter R, et al. Molecular Characterization of TaFAR1 Involved in Primary Alcohol Biosynthesis of Cuticular Wax in Hexaploid Wheat. Plant Cell Physiol. 2015;56(10):1944-1961. https://doi.org/10.1093/pcp/pcv112

7. Chai G, Li C, Xu F, Li Y, Shi X, Wang Y, et al. Three endoplasmic reticulum-associated fatty acyl-coenzyme a reductases were involved in the production of primary alcohols in hexaploid wheat (Triticum aestivum L.). BMC Plant Biol. 2018;18(1):41. https://doi.org/10.1186/s12870-018-1256-y

8. Shi S, Chai G, Ren H, Nan W, Wu H, Wang Y, et al. Genome-wide identification and expression analysis of the FAR gene family in hexaploid wheat (Triticum aestivum L.). bioRxiv [Preprint]. 2018. https://doi.org/10.1101/424739

9. International Wheat Genome Sequencing Consortium (IWGSC). Shifting the limits in wheat research and breeding using a fully annotated reference genome. Science. 2018;361(6403):eaar7191. https://doi.org/10.1126/science.aar7191

10. Zhu T, Wang L, Rimbert H, Rodriguez JC, Deal KR, De Oliveira R, et al. Optical maps refine the bread wheat Triticum aestivum cv. Chinese Spring genome assembly. Plant J. 2021;107(1):303-314. https://doi.org/10.1111/tpj.15289

11. Ramírez-González RH, Borrill P, Lang D, Harrington SA, Brinton J, Venturini L, et al. The transcriptional landscape of polyploid wheat. Science. 2018;361(6403):eaar6089. https://doi.org/10.1126/science.aar6089

12. Wang X, Yan X, Hu Y, Qin L, Wang D, Jia J, et al. A recent burst of gene duplications in Triticeae. Plant Commun. 2022;3(2):100268. https://doi.org/10.1016/j.xplc.2021.100268

13. Dvorak J, Wang L, Zhu T, Jorgensen CM, Luo MC, Deal KR, et al. Reassessment of the evolution of wheat chromosomes 4A, 5A, and 7B. Theor Appl Genet. 2018;131(11):2451-2462. https://doi.org/10.1007/s00122-018-3165-8

14. Berkman PJ, Skarshewski A, Manoli S, Lorenc MT, Stiller J, Smits L, et al. Sequencing wheat chromosome arm 7BS delimits the 7BS/4AL translocation and reveals homoeologous gene conservation. Theor Appl Genet. 2012;124(3):423-432. https://doi.org/10.1007/s00122-011-1717-2

15. Yan X, Yu R, Wang J, Jiao Y. Ancestral genome reconstruction and the evolution of chromosomal rearrangements in Triticeae. J Genet Genomics. 2025;52(6):761-773. https://doi.org/10.1016/j.jgg.2024.12.017

16. Ma J, Stiller J, Berkman PJ, Wei Y, Rogers J, Feuillet C, et al. Sequence-Based Analysis of Translocations and Inversions in Bread Wheat (Triticum aestivum L.). PLoS ONE. 2013;8(11):e79329. https://doi.org/10.1371/journal.pone.0079329

17. Mazzucotelli E, Forestan C, Zastrow‐Hayes G, Swarbreck D, Lev‐Mirom Y, Cavalet‐Giorsa E, et al. Durum Wheat cv. Svevo Reference Genome Rel.2.0: A Comprehensive Tool for Wheat Genomics. Plant Biotechnology Journal. 2026;24(10):5460-5479. https://doi.org/10.1111/pbi.70673

18. Maratikyathanahalli Srikanta R, Wang L, Zhu T, Deal KR, Huo N, Gu YQ, et al. Aegilops tauschii genome assembly v6.0 with improved sequence contiguity differentiates assembly errors from genuine differences with the D subgenome of Chinese Spring wheat assembly IWGSC RefSeq v2.1. G3: Genes, Genomes, Genetics. 2025;15(5):jkaf042. https://doi.org/10.1093/g3journal/jkaf042

19. Yi C, Liu Q, Shen L, Zhang J, Zhu C, Wang T, et al. Near-complete assembly of wild emmer wheat unveils centromere reorganization during polyploid evolution. Nature Genetics. 2026;58(11):2960-2971. https://doi.org/10.1038/s41588-026-02808-3

20. Ensembl Plants. Ensembl Plants release 63 BioMart archive. https://jun2026-plants.ensembl.org/biomart/martview. Accessed 14 Dec 2026.

21. Katoh K, Standley DM. MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability. Molecular Biology and Evolution. 2013;30(4):772-780. https://doi.org/10.1093/molbev/mst010

22. Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, et al. IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. Mol Biol Evol. 2020;37(5):1530-1534. https://doi.org/10.1093/molbev/msaa015

23. Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. Nat Methods. 2017;14(6):587-589. https://doi.org/10.1038/nmeth.4285

24. Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods. 2021;18(4):366-368. https://doi.org/10.1038/s41592-021-01101-x

25. Yang Z. PAML 4: Phylogenetic Analysis by Maximum Likelihood. Mol Biol Evol. 2007;24(8):1586-1591. https://doi.org/10.1093/molbev/msm088

26. Genome Warehouse. Aegilops longissima SAMC490532. https://ngdc.cncb.ac.cn/gwh/Assembly/24533/show. Accessed 14 Dec 2026.

27. European Nucleotide Archive. Triticum aestivum cultivar Jagger. https://www.ebi.ac.uk/ena/browser/view/GCA_903993795.1 https://www.ebi.ac.uk/ena/browser/view/LR862511.1. Accessed 14 Dec 2026.

28. WheatOmics 2.0 and ENA. Chinese Spring developmental atlas PRJEB5314. https://wheatomics.sdau.edu.cn/expression/. Accessed 14 Dec 2026.

29. Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, Castro-Mondragon JA, Ferenc K, Kumar V, et al. JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. Nucleic Acids Res. 2024;52(D1):D174-D182. https://doi.org/10.1093/nar/gkad1059

30. KEGG. KEGG REST and organism-specific gene and pathway records. https://www.kegg.jp/kegg/rest/. Accessed 14 Dec 2026.

31. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. Journal of the Royal Statistical Society Series B: Statistical Methodology. 1995;57(1):289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

32. VanGessel C, Hamilton J, Tabbita F, Dubcovsky J, Pearce S. Transcriptional signatures of wheat inflorescence development. Scientific Reports. 2022;12(1):17224. https://doi.org/10.1038/s41598-022-21571-z

33. Chen J, Watson-Lazowski A, Kamble NU, Vickers M, Seung D. Gene expression profile of the developing endosperm in durum wheat provides insight into starch biosynthesis. BMC Plant Biology. 2023;23(1):363. https://doi.org/10.1186/s12870-023-04369-7

34. European Nucleotide Archive. Published wheat FAR coding sequences. https://www.ebi.ac.uk/ena/browser/view/KJ675403.1 https://www.ebi.ac.uk/ena/browser/view/KT963076.1 https://www.ebi.ac.uk/ena/browser/view/KT963077.1. Accessed 14 Dec 2026.

35. Zhu M, Wu Y, Hu G, Xu D, Li T, Wang Y, et al. Fine mapping and candidate gene analysis of qKnps-2A for kernel number per spike in wheat. BMC Plant Biology. 2026;26(1):1911. https://doi.org/10.1186/s12870-026-09727-9

36. Liu S, Li K, Dai X, Qin G, Lu D, Gao Z, et al. A telomere-to-telomere genome assembly coupled with multi-omic data provides insights into the evolution of hexaploid bread wheat. Nature Genetics. 2025;57(4):1008-1020. https://doi.org/10.1038/s41588-025-02137-x

37. Liu Y, Chen B, Qin Z, Jiang P, Yang Y, Wang C, et al. TaFAR5–TaFAR3 module regulates cuticular wax biosynthesis and drought tolerance in wheat. New Phytologist. 2025;248(4):1802-1821. https://doi.org/10.1111/nph.70512

38. Niu F, Liu Z, Bai J, Liu Y, Yuan S, Zhai N, et al. TaFAR9 and TaFAR10 synergistically regulate fertility conversion of photo-thermo-sensitive genic male sterility lines in wheat by modulating ROS homeostasis. International Journal of Biological Macromolecules. 2025;285:138269. https://doi.org/10.1016/j.ijbiomac.2024.138269

39. WheatFamily-Agent. Triticeae SDR analysis snapshot, revision 53dc64dd. https://github.com/songsofdawn/wheatfamily-agent/tree/53dc64ddb6453b56cf5e9e700f4c0914b27efcef/projects/SDR. Accessed 14 Dec 2026.

## Figure legends

**Fig. 1. Composition and architecture of four SDR families.** (A) Each cell gives strict loci followed by all core provisional loci, including the strict subset. Unplaced genes contribute to both counts. (B) Median exon counts and protein lengths use one evidence transcript per strict locus. Each horizontal map shows the protein at the lower median length after sorting by length and gene ID. Separate tracks mark Pfam hits above gathering thresholds on a shared residue scale. These examples illustrate features used in selection.

**Fig. 2. Chromosome occupancy and local proximity.** (A) Ticks can overlap. Each tick locates a strict SDR114C midpoint along a group 2 chromosome, scaled to its own length. Counts sum to 78. (B) Observed fractions divided by simulation means for seven group tests (model A) and the within-chromosome partner test (model B). Asterisks mark Holm-adjusted P < 0.05 across 32 tests. (C) Observations, matched means and central 95% ranges of the simulated null distributions for 110 placed SDR114C loci. The simulations used 375,806 eligible positions and 99,999 draws per model.

**Fig. 3. Sensitivity to large arrays and shared ancestry.** (A) Filled circles show observed proportions and open squares matched means for selected SDR114C comparisons. The denominator changes with exclusions. Lineage omissions include related diploids. (B) Each block receives equal weight within the three original linkage scenarios. The post hoc restricted-link analysis is in S7. G2 denotes group 2 and Near denotes partner presence. Points show mean observed minus expected proportions in percentage points. Lines span percentile intervals from 2,000 whole-block resamples. The vertical reference marks zero. Both intervals include zero after broad merging.

**Fig. 4. Conserved order of two SDR114C copy groups.** (A) Four neighborhoods use separate physical axes in Mb. Arrowheads mark strand at gene midpoints. Barley is reversed to align flanks. I and II denote the focal splits. (B) Strict tip membership and ultrafast bootstrap support for the two splits in four trees. The complete protein tree appears in Additional file 2. S8 maps every tip to its original gene and lists all eight paired segments. (C) Additional B10 candidates between flanking anchors in two materials. Each line has its own scale. These comparisons test local correspondence.

**Fig. 5. Candidate coding structures and independent evidence.** (A) Upper and lower tracks compare annotated and candidate coding segments, measured from each local left boundary. Signs denote genomic strand. Lengths are in amino acids. Each local origin is the smallest genomic coordinate in the two tracks. Only AL8/78 has an exact span match in a second assembly. For Zavitan we lacked independent genomic sequence for this comparison. (B) Selected read segments on the proposed TRIDC2BG049700 CDS use zero-based, half-open coordinates. Dashed lines indicate junctions. The first 83 nt lack support. The second junction read differs by only one nucleotide from a 2A alternative. Separate segments do not establish a full transcript.

**Fig. 6. Sensitivity of family counts and chromosomal interpretation.** (A) The two observed sets overlap. Each hypothetical count starts from the strict set, with additions restricted to the six target loci. Occupancy counts references with at least one SDR368C member. (B) The shaded bracket spans transcript starts in the published Zavitan chromosome 4A analysis [13]. The focal .5 transcript was assigned to block 7 in that study. Its gene and transcript starts lie distal to the bracket. The labels give both starts in base pairs.

## Additional files

**Additional file 1.** XLSX. Study tables. S1–S10 summarize membership, tree comparisons, local pairs, divergence, expression, chromosome history, spatial tests, copy order, coding models and offset checks.

**Additional file 2.** PDF. Supplementary figures. The 78-tip tree is followed by reference, isoform, divergence and expression comparisons.

**Additional file 3.** ZIP. Derived evidence and reproducibility files. Tab-delimited data, trees, identifiers, field definitions and scripts for targeted checks, grouped as S1–S10. Extract with a standard ZIP utility.

**Additional file 4.** ZIP. Genomic opportunity set. Tab-delimited coding positions, ranks, matching strata and membership indicators for S7. Extract with a standard ZIP utility.
