# Comparative genomics and molecular evolution of four short-chain dehydrogenase/reductase families across seven Triticeae reference genomes

*Review copy. Author names, affiliations, corresponding author, contributions, funding and competing interests await author confirmation.*

## Abstract

Local duplication, allopolyploidy and gene-model recovery can influence comparative estimates of gene-family size in wheat and its relatives. We integrated genome annotation, protein phylogenies, collinearity and coding-sequence comparisons for 316 strict loci in four short-chain dehydrogenase/reductase families across seven Triticeae references. SDR117E contained 142 loci and had the longest median protein and highest median exon count. SDR114C accounted for 79 of 125 strict duplication candidate edges. Of these 125 edges, 54 local edges in 31 connected clusters and two segmental edges met formal rate criteria. In a separate priority homology cohort, 288 of 394 pairs across 19 orthogroups qualified for formal rate estimates. Family medians of orthogroup dN/dS medians ranged from 0.068 to 0.129, consistent with average coding constraint over the regions compared. Local collinearity and phylogenetic splits that persisted across tested isoforms support coexistence of two SDR117E configurations on 4A and 7A by the AABB stage, with their origin unresolved. Chinese Spring atlas data revealed differences in observed peak organs and expression breadth. One Chinese Spring SDR117E protein exactly matched the published TaFAR4 construct with heterologous evidence for primary-alcohol production. Reference and model sensitivity constrain inference about gene-family expansion, duplicate history and function.

**Keywords** — short-chain dehydrogenase/reductase, Triticeae, gene duplication, allopolyploidy, homoeology, fatty acyl-CoA reductase


## Introduction

The short-chain dehydrogenase/reductase (SDR) superfamily includes diverse enzymes with related nucleotide-binding fold architectures and markedly different sequences and substrate ranges. The classical and extended groups and the numbered SDR families provide a framework for comparing proteins whose shared motifs alone offer limited functional resolution [1,2]. Wheat fatty acyl-CoA reductases (FARs) illustrate this distinction. Published assays of three wheat FAR constructs yielded different primary-alcohol product profiles [8]. In a genome survey, domain architecture and sequence relationships can delimit candidate families. Activity and product specificity require evidence tied to the tested protein.

Local duplication, chromosome rearrangements and allopolyploidy can each contribute to the present composition of Triticeae gene families. Bread wheat combines A, B and D subgenomes, while durum wheat and wild emmer carry A and B. Diploid relatives of the A and D lineages, barley and rye provide contrasts outside the polyploid wheat genomes. Studies have documented subgenome-resolved gene organization and tissue-dependent expression balance in bread wheat, while assembly revisions and chromosome-scale comparisons have revealed complex rearrangements involving chromosomes 4A, 5A and 7B [3–7]. These observations motivate comparisons anchored to specific reference versions and to the genomic neighborhood of each copy.

We asked how composition, gene structure and chromosomal distribution vary among SDR114C, SDR117E, SDR119C and SDR368C across seven Triticeae references. We examined the association of local duplications and homoeologous representation with those patterns, and evaluated how coding-sequence filters, sequence models and search versions constrain evolutionary inference. We also examined whether the SDR117E 4A and 7A configurations are consistent with coexistence in the AABB lineage. Developmental expression, upstream motif matches, functional annotations and exact correspondence to a published FAR construct complemented the evolutionary comparisons.

## Materials and Methods

### Reference assemblies and frozen cohorts

We used official Ensembl Plants release 63 assemblies, GFF3 annotations, coding sequences (CDS) and protein sets (Table 1) [18]. We identified a locus by reference material, assembly and original gene ID. The archived provisional v0.3 screen used profile and sequence-similarity evidence across all official protein isoforms before integrating assignments at the locus level. The execution snapshot records family models, reference sets, sequence coverage criteria, PyHMMER 0.12.3 and BLASTP 2.17.0+ where used, and distinct provenance for the historical Chinese Spring screen. The strict subset required high-confidence identity, formal family support, an apparently intact protein and complete CDS, no disqualifying residue-integrity warning or unresolved family, isoform or non-SDR competition, and a compatible core domain or FAR architecture. The latter required both PF07993 and PF03015 at the archived Pfam gathering cutoffs with ≥50% model coverage each. Full rules and per-locus evidence are in Table S1. The 316 frozen strict loci constituted the primary cohort, and the nested 393-locus core provisional set was used for inclusion sensitivity.

### Gene structure, chromosomes and phylogeny

Gene, transcript and protein identities were linked through official GFF3 ID and Parent fields and the sequence registry. We used the frozen evidence model (E) for structure summaries and tracked the official representative model (R) and historical tree model (T) separately. Exon and CDS segments were reconstructed strand-wise with GFF3 phase and checked against official CDS and peptide translations. Archived Pfam gathering-threshold calls and fixed sequence motifs were assessed in each model's own coordinates. Abundance used a denominator of 1,000 deduplicated same-release coding loci or one megabase of matching assembly sequence. A coding locus required a same-sequence, same-strand transcript with valid CDS phase fields and linked official CDS and protein IDs. Primary-chromosome densities used matched chromosome lengths and coding counts, with unplaced loci tabulated separately.

Archived unrooted maximum-likelihood (ML) trees included selected protein models and documented reference tips. Alignments used MAFFT v7.526 with `--auto --thread 1`. IQ-TREE 2.4.0 ModelFinder chose among LG, WAG, JTT, VT, Dayhoff and PMB with optional site-rate models by BIC [9–11]. Strict-tree models in family order were JTT+I+G4, JTT+R4, JTT+R2 and WAG+G4. Joint support required SH-aLRT ≥80 and ultrafast bootstrap ≥95, each from 1,000 replicates. Model sensitivity compared realigned controls with E replacement under fixed substitution models and seed 31523, using normalized unrooted Robinson–Foulds (RF) distance and split retention. The Td 7A paired mask retained shared residue-coordinate columns with ≥80% occupancy among unchanged tips and a residue in both alternative Td models. Tip-linked displays use the actual T model (Table S2).

### Collinearity, duplication and copy representation

The historical Phase 04A screen queried longest official proteins at up to 12 coding loci flanking either side of a focal locus. Candidate flanking matches required ≥50% identity and ≥70% reciprocal coverage. We evaluated unique reciprocal flanking matches and required at least two ordered anchors on each side, allowing reverse order. Focal-family loci were excluded as anchors. Target proteins required ≥35% identity and ≥55% reciprocal coverage. Candidate orthology combined bilateral collinearity with the archived tree and evaluation of provisional competing copies. Phase 04D replayed the 19,847 query–database combinations reaching the output cap using DIAMOND 2.2.9 with uncapped target output, retaining the original settings and unsaturated rows [12]. Phase 04D was used for primary pair inference, while Phase 04A supplied matched-filter sensitivity and historical slot projections.

We grouped multiple records by unordered assembly-qualified locus pair. Adjacent homologous loci were tandem candidates and rank separations of two to ten defined proximal candidates. Within-lineage pairs in non-overlapping neighborhoods with bilateral collinearity were eligible segmental candidates. Local edges on a chromosome defined connected clusters. Participation refers to unique incident loci divided by strict loci in the relevant family and reference. Candidate-group representation tallied joint A/B/D (bread wheat) or A/B (durum and wild emmer) membership. A separate Ta triad registry required all three pairwise links. We reconciled projected slots by group, lineages, assembly and resolved locus or anchored interval. Verified detection required a unique target, reciprocal projection, 04D bilateral collinearity and compatible chromosome number and group membership. Archived TBLASTN evidence used an HSP E-value ceiling of 10⁻⁴, ordered same-strand chains and GFF3 intersection (Tables S3–S4).

### Coding-sequence divergence and the SDR117E focal comparison

Priority homology pairs had strict endpoints, bilateral collinearity, shared candidate-group membership and no unresolved closer competitor under the archived evidence rule. E sequences were checked by hash. After removal of verified terminal stops, proteins were aligned using MAFFT v7.526 (`--globalpair --maxiterate 1000 --thread 1`) and back-translated. Columns with a gap in either sequence were removed. Main criteria required ≥150 comparable codons and ≥80% coverage of each model, with a diagnostic floor of 100 codons and 70%. Pairwise CODEML in PAML v4.10.10 used runmode −2, F3×4 codon frequencies and free kappa and omega [13]. The best likelihood of three runs (starting kappa/omega 2.0/0.4, 1.2/0.1 and 5.0/1.5) was retained with start-point, convergence, boundary and precision checks. Formal rates required 0.01 ≤ dS < 2 and at least five synonymous changes averaged across shortest stop-free codon paths. Ratios were undefined for identical compared CDS or zero dS. We compared YN00 and Biopython 1.88 NG86 on the same alignments.

We summarized priority rates by within-orthogroup medians followed by family medians, with percentile intervals from 2,000 group resamples for families with ≥3 groups (seed 31523). Local rates used relation-specific cluster medians, and each segmental comparison retained the pair as unit. Sensitivity used 100/150/200 codons, 70/80/90% coverage, lower dS limits of 0.005/0.01/0.02 and upper limits of 1/2/3. The Td 7A comparison also used the shared 478-codon interval (Table S5).

We integrated local 4A and 7A tree splits and isoform sensitivity with Phase 04E flank order, locus coordinates and independent Svevo Rel.2.0 alignments [7]. The local workflow examined ±20, ±50 and ±100 coding genes or ±1 and ±5 Mb, with reciprocal unique top-scoring anchors requiring ≥50% identity and ≥70% reciprocal coverage. An extended ±260-gene screen for chromosome-group switches was compared with separately aligned endpoints in Svevo Rel.2.0 (Table S6). All main durum denominators derive from Svevo v1.

### Developmental expression and upstream regions

We used gene-level mean TPM and provider SD from the paired WheatOmics 2.0 Chinese Spring developmental atlas (PRJEB5314) [19]. Related published work used developmental wheat profiles to investigate spike dominance [15]. Three stages each were sampled for root (Z10/Z13/Z39), stem (Z30/Z32/Z65), leaf (Z10/Z23/Z71), spike (Z32/Z39/Z65) and grain (Z71/Z75/Z85). Forward and reverse atlas queries and the January 2024 GrainGenes correspondence reconciled RefSeq v2.1 03G and RefSeq v1.1 02G identifiers. Official translations were compared for audit. Peak-organ summaries used complete profiles with maximum mean TPM ≥1, counting each tied organ once per gene. Breadth counted conditions with TPM ≥1. Five-organ Tau applied Σ(1 − xᵢ/max(x))/4 to the three-stage averages per organ in eligible profiles. For historical strict A/B/D triads, relative copy TPM was calculated if summed TPM was ≥1. Atlas analyses were descriptive. A separate Kronos endosperm comparison used exact Svevo v1 E-transcript entries in GSE216253 (Chen et al., Supplementary File 2), with three biological replicates at each of eight days-after-anthesis time points [16] (Table S7).

We extracted up to 2 kb or 1 kb upstream of the annotated E-transcript 5′ boundary in the official genome, clipping at sequence bounds and truncating at the nearest coding-gene overlap on either strand. We scanned both strands with 805 JASPAR CORE 2024 non-redundant plant profiles using Biopython 1.88, a pseudocount of 0.5 per nucleotide and a uniform independent-base background [17]. Positions with non-ACGT bases were excluded. Log-odds weights rounded to 0.01 bit yielded discrete upper-tail probabilities by convolution. Benjamini–Hochberg (BH) correction was applied across all finite positions in the seven references and both strands separately per matrix and window size [14]. Candidates required p ≤10⁻⁴ and q ≤0.05. Densities used kilobases of ACGT sequence.

### Functional annotations and published FAR references

We used exact gene-ID GO associations and evidence codes from Ensembl Plants release 63 BioMart [18]. Coding gene sets matched the official GFF3 sets. One-sided hypergeometric tests covered every background term, including terms with zero target hits, using coding genes with eligible annotations in the relevant domain. BH correction was applied separately by reference, cohort and domain. Cohorts comprised the all-strict group per material and the four Chinese Spring families separately. KEGG links used assembly-matched reciprocal unique NCBI GeneID cross-references [20]. Pathway tests used uniquely linked coding genes with an eligible pathway annotation, with one-sided hypergeometric tests and BH adjustment by reference and cohort. KO and pathway associations were tracked separately (Tables S8–S9).

We translated archived ENA CDS features for the published TaFAR2, TaFAR3 and TaFAR4 constructs (AIZ97193.1, AMR68893.1 and AMR68894.1), checked full peptide identity against the official Chinese Spring proteome and screened for near matches with BLASTP 2.17.0+ (SEG, one HSP per target, E ≤10⁻¹⁰, cap of 50) [8,21]. Near-best hits required ≥95% of the best bit score and ≥90% coverage of both proteins. We used the original experimental assay context for each tested sequence.

## Results

### Family representation across seven reference genomes

The archived screen recorded 5,291 candidate and 2,547 provisionally admitted SDR loci. Four families supplied 316 strict comparison loci and 393 core provisional loci. SDR117E was the largest family in every strict reference cohort, and SDR368C the smallest or tied for smallest (Figure 1, Table 1). Chinese Spring contributed the largest raw count (95 loci) but ranked below Lo7 and Morex after coding-locus normalization (0.895, 1.190 and 1.144 loci per 1,000, respectively). Expanding to the provisional cohort moved the highest normalized abundance to Morex (1.228 per 1,000). Zavitan increased from 0.463 to 1.039 per 1,000. SDR368C had zero strict entries in Zavitan and AL8/78, which had four and two provisional entries, respectively. All six entries triggered frozen completeness criteria (Figure S1, Table S1).

**Table 1. Reference versions, strict locus counts and coding denominators.** Family counts include unplaced loci. Coding denominators are deduplicated within the matching release.

| Reference (code), assembly accession and annotation | SDR114C | SDR117E | SDR119C | SDR368C | Total | Coding loci |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| *Triticum aestivum*, Chinese Spring (Ta), IWGSC RefSeq v2.1, GCA_018294505.1, 2018-04-IWGSC/2023-06 | 35 | 39 | 15 | 6 | 95 | 106,190 |
| *T. turgidum* subsp. *durum*, Svevo (Td), Svevo v1, GCA_900231445.1, 2017-05-Svevo.v1 | 22 | 30 | 6 | 3 | 61 | 66,545 |
| *T. turgidum* subsp. *dicoccoides*, Zavitan (Tdic), WEWSeq v1.0, GCA_002162155.1, 2017-05-WEWSeq | 11 | 13 | 5 | 0 | 29 | 62,569 |
| *T. urartu*, G1812 (Tu), Tu2.0, GCA_003073215.1, IGDB_Final | 11 | 12 | 5 | 1 | 29 | 41,449 |
| *Aegilops tauschii*, AL8/78 (Aet), Aet v4.0, GCA_002575655.1, 2017-10-UCD/2017-10 | 7 | 9 | 4 | 0 | 20 | 39,614 |
| *Hordeum vulgare*, Morex (Hv), Morex V3, GCA_904849725.1, 2021-04-JHI | 14 | 19 | 5 | 3 | 41 | 35,825 |
| *Secale cereale*, Lo7 (Sc), Lo7, GCA_902687465.1, Feb2019.HC | 11 | 20 | 5 | 5 | 41 | 34,441 |
| **Strict total** | **111** | **142** | **45** | **18** | **316** | — |

### Phylogenetic relationships and gene structure

The 316 loci had 784 official transcript models. Median evidence-model exon counts for SDR114C, SDR117E, SDR119C and SDR368C were 5, 10, 6 and 1, with median protein lengths of 308, 498, 351 and 290.5 residues (Figure 2, Table S2). Both FAR domains occurred in all 142 strict SDR117E evidence models and in 156/171 core provisional SDR117E models. SDR117E retained the longest median protein length in the provisional set, while its median exon count fell to nine. The single-exon median persisted for SDR368C. A fixed cofactor-like sequence pattern matched 107/111 SDR114C and 33/45 SDR119C evidence models, and none of the strict SDR117E or SDR368C models.

The four strict ML trees had 67/111, 99/142, 26/45 and 6/18 jointly supported internal splits in family order. Between the strict and provisional trees, 65, 94, 22 and 5 shared splits retained joint support after comparison on common tips. Actual historical tree proteins differed from evidence proteins at 56 strict loci, comprising 22 SDR114C, 24 SDR117E and 10 SDR119C loci. In matched replacement comparisons, normalized RF was 0.225, 0.120 and 0.378, respectively, and 58/68, 90/99 and 15/26 control jointly supported splits remained jointly supported. SDR368C used the same sequences for E and T (Figure S2, Figure S3 and Figure S4).

### Chromosomal organization and homoeologous representation

Of 316 strict loci, 306 mapped to primary chromosomes. Eight of the ten unplaced loci belonged to SDR117E. The largest strict SDR114C chromosome counts were on Ta 2A, Ta 2B and Tu chromosome 2 (nine each, against coding denominators of 5,789, 6,098 and 6,464). The largest strict SDR117E count was six on Lo7 4R (4,837 coding loci). Lo7 5R held three of its five strict SDR368C loci (5,155 coding loci). These are within-reference concentrations (Figure 3, Table S2). The 04D replay increased bilateral collinear core-family pairs from 2,459 to 2,487. Strict and provisional cross-species orthology candidates decreased from 353 to 350 and from 537 to 533, respectively. All seven downgraded candidates belonged to SDR117E and were affected by newly recovered competing copies. Candidate orthogroup membership sets were concordant between 04A and 04D for each matched cohort (Table S3).

Phase 04D yielded 187 strict and 227 provisional candidate groups, including singletons. Complete Ta A/B/D representation occurred in 12 strict and 15 provisional candidate groups. The Td A/B counts were 7 and 12, and the Tdic counts were 5 and 15. The separate Ta three-edge registry contained 15 strict triads. In the copy-slot audit, 3,939 historical and overlay records resolved to 2,946 audit units. Of 179 verified reciprocal detections, 143 involved strict and 36 provisional-only members. Another 261 searched units lacked detected targets and reciprocal slot verification. The verified set quantifies representation in the sampled references. An ancestral-copy denominator remains undetermined (Figure 3, Tables S3–S4).

### Duplication candidates and coding-sequence divergence

The strict cohort contained 125 candidate duplication edges involving 121/316 loci, including 40 tandem, 83 proximal and two segmental edges. The 123 local edges formed 44 connected clusters. SDR114C supplied 79 edges and 55/111 participating loci in 17 local clusters. SDR117E supplied 35 edges, 47/142 participating loci, 18 local clusters and both segmental edges. SDR119C had seven edges and 14/45 participating loci, and SDR368C had four edges and 5/18 participating loci. Edges and connected clusters summarize present-day relationships, with the number of independent events unresolved (Figure 3).

Of 394 priority homology pairs, 336 met main alignment criteria and 288 met formal rate criteria, representing 19 of 26 candidate orthogroups. Median group-level dN/dS ranged from 0.0677 to 0.1288 among families (Figure 4, Table 2). These ratios are compatible with average constraint in the compared regions. Informative group counts were uneven and the retained pairs spanned 23 material-pair combinations and 50 lineage-pair strata.

**Table 2. Coding rates among formal priority pairs.** Rates are medians across contributing orthogroup medians. Percentile intervals use 2,000 draws over groups.

| Family | Qualified / priority pairs | Groups | dN | dS | dN/dS | Group bootstrap 95% interval for dN/dS |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| SDR114C | 87/107 | 6 | 0.0253 | 0.1840 | 0.1288 | 0.0586–0.2058 |
| SDR117E | 114/171 | 8 | 0.0201 | 0.1695 | 0.1229 | 0.0733–0.1909 |
| SDR119C | 63/89 | 3 | 0.0233 | 0.2374 | 0.1014 | 0.0872–0.1476 |
| SDR368C | 24/27 | 2 | 0.0127 | 0.1950 | 0.0677 | Not estimated |

Of the 125 strict duplication edges, 117 yielded estimates and 56 met all formal criteria. The 54 qualified local edges occupied 31 of 44 clusters, and two qualified edges were segmental. Tandem and proximal candidates contributed 18/38 and 36/77 qualified/estimated edges in 16 and 23 relation-specific clusters, with clusters shared across classes. Across-cluster median dS was 0.5752 and 0.5725, and median dN/dS was 0.2458 and 0.2657, respectively. The two segmental pairs had median dS 0.1120 and median dN/dS 0.1794.

The priority set contained 12 pairs with identical compared coding segments and 38 estimates with positive dS below 0.01. Historical protein identity was higher among estimated pairs excluded by formal filters than among qualified pairs (median 99.3% versus 95.2%). CODEML and YN00 ratios agreed within a factor of two in all 288 comparable qualified priority pairs. Pair-level rank correlations were 0.983 for dN/dS and 0.984 for dS. The sensitivity grid yielded 277–330 qualified priority pairs. Under the same numerical filters, broader strict A-type sets yielded 355 edges in 04A and 353 in 04D, including review edges outside the priority set (Figure S5, Table S5).

### SDR117E on chromosomes 4A and 7A

The candidate segmental pairs were TraesCS4A03G0970700–TraesCS7A03G0214000 (Ta) and TRITD4Av1G234280–TRITD7Av1G026230 (Td). Ta and Td loci on the same chromosome retained their 4A and 7A splits in the archived, single-isoform, paired-mask and family-wide comparisons. SH-aLRT support ranged from 99.5 to 100 for 4A and from 98.2 to 99.9 for 7A, with UFBoot 100 in the focal scenarios. Bilateral collinearity, the Zavitan 4A overlay (TRIDC4AG058480) alongside the established 7A counterpart (TRIDC7AG010200), and counterparts on both chromosomes in independent Svevo Rel.2.0 support coexistence by the AABB stage. The overlay preserves the frozen classification. The 4A neighborhood showed chromosome-group-7 affinities, and several anchor-switch intervals placed an endpoint near 655.906 Mb on Svevo Rel.2.0 4A. Separate endpoint alignments constrain a candidate region, with the continuous junction and donor unresolved (Figure 4, Figure S6, Table S6).

Within-reference dN/dS was 0.194 in Ta and 0.164 in Td. The Ta/Td 4A comparison yielded identical compared CDS and an undefined ratio. For Ta/Td 7A, dS was 0.00895 with Td isoform .8 and 0.00507 with .1 in the original comparisons. Within the common 478-codon interval, dN/dS was 0.208 and 0.372, respectively, with dS below the formal floor in both cases. The common interval included one synonymous codon difference between the two Td models.

### Developmental expression and upstream candidate motifs

All 95 strict Chinese Spring loci mapped to the atlas and had 15 condition means (1,425 values, including 409 zeros). Eighty-five loci reached 1 TPM in at least one condition. The SDR368C locus TraesCS5B03G0021200 had zero TPM throughout. Among threshold-eligible genes, the most common peak organs in SDR114C, SDR117E and SDR119C were root (11/30), spike (21/37) and grain (12/15), respectively. Median breadth across complete profiles was nine, two, two and seven conditions by family. Median five-organ Tau among eligible genes was 0.689, 0.938 and 0.998 in the first three families (Figure 5, Figure S7, Table S7).

All 15 strict three-edge Ta triads had complete profiles. All three copies shared a peak organ in eight groups, and 117/225 group–condition totals reached 1 TPM (Figure S8). The 4A candidate peaked at stem Z30 (2.543 TPM), while 7A peaked at leaf Z10 (2.108 TPM). At spike Z39 their means were 2.142 and 0.039 TPM respectively, and both were ≤0.008 TPM in all three grain conditions. The exact Svevo v1 entries for both focal models had zero TPM across 24 samples in the separate Kronos endosperm dataset. The sample-level PRJNA780107 replication and native Svevo expression remained BLOCKED.

Both upstream window sizes had usable sequence for 311/316 loci. Neighboring coding loci occupied the entire windows of the other five. The 2 kb windows comprised 586,721 ACGT bases and yielded 8,247 retained candidate positions in 301/311 loci. The 1 kb windows yielded 4,489 candidates in 288/311 loci. The most frequently matched classes in the 2 kb windows were other C4 zinc finger-type factors and AP2/EREBP (3,225 and 2,880 positions). Full 2 kb windows upstream of the Chinese Spring 4A and 7A candidates had 36 positions matching 18 models and 25 positions matching seven models, respectively. Shorter windows had 16 and 15 positions (Figure S9, Table S8).

### Functional annotations and experimental FAR references

BioMart supplied GO associations for 283/316 loci, and all 316 evidence proteins had archived Pfam gathering-threshold calls. The 38,977 eligible GO tests included the Chinese Spring combined molecular-function comparison, in which 39/95 target loci bore GO:0080019 (alcohol-forming very-long-chain fatty acyl-CoA reductase activity), compared with 45/69,910 eligible background loci (BH q = 1.31 × 10⁻¹⁰⁶ within the Chinese Spring combined molecular-function test family). Combined Ta biological-process and cellular-component effective study/background counts were 39/56,664 and 21/49,754. The corresponding wild emmer tests were BLOCKED for lack of eligible study loci in those domains.

The 655 eligible KEGG pathway tests used assembly-matched Ta and Hv backgrounds. Ta had 62 KO-linked and 51 pathway-linked strict loci. Of the latter, 27/51 were linked to cutin, suberine and wax biosynthesis versus 131/13,087 in the eligible background (taes00073, BH q = 1.85 × 10⁻³⁹). Morex had 33 KO-linked and 29 pathway-linked strict loci, with 18/29 versus 46/4,828 linked to the analogous pathway (hvg00073, BH q = 4.87 × 10⁻²⁹). The other five references lacked eligible assembly-matched KEGG links (Figure S10, Table S9).

The 507-residue TaFAR4 construct (AMR68894.1) matched TraesCS5A03G1240000.1.CDS along its entire sequence. In the published INVSur4# yeast assay the construct yielded C22:0–C26:0 primary alcohols, with C24:0 representing 83.2%. Heterologous plant assays also supported primary-alcohol production [8]. The matched Chinese Spring gene peaked at 10.931 TPM in spike Z39, with 5.254 TPM in stem Z65 and 4.790 TPM in spike Z65 (Figure 5). TaFAR2 and TaFAR3 full-coverage best matches had 99.595% and 99.598% identity, respectively, with three and two near-best loci. Neither yielded an exact match in the official proteome (Table S9).

## Discussion

### Family size and structure as observed in reference genomes

SDR117E was consistently the most numerous family in the strict set and had longer proteins, more exons and the expected FAR architecture. Its median protein length persisted upon expansion to the core provisional set, while fewer of the additional models met the dual-domain rule. Uniform architecture in the strict set therefore partly reflects ascertainment through the architecture and completeness gates. The single-exon median persisted in SDR368C, although the small cohort leaves the history of introns in this family unresolved. Given differences in structure and sensitivity to alternative models, the individual family trees are most informative when a branch is linked back to its specific input protein and the corresponding neighborhood.

Chinese Spring carried the most strict loci, consistent with the contribution of multiple subgenomes. The strict coding-locus normalization nevertheless favored the diploid Lo7 and Morex references. The rank change under relaxed eligibility, the larger increase for Zavitan and the provisional SDR368C counts all indicate an appreciable contribution of selection and gene-model recovery. Assembly continuity and annotation design may influence both counts and denominators. Single-assembly contrasts cannot resolve the contributions of these factors from population-level presence, absence or copy-number variation. Independent annotation of specific overlooked loci illustrates why unverified projection failures should remain unresolved.

### Local grouping, homoeologous representation and coding constraint

The participation of nearly half the strict SDR114C loci in candidate duplication relationships is consistent with local duplication contributing to the present distribution of this family. Related edges can accumulate through multiple comparisons in a single expanded neighborhood. The A/B/D co-occurrences and reciprocal detections are compatible with persistence of corresponding loci through polyploidization, while the ancestral copy number and many projected slots remain uncertain.

Qualified rates give complementary evidence of average coding constraint. Orthogroup summaries reduce the impact of heavily sampled groups, while heterogeneous material contrasts and small group counts limit family rankings. Local duplicate comparisons and priority homology comparisons differ in ascertainment and divergence range. Their descriptive rates could reflect sequence constraint, differential retention of alignment segments or gene conversion. The high identity of many excluded pairs shows that formal estimation underrepresents shallow comparisons. Individual dS values do not date duplications, and these pairwise ratios do not test for adaptive changes at individual sites or on specific branches. Recovered search competitors and isoform-sensitive splits motivate judging specific relationships jointly from topology and collinearity.

### Evidence for coexistence of the SDR117E configurations

Same-chromosome splits retained high support across model and alignment scenarios and agreed with local order in several independent reference assemblies. The simplest interpretation is that the 4A and 7A configurations coexisted by the AABB stage. A chromosome-group-7 neighborhood on 4A is compatible with published evidence of complex 4A evolution, including the 4AL–7BS rearrangement [6]. Segmental duplication with subsequent movement, retention during a complex rearrangement, and earlier coexistence with differential retention or detection are all compatible with the present observations. Assembly orientation and anchor competition affect apparent boundaries. Discriminating these scenarios requires more evidence linking the junction to a donor and reciprocal neighborhood. The two within-reference rate estimates can share evolutionary history, and the low between-reference dS and Td isoform sensitivity prevent precise dating.

### Tissue context and limits of functional inference

Family differences in observed peak organ and expression breadth are compatible with different developmental contexts. Shared triad peaks and condition-dependent copy contributions mirror the broader observation that wheat's subgenomes can contribute differently across tissues [5]. Peak differences between the 4A and 7A loci could reflect developmental regulation, cell-type composition, atlas sampling or quantification of highly similar sequences. The atlas lacks the replicate-level inference used to test expression shifts, and Kronos endosperm involved a different cultivar, tissue compartment and transcript-level quantification. Its zeros characterize those measured entries and samples.

The exact TaFAR4 sequence link anchors one SDR117E assignment in published heterologous activity. Spike expression of the encoding locus offers a tissue hypothesis, while neither the abundance summaries nor the heterologous assays establish the endogenous product distribution, active isoform or contribution to wax production in Chinese Spring. The near matches for TaFAR2 and TaFAR3 leave exact construct-to-locus links unresolved. The 4A and 7A candidates lack locus-matched biochemical evidence.

Upstream hits depend on window length, local composition, the annotation-derived 5′ boundary and similarity among TF profiles. The uniform null and absence of a matched genomic background constrain interpretation to candidate sequence matches. No binding or regulatory relationship can be assigned from these positions alone. GO and KEGG results measure over-representation among eligible annotated genes. The strong FAR and wax terms can reflect sequence and domain evidence also used to define the families, limiting their independence as functional evidence.

## Conclusions

Four SDR families across seven Triticeae references differed in abundance, gene structure and participation in local duplication candidates. Homoeologous representation and qualified coding divergence support contributions from retained related copies evolving under average coding constraint, with measurable cohort and isoform dependence. Local tree and genomic evidence support coexistence of the SDR117E 4A and 7A configurations by the AABB stage. Developmental expression and annotation provide complementary context, with exact correspondence to a published experimental construct for one SDR117E protein.

## Data Availability

Assembly accessions and annotation versions are in Table 1. Provider paths and integrity records are archived in [genome_manifest.tsv](../../../../../database/metadata/genome_manifest.tsv). Public expression projects include PRJEB5314 and GSE216253, and FAR sequence accessions are in Table S9. Derived data and availability at the baseline revision are listed in the [supplementary index](../supplement/README.md) and [input manifest](../../input_manifest.tsv). Large official archives and selected intermediates are available through the providers or described in the upstream retrieval receipts. The analysis baseline is b47783203f023b82e1a64482fa4135d3b8f42e04.

## Code Availability

Archived stage code, configurations and commands are in the [WheatFamily-Agent repository](https://github.com/songsofdawn/wheatfamily-agent) and indexed per analysis in the [supplementary index](../supplement/README.md). The Python standard-library integration checks and their invocation are described in [run_manifest.json](../../run_manifest.json).

## References

1. Kallberg Y et al. (2002). Short-chain dehydrogenases/reductases (SDRs). *Eur J Biochem* 269:4409-4417. [DOI](https://doi.org/10.1046/j.1432-1033.2002.03130.x)
2. Persson B et al. (2009). The SDR (short-chain dehydrogenase/reductase and related enzymes) nomenclature initiative. *Chem Biol Interact* 178:94-98. [DOI](https://doi.org/10.1016/j.cbi.2008.10.040)
3. International Wheat Genome Sequencing Consortium (2018). Shifting the limits in wheat research and breeding using a fully annotated reference genome. *Science* 361:eaar7191. [DOI](https://doi.org/10.1126/science.aar7191)
4. Zhu T et al. (2021). Optical maps refine the bread wheat Triticum aestivum cv. Chinese Spring genome assembly. *Plant J* 107:303-314. [DOI](https://doi.org/10.1111/tpj.15289)
5. Ramírez-González RH et al. (2018). The transcriptional landscape of polyploid wheat. *Science* 361:eaar6089. [DOI](https://doi.org/10.1126/science.aar6089)
6. Dvorak J et al. (2018). Reassessment of the evolution of wheat chromosomes 4A, 5A, and 7B. *Theor Appl Genet* 131:2451-2462. [DOI](https://doi.org/10.1007/s00122-018-3165-8)
7. Mazzucotelli E et al. (2026). Durum Wheat cv. Svevo Reference Genome Rel.2.0: A Comprehensive Tool for Wheat Genomics. *Plant Biotechnol J* 24:5460-5479. [DOI](https://doi.org/10.1111/pbi.70673)
8. Wang M et al. (2016). Three TaFAR genes function in the biosynthesis of primary alcohols and the response to abiotic stresses in Triticum aestivum. *Sci Rep* 6:25008. [DOI](https://doi.org/10.1038/srep25008)
9. Katoh K and Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol* 30:772-780. [DOI](https://doi.org/10.1093/molbev/mst010)
10. Minh BQ et al. (2020). IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era. *Mol Biol Evol* 37:1530-1534. [DOI](https://doi.org/10.1093/molbev/msaa015)
11. Kalyaanamoorthy S et al. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587-589. [DOI](https://doi.org/10.1038/nmeth.4285)
12. Buchfink B et al. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nat Methods* 18:366-368. [DOI](https://doi.org/10.1038/s41592-021-01101-x)
13. Yang Z (2007). PAML 4: phylogenetic analysis by maximum likelihood. *Mol Biol Evol* 24:1586-1591. [DOI](https://doi.org/10.1093/molbev/msm088)
14. Benjamini Y and Hochberg Y (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 57:289-300. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
15. VanGessel C et al. (2022). Transcriptional signatures of wheat inflorescence development. *Sci Rep* 12:17224. [DOI](https://doi.org/10.1038/s41598-022-21571-z)
16. Chen J, Watson-Lazowski A et al. (2023). Gene expression profile of the developing endosperm in durum wheat provides insight into starch biosynthesis. *BMC Plant Biol* 23:363. [DOI](https://doi.org/10.1186/s12870-023-04369-7)
17. Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, Castro-Mondragon JA et al. (2024). JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. *Nucleic Acids Res* 52:D174-D182. [DOI](https://doi.org/10.1093/nar/gkad1059)
18. Ensembl Plants. Ensembl Plants release 63 BioMart archive. [Provider](https://jun2026-plants.ensembl.org/biomart/martview)
19. WheatOmics 2.0 and ENA. Chinese Spring developmental atlas PRJEB5314. [Provider](https://wheatomics.sdau.edu.cn/expression/)
20. KEGG. KEGG REST and organism-specific gene and pathway records. [Provider](https://www.kegg.jp/kegg/rest/)
21. European Nucleotide Archive. TaFAR construct records KJ675403.1, KT963076.1 and KT963077.1. [Provider](https://www.ebi.ac.uk/ena/browser/view/KT963077)

## Supplementary Materials Index

[Figures S1–S10 and Tables S1–S9](../supplement/README.md) include searchable data, field definitions and full test results. See also the [figure legends](../figure_legends_final.md), [panel index](../figure_index_final.tsv), [claim register](../../claim_traceability.tsv) and [layout manifest](../run_manifest.json).

### Supplementary figures

The supplemental PDF files are in figures/supplementary. Figure S2 spans four full-size tree sheets.

**Figure S1**  Cohort and abundance sensitivity.

**Figure S2**  Family tree–structure panels.

**Figure S3**  Isoform and structural sensitivity.

**Figure S4**  Isoform sensitivity of ML trees.

**Figure S5**  Rate-filter sensitivity.

**Figure S6**  Chromosome and local synteny context.

**Figure S7**  Complete Chinese Spring atlas profiles.

**Figure S8**  Relative atlas expression within strict triads.

**Figure S9**  Usable upstream windows and candidate TF motif composition.

**Figure S10**  Annotation coverage and over-representation.

### Supplementary tables

Use supplement/Tables_S1-S9.xlsx for selected columns and supplement/index.tsv for the complete files.

**Table S1.**  Reference resources, frozen locus classification and cohort sensitivity.

**Table S2.**  Structures, locations and phylogenies.

**Table S3.**  Versioned collinearity, candidate orthogroups and triads.

**Table S4.**  Copy slots, duplication edges and connected clusters.

**Table S5.**  Alignment and rate eligibility, estimates and sensitivities.

**Table S6.**  Focal loci, synteny, independent assembly and exon-model sensitivity.

**Table S7.**  Atlas design, expression profiles, triads and Kronos.

**Table S8.**  Upstream intervals and JASPAR scan.

**Table S9.**  Annotation eligibility, all tests and FAR mapping.


![Figure 1](../figures/main/Figure_1.png)

**Figure 1. Reference-level composition of four SDR families.** (A) Counts of frozen strict loci by family in the seven Ensembl Plants release 63 references (316 loci). (B) Strict abundance per 1,000 deduplicated coding loci within the same assembly and annotation. Both panels include unplaced loci. Table 1 supplies coding denominators. The comparison is descriptive, with one assembly per material. Bars follow legend order from bottom to top. Matched denominators appear below the heat map.

![Figure 2](../figures/main/Figure_2.png)

**Figure 2. Strict-cohort gene and protein architecture.** (A) Exon and intron counts. (B) CDS and protein lengths. Each locus supplies its E model (111, 142, 45 and 18 models in family order). Boxes summarize medians and quartiles. Whiskers extend to observations within 1.5 interquartile ranges. Points show all observations. (C) Archived Pfam GA domain architectures and fixed-motif matches in representative-length examples selected by median-lower protein length rank and locus-key tie breaking. Bars show domain spans, triangles mark cofactor-like matches and ticks mark YxxxK-like motifs. See Figure S2 for full unrooted family tree–structure composites using the actual tree models. Motif or domain matches are sequence evidence.

![Figure 3](../figures/main/Figure_3.png)

**Figure 3. Chromosomal location, homoeologous representation and candidate duplication.** (A) Positions of 306 chromosome-placed loci in the seven references (10 unplaced loci recorded separately). (B) Complete group-level subgenome patterns in Ta, Td and Tdic in the strict and provisional 04D sets, and reciprocal unique verified copy slots across seven assemblies (179 verified, 143 strict and 36 provisional-only). Searched units without a verified target do not enter the detection count. (C) 125 strict 04D candidate edges and 44 connected local clusters, with unique participating loci divided by strict loci within each family across all materials. Complete Ta groups require all three lineages. The 15 expression triads separately require all three pairwise edges. These are extant relationships and assembly representations. Ancestral copy counts and independent event totals remain unresolved.

![Figure 4](../figures/main/Figure_4.png)

**Figure 4. Coding divergence and the SDR117E 4A/7A configuration.** (A) CODEML estimates for 288 formal priority pairs in 19 groups and 56 strict duplication edges (54 local edges in 31 clusters and two segmental edges) under the fixed codon, coverage and dS filters. Points show pairs or within-unit medians. A cluster can contribute to both local classes. (B) Chinese Spring and Svevo v1 E-model exons from 5′ to 3′. (C) Same-chromosome SH-aLRT and UFBoot support (%) across seven scenarios, ordered flanking anchors and within-reference rates. The between-reference 4A and 7A comparisons do not meet the dS floor. Both configurations coexisted by the AABB stage. Direction, donor and origin remain unresolved.

![Figure 5](../figures/main/Figure_5.png)

**Figure 5. Chinese Spring atlas expression patterns.** (A) Percentage of loci reaching mean TPM ≥1 whose peak was observed in each organ, counting tied organs once per gene, and breadth across all 95 profiles, each with 15 PRJEB5314 conditions. Breadth boxes and points follow Figure 2. (B) Mean atlas TPM for the 4A and 7A candidates and the locus encoding the exact TaFAR4 peptide match. Error bars are the provider SD and scales differ. Gene-level profiles are descriptive.
