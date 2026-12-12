# Gene organization and model-dependent variation in four short-chain dehydrogenase/reductase families across seven Triticeae genomes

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

We used official Ensembl Plants release 63 assemblies, GFF3 annotations, coding sequences (CDS) and protein sets (Table 1) [18]. We identified a locus by reference material, assembly and original gene ID. The v0.3 screen used profile and sequence-similarity evidence across all official protein isoforms before integrating assignments at the locus level. The execution snapshot records family models, reference sets, sequence coverage criteria, PyHMMER 0.12.3 and BLASTP 2.17.0+ where used, and distinct provenance for the historical Chinese Spring screen. The strict subset required high-confidence identity, formal family support, an apparently intact protein and complete CDS, no disqualifying residue-integrity warning or unresolved family, isoform or non-SDR competition, and a compatible core domain or FAR architecture. The latter required both PF07993 and PF03015 at the archived Pfam gathering cutoffs with ≥50% model coverage each. Table S1 supplies locus evidence and the execution snapshot. The 316 frozen strict loci constituted the primary cohort, and the nested 393-locus core provisional set was used for inclusion sensitivity.

Five numbered families had at least one high-confidence SDR assignment with formal family support in each reference. SDR460A had 122 provisional loci but no strict locus. SDR114C, SDR117E, SDR119C and SDR368C constituted the four families with strict members across the pooled collection. The broader set retained all provisionally accepted loci from these four families. This selection does not sample the SDR superfamily at random.

Family support integrated family profile and sequence-similarity evidence with competing assignments. In family order, development comparisons for models B10, B12, B13 and B27 included 11, 2, 4 and 3 target clusters. B12 had too few for reliable calibration. The other three separated targets in development data. These comparisons do not establish equal sensitivity in Triticeae. We used the historical Chinese Spring search (03A), the Tdic, Aet and Hv batch (03B1), and the Td, Tu and Sc batch (03B2). Supplementary Table S1 and the accompanying family entry and calibration tables distinguish assignment from model completeness.

### Gene structure, chromosomes and phylogeny

Gene, transcript and protein identities were linked through official GFF3 ID and Parent fields and the sequence registry. We used the frozen evidence model (E) for structure summaries and tracked the official representative model (R) and historical tree model (T) separately. Exon and CDS segments were reconstructed strand-wise with GFF3 phase and checked against official CDS and peptide translations. Archived Pfam gathering-threshold calls and fixed sequence motifs were assessed in each model's own coordinates. Abundance used a denominator of 1,000 deduplicated same-release coding loci or one megabase of matching assembly sequence. A coding locus required a same-sequence, same-strand transcript with valid CDS phase fields and linked official CDS and protein IDs. Primary-chromosome densities used matched chromosome lengths and coding counts, with unplaced loci tabulated separately.

Archived unrooted maximum-likelihood (ML) trees included selected protein models and documented reference tips. Alignments used MAFFT v7.526 with `--auto --thread 1`. IQ-TREE 2.4.0 ModelFinder chose among LG, WAG, JTT, VT, Dayhoff and PMB with optional site-rate models by BIC [9–11]. Strict-tree models in family order were JTT+I+G4, JTT+R4, JTT+R2 and WAG+G4. Joint support required SH-aLRT ≥80 and ultrafast bootstrap ≥95, each from 1,000 replicates. Model sensitivity compared realigned controls with E replacement under fixed substitution models and seed 31523, using normalized unrooted Robinson–Foulds (RF) distance and split retention. The Td 7A paired mask retained shared residue-coordinate columns with ≥80% occupancy among unchanged tips and a residue in both alternative Td models. Tip-linked displays use the actual T model (Table S2).

### Collinearity, duplication and copy representation

The historical 04A screen queried longest official proteins at up to 12 coding loci flanking either side of a focal locus. Candidate flanking matches required ≥50% identity and ≥70% reciprocal coverage. We evaluated unique reciprocal flanking matches and required at least two ordered anchors on each side, allowing reverse order. Focal-family loci were excluded as anchors. Target proteins required ≥35% identity and ≥55% reciprocal coverage. Candidate orthology combined bilateral collinearity with the archived tree and evaluation of provisional competing copies. 04D replayed the 19,847 query–database combinations reaching the output cap using DIAMOND 2.2.9 with uncapped target output, retaining the original settings and unsaturated rows [12]. 04D was used for primary pair inference, while 04A supplied matched-filter sensitivity and historical slot projections.

We grouped multiple records by unordered assembly-qualified locus pair. Adjacent homologous loci were tandem candidates and rank separations of two to ten defined proximal candidates. Pairs assigned to the same lineage by physical chromosome in non-overlapping neighborhoods with bilateral collinearity were assigned the historical segmental candidate label. We retained this label for reproducibility and separated the two cross-chromosome pairs from local edges because chromosome history can confound lineage assignment. Local edges on a chromosome defined connected clusters. Participation refers to unique incident loci divided by strict loci in the relevant family and reference. Candidate-group representation tallied joint A/B/D (bread wheat) or A/B (durum and wild emmer) membership. A separate Ta triad registry required all three pairwise links. We reconciled projected slots by group, lineages, assembly and resolved locus or anchored interval. Verified detection required a unique target, reciprocal projection, 04D bilateral collinearity and compatible chromosome number and group membership. Archived TBLASTN evidence used an HSP E-value ceiling of 10⁻⁴, ordered same-strand chains and GFF3 intersection (Tables S3–S4).

We deduplicated targets across verified slots by reference and locus, compared changes in candidate status by unordered endpoint pair across the nested cohorts and matched triads to complete groups by exact equality of their Ta gene sets. We counted local edges per connected component to assess concentration.

### Coding-sequence divergence and the SDR117E focal comparison

Priority homology pairs had strict endpoints, bilateral collinearity, shared candidate-group membership and no unresolved closer competitor under the archived evidence rule. E sequences were checked by hash. After removal of verified terminal stops, proteins were aligned using MAFFT v7.526 (`--globalpair --maxiterate 1000 --thread 1`) and back-translated. Columns with a gap in either sequence were removed. Main criteria required ≥150 comparable codons and ≥80% coverage of each model, with a diagnostic floor of 100 codons and 70%. Pairwise CODEML in PAML v4.10.10 used runmode −2, F3×4 codon frequencies and free kappa and omega [13]. The best likelihood of three runs (starting kappa/omega 2.0/0.4, 1.2/0.1 and 5.0/1.5) was retained with start-point, convergence, boundary and precision checks. Formal rates required 0.01 ≤ dS < 2 and at least five synonymous changes averaged across shortest stop-free codon paths. Ratios were undefined for identical compared CDS or zero dS. We compared YN00 and Biopython 1.88 NG86 on the same alignments.

We summarized priority rates by within-orthogroup medians followed by family medians, with percentile intervals from 2,000 group resamples for families with ≥3 groups (seed 31523). Local rates used relation-specific cluster medians, and we reported the two unresolved comparisons individually. Sensitivity used 100/150/200 codons, 70/80/90% coverage, lower dS limits of 0.005/0.01/0.02 and upper limits of 1/2/3. The Td 7A comparison also used the shared 478-codon interval (Table S5).

We integrated local 4A and 7A tree splits and isoform sensitivity with 04E flank order, locus coordinates and independent Svevo Rel.2.0 alignments [7]. The local workflow examined ±20, ±50 and ±100 coding genes or ±1 and ±5 Mb, with reciprocal unique top-scoring anchors requiring ≥50% identity and ≥70% reciprocal coverage. An extended ±260-gene screen for chromosome-group switches was compared with separately aligned endpoints in Svevo Rel.2.0 (Table S6). All main durum denominators derive from Svevo v1.

For each candidate group we retained only eligible pairs and repeated the family summary omitting one contributing group at a time. We compared support for each full-tree bipartition using its actual leaf set. A quartet obtained by restricting the tree to the four Ta and Td loci was used only to describe their relative grouping. For the Zavitan interval we compared the published anchor IDs [6] to release 63 gene starts using 1-based coordinates.

### Developmental expression and upstream regions

We used gene-level mean TPM and provider SD from the paired WheatOmics 2.0 Chinese Spring developmental atlas (PRJEB5314) [19]. Related published work used developmental wheat profiles to investigate spike dominance [15]. Three stages each were sampled for root (Z10/Z13/Z39), stem (Z30/Z32/Z65), leaf (Z10/Z23/Z71), spike (Z32/Z39/Z65) and grain (Z71/Z75/Z85). Forward and reverse atlas queries and the January 2024 GrainGenes correspondence reconciled RefSeq v2.1 03G and RefSeq v1.1 02G identifiers. Official translations were compared for audit. Peak-organ summaries used complete profiles with maximum mean TPM ≥1, counting each tied organ once per gene. Breadth counted conditions with TPM ≥1. Five-organ Tau applied Σ(1 − xᵢ/max(x))/4 to the three-stage averages per organ in eligible profiles. For historical strict A/B/D triads, relative copy TPM was calculated if summed TPM was ≥1. Atlas analyses were descriptive. A separate Kronos endosperm comparison used exact Svevo v1 E-transcript entries in GSE216253 (Chen et al., Supplementary File 2), with three biological replicates at each of eight days-after-anthesis time points [16] (Table S7).

We extracted up to 2 kb or 1 kb upstream of the annotated E-transcript 5′ boundary in the official genome, clipping at sequence bounds and truncating at the nearest coding-gene overlap on either strand. We scanned both strands with 805 JASPAR CORE 2024 non-redundant plant profiles using Biopython 1.88, a pseudocount of 0.5 per nucleotide and a uniform independent-base background [17]. Positions with non-ACGT bases were excluded. Log-odds weights rounded to 0.01 bit yielded discrete upper-tail probabilities by convolution. Benjamini–Hochberg (BH) correction was applied across all finite positions in the seven references and both strands separately per matrix and window size [14]. Candidates required p ≤10⁻⁴ and q ≤0.05. Densities used kilobases of ACGT sequence.

### Functional annotations and published FAR references

We used exact gene-ID GO associations and evidence codes from Ensembl Plants release 63 BioMart [18]. Coding gene sets matched the official GFF3 sets. One-sided hypergeometric tests covered every background term, including terms with zero target hits, using coding genes with eligible annotations in the relevant domain. BH correction was applied separately by reference, cohort and domain. Cohorts comprised the all-strict group per material and the four Chinese Spring families separately. KEGG links used assembly-matched reciprocal unique NCBI GeneID cross-references [20]. Pathway tests used uniquely linked coding genes with an eligible pathway annotation, with one-sided hypergeometric tests and BH adjustment by reference and cohort. KO and pathway associations were tracked separately (Tables S8–S9).

We translated archived ENA CDS features for the published TaFAR2, TaFAR3 and TaFAR4 constructs (AIZ97193.1, AMR68893.1 and AMR68894.1), checked full peptide identity against the official Chinese Spring proteome and screened for near matches with BLASTP 2.17.0+ (SEG, one HSP per target, E ≤10⁻¹⁰, cap of 50) [8,21]. Near-best hits required ≥95% of the best bit score and ≥90% coverage of both proteins. We used the original experimental assay context for each tested sequence.

We repeated atlas summaries after excluding provider model conflicts. For each upstream window size we also counted distinct combinations of locus, genomic start and end across retained models and strands. For GO we partitioned each effective target set by family, counting each gene once within a domain. To compare inventories we sought the earlier wheat FAR list [23] by DOI, author, preprint and supplementary records through 12 December 2026. We required traceable sequence or cross-version identifiers for individual assignments.

## Results

### Protein architecture persisted where abundance rankings changed

SDR117E was the largest strict family in each reference, but the ranking of references depended on the denominator and inclusion rule. The screen identified 5,291 candidates and accepted 2,547 provisional SDR loci. The four comparison families accounted for 393 provisional loci, including 316 strict loci (Table 1). Chinese Spring had the most strict loci, whereas Lo7 had the highest strict abundance per 1,000 coding loci. Including provisional models moved Morex to first place (Figures 1 and S1).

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

**Table 2. Coding rates among formal priority pairs.** Rates are medians across contributing orthogroup medians. Percentile intervals describe variation across 2,000 resamples of observed groups. They do not test differences between families.

| Family | Qualified / priority pairs | Groups | dN | dS | dN/dS | Group bootstrap 95% interval for dN/dS |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| SDR114C | 87/107 | 6 | 0.0253 | 0.1840 | 0.1288 | 0.0586–0.2058 |
| SDR117E | 114/171 | 8 | 0.0201 | 0.1695 | 0.1229 | 0.0733–0.1909 |
| SDR119C | 63/89 | 3 | 0.0233 | 0.2374 | 0.1014 | 0.0872–0.1476 |
| SDR368C | 24/27 | 2 | 0.0127 | 0.1950 | 0.0677 | Not estimated |

Leaving out one group at a time gave median ranges of 0.1097–0.1479, 0.1204–0.1254, 0.0943–0.1245 and 0.0632–0.0722. The final range reflects just two individual groups. The priority set contained 12 pairs with identical compared coding segments and 38 estimates with positive dS below 0.01. Historical protein identity was higher among estimated pairs excluded by formal filters than among qualified pairs (median 99.3% versus 95.2%). CODEML and YN00 ratios agreed within a factor of two in all 288 comparable qualified priority pairs. Pair-level rank correlations were 0.983 for dN/dS and 0.984 for dS. The sensitivity grid yielded 277–330 qualified priority pairs.

Among 125 historically classified edges, 117 yielded estimates, 112 passed the main alignment criteria and 56 qualified. High dS was flagged on 58 edges, alone on 52, with alignment failure on five and with a convergence or starting-value conflict on one. Of the 56 qualified edges, 54 were local, distributed across 31 of 44 clusters. The 18 tandem and 36 proximal edges occupied 16 and 23 clusters, with eight shared. Medians across relation-specific cluster medians were 0.2458 and 0.2657 for dN/dS. The two remaining comparisons were the unresolved 4A and 7A pairs (Figure S5, Table S5).

### SDR117E occupies two positions in tetraploid and hexaploid wheat

Chromosomes 4A and 7A carry corresponding SDR117E loci in Chinese Spring and Svevo. In the full strict tree the 4A side contains Ta and Td (L014 and L055, SH-aLRT/UFBoot 99.6/100). The 7A side contains Ta, Td, Tu and Tdic (L026, L064, L091 and L080, 99.8/100). Across seven scenarios SH-aLRT ranged from 99.5 to 100 for 4A and 98.2 to 99.9 for 7A, with UFBoot 100 throughout (Figure 4A, Figures S2B and S4). Restricting the tree to Ta and Td recovers same-chromosome grouping, but the complete tree gives no exclusive Ta–Td sister pair on 7A. The larger side containing both 4A leaves and the Ta and Aet 7D leaves fell below the joint threshold (73.8/93).

Zavitan has a strict 7A counterpart, TRIDC7AG010200, and a provisional 4A model, TRIDC4AG058480, whose completeness remains unconfirmed. Within ±50 coding genes the left/right counts of ordered anchors between the two neighborhoods were 20/18 in Ta, 12/12 in Td and 12/10 in Tdic. With a fixed ±1 Mb window they were 2/2, 3/3 and 0/4. Both Svevo v1 genomic spans aligned at full identity and coverage to Svevo Rel.2.0, overlapping TrturSVE4A02G01089160 and TrturSVE7A02G01874580, respectively. The corresponding neighborhoods retained 34 and 22 anchors against v1. This comparison tests assembly dependence within one cultivar (Figure 4B–C, Table S6).

The Zavitan comparison with rye recovered the same flanking genes that Dvorak et al. [6] reported for the 4AL–7BS boundary. The published positions of TRIDC4AG056470 and TRIDC4AG056510 were 640,594,166 and 640,877,889 bp. The first gene starts 90 bp earlier in release 63, at 640,594,076 bp. The second start is unchanged. The gap between the two anchor genes is 281,526 bp. The focal 4A gene starts at 650,758,562 bp, 9,880,673 bp beyond the right anchor start (Figure 4D).

On the separate Svevo Rel.2.0 coordinate system, both endpoints mapped individually for 11 of 14 comparisons. Nine comparisons reused just three nearby endpoint positions at 655,906,287, 655,906,311 and 655,906,459 bp. The focal 4A alignment lies near 668.749 Mb. The projected endpoints do not resolve a continuous junction (Figure S6).

Within Ta and Td the 4A versus 7A dN/dS ratios were 0.194 and 0.164, respectively. Both comparisons passed the rate criteria, irrespective of their unresolved ancestry. Across Ta and Td the compared 4A coding segments were identical, leaving dN/dS undefined. The historical Td 7A pairing and tree used TRITD7Av1G026230.1, whereas structure and primary rates used .8. The corresponding cross-reference dS estimates were 0.00507 and 0.00895. Within 478 shared codons, the two Td models differed only at codon 32 (GTG in .1 and GTC in .8). Their respective ratios were 0.372 and 0.208, with dS below the eligibility floor in both comparisons.

### Family peaks differed across the Chinese Spring developmental atlas

All 95 strict Chinese Spring loci mapped to the atlas and had 15 condition means (1,425 values, including 409 zeros). Eighty-five loci reached 1 TPM in at least one condition. The SDR368C locus TraesCS5B03G0021200 had zero TPM throughout. Among threshold-eligible genes, the most common peak organs in SDR114C, SDR117E and SDR119C were root (11/30), spike (21/37) and grain (12/15), respectively. Median breadth across complete profiles was nine, two, two and seven conditions by family. Median five-organ Tau among eligible genes was 0.689, 0.938 and 0.998 in the first three families (Figure 5, Figure S7, Table S7).

Although all 95 loci had reciprocal official identifiers and an older translation matching the E protein, six retained provider flags. Three involved strand discrepancies and three involved names for unplaced sequences. Excluding these loci changed median SDR117E breadth from two to three conditions, while spike remained the most frequent peak organ (18/32 eligible loci). Gene correspondence alone cannot resolve isoform-specific abundance.

Eight of 15 triads shared a peak organ across all three genes, including six of the ten whose genes matched complete strict groups. Of 225 triad–condition totals, 117 reached 1 TPM (Figure S8). The 4A candidate peaked in stem at Z30 (2.543 TPM) and the 7A candidate in leaf at Z10 (2.108 TPM). In a separate cultivar, Kronos, the two matching Svevo v1 transcript entries had zero reported TPM in all 24 endosperm samples. We could not assess expression in native Svevo or replicate the sample-level analysis for PRJNA780107.

The two window sizes yielded usable upstream sequence at 311 of 316 loci. Neighboring coding genes occupied the other five windows. The 2 kb scan returned 8,247 model, strand and position hits in 301 loci, representing 6,044 distinct intervals. The 1 kb scan returned 4,489 hits in 288 loci and 3,445 intervals. At Ta 4A and 7A, 36 and 25 hits in the longer windows collapsed to 28 and 22 intervals (Figure S9, Table S8).

### SDR117E accounted for the strongest functional annotation signals

Of the 316 strict loci, 283 had GO annotations (Table S9). For Chinese Spring the effective study and background sizes differed by domain. Biological process (BP) included 39 and 56,664 genes, molecular function (MF) 95 and 69,910, and cellular component (CC) 21 and 49,754. SDR117E contributed all 39 BP genes, 39 MF genes and no CC genes. All 39 targets carrying the alcohol-forming very-long-chain fatty acyl-CoA reductase term GO:0080019 belonged to SDR117E (39/95 versus 45/69,910, adjusted q = 1.31 × 10⁻¹⁰⁶). Electronic and phylogenetically inferred evidence codes (IEA and IBA) refer to the same 39 genes. The combined BP signal therefore represents just one family. Wild emmer lacked eligible targets in BP and CC. We evaluated 38,977 GO terms across 26 test families.

The 655 eligible KEGG pathway tests used assembly-matched Ta and Hv backgrounds. Ta had 62 KO-linked and 51 pathway-linked strict loci. Of the latter, 27/51 were linked to cutin, suberine and wax biosynthesis versus 131/13,087 in the eligible background (taes00073, BH q = 1.85 × 10⁻³⁹). Morex had 33 KO-linked and 29 pathway-linked strict loci, with 18/29 versus 46/4,828 linked to the analogous pathway (hvg00073, BH q = 4.87 × 10⁻²⁹). The other five references lacked eligible assembly-matched KEGG links (Figure S10, Table S9).

Only TaFAR4 among the three published constructs had an exact match in the Chinese Spring proteome. The 507-residue TaFAR4 construct (AMR68894.1) matched TraesCS5A03G1240000.1.CDS along its entire sequence. In the published INVSur4# yeast assay the construct yielded C22:0–C26:0 primary alcohols, with C24:0 representing 83.2%. Heterologous plant assays also supported primary-alcohol production [8]. The matched Chinese Spring gene peaked at 10.931 TPM in spike Z39, with 5.254 TPM in stem Z65 and 4.790 TPM in spike Z65 (Figure 5). TaFAR2 and TaFAR3 full-coverage best matches had 99.595% and 99.598% identity, respectively, with three and two near-best loci. Neither yielded an exact match in the official proteome (Table S9).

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
21. European Nucleotide Archive. Published wheat FAR coding sequences. [KJ675403.1](https://www.ebi.ac.uk/ena/browser/view/KJ675403.1), [KT963076.1](https://www.ebi.ac.uk/ena/browser/view/KT963076.1), [KT963077.1](https://www.ebi.ac.uk/ena/browser/view/KT963077.1).
22. Moummou H et al. (2012). The Plant Short-Chain Dehydrogenase (SDR) superfamily: genome-wide inventory and diversification patterns. *BMC Plant Biology*. [DOI](https://doi.org/10.1186/1471-2229-12-219)
23. Shi S et al. (2018). Genome-wide identification and expression analysis of the FAR gene family in hexaploid wheat (Triticum aestivum L.). *bioRxiv preprint*. [DOI](https://doi.org/10.1101/424739)
24. Wang M et al. (2017). Five Fatty Acyl-Coenzyme A Reductases Are Involved in the Biosynthesis of Primary Alcohols in Aegilops tauschii Leaves. *Frontiers in Plant Science*. [DOI](https://doi.org/10.3389/fpls.2017.01012)
25. Wang Y et al. (2015). Molecular Characterization of TaFAR1 Involved in Primary Alcohol Biosynthesis of Cuticular Wax in Hexaploid Wheat. *Plant and Cell Physiology*. [DOI](https://doi.org/10.1093/pcp/pcv112)
26. Chai G et al. (2018). Three endoplasmic reticulum-associated fatty acyl-coenzyme a reductases were involved in the production of primary alcohols in hexaploid wheat (Triticum aestivum L.). *BMC Plant Biology*. [DOI](https://doi.org/10.1186/s12870-018-1256-y)
27. Liu Y et al. (2025). TaFAR5–TaFAR3 module regulates cuticular wax biosynthesis and drought tolerance in wheat. *New Phytologist*. [DOI](https://doi.org/10.1111/nph.70512)
28. Niu F et al. (2025). TaFAR9 and TaFAR10 synergistically regulate fertility conversion of photo-thermo-sensitive genic male sterility lines in wheat by modulating ROS homeostasis. *International Journal of Biological Macromolecules*. [DOI](https://doi.org/10.1016/j.ijbiomac.2024.138269)
29. Berkman P et al. (2012). Sequencing wheat chromosome arm 7BS delimits the 7BS/4AL translocation and reveals homoeologous gene conservation. *Theoretical and Applied Genetics*. [DOI](https://doi.org/10.1007/s00122-011-1717-2)
30. Yan X et al. (2025). Ancestral genome reconstruction and the evolution of chromosomal rearrangements in Triticeae. *Journal of Genetics and Genomics*. [DOI](https://doi.org/10.1016/j.jgg.2024.12.017)
31. Liu S et al. (2025). A telomere-to-telomere genome assembly coupled with multi-omic data provides insights into the evolution of hexaploid bread wheat. *Nature Genetics*. [DOI](https://doi.org/10.1038/s41588-025-02137-x)
32. Ma J et al. (2013). Sequence-Based Analysis of Translocations and Inversions in Bread Wheat (Triticum aestivum L.). *PLoS ONE*. [DOI](https://doi.org/10.1371/journal.pone.0079329)

## Supplementary Materials Index

[Supplementary files](../supplement/README.md) include nine archived data bundles, a workbook, full field definitions, revised crosswalks and a combined figure PDF. Figure S2 spans four sheets. The complete [legends](../figure_legends_final.md) give display rules.

### Supplementary figures

Figure S1. Cohort and abundance sensitivity.

Figure S2. Family tree–structure panels.

Figure S3. Isoform and structural sensitivity.

Figure S4. Isoform sensitivity of ML trees.

Figure S5. Rate-filter sensitivity.

Figure S6. Chromosome and local synteny context.

Figure S7. Complete Chinese Spring atlas profiles.

Figure S8. Relative atlas expression within strict triads.

Figure S9. Usable upstream windows and candidate TF motif composition.

Figure S10. Annotation coverage and over-representation.

### Supplementary tables

Table S1. Reference resources, frozen locus classification and cohort sensitivity.

Table S2. Structures, locations and phylogenies.

Table S3. Versioned collinearity, candidate orthogroups and triads.

Table S4. Copy slots, historical candidate edges and connected clusters.

Table S5. Alignment and rate eligibility, estimates and sensitivities.

Table S6. Focal loci, synteny, independent assembly and exon-model sensitivity.

Table S7. Atlas design, expression profiles, triads and Kronos.

Table S8. Upstream intervals and JASPAR scan.

Table S9. Annotation eligibility, all tests and FAR mapping.

![Figure 1](../figures/main/Figure_1.png)

**Figure 1. Reference-level composition of four SDR families.** (A) Counts of frozen strict loci by family in the seven Ensembl Plants release 63 references (316 loci). (B) Strict abundance per 1,000 deduplicated coding loci within the same assembly and annotation. Both panels include unplaced loci. Table 1 supplies coding denominators. The comparison is descriptive, with one assembly per material. Bars follow legend order from bottom to top. Matched denominators appear below the heat map. Strict and core counts by material appear together in Figure S1.

![Figure 2](../figures/main/Figure_2.png)

**Figure 2. Strict-cohort gene and protein architecture.** (A) Exon and intron counts. (B) CDS and protein lengths. Each locus supplies its E model (111, 142, 45 and 18 models in family order). Boxes summarize medians and quartiles. Whiskers extend to observations within 1.5 interquartile ranges. Points show all observations. (C) Archived Pfam GA domain architectures and fixed-motif matches in representative-length examples selected by median-lower protein length rank and locus-key tie breaking. Bars show domain spans, triangles mark cofactor-like matches and ticks mark YxxxK-like motifs. See Figure S2 for full unrooted family tree–structure composites using the actual tree models. Motif or domain matches are sequence evidence. E denotes the evidence model and T the historical tree input.

![Figure 3](../figures/main/Figure_3.png)

**Figure 3. Chromosome distribution and local relationships.** (A) Positions of 306 strict loci. The other ten were unplaced. (B) Complete subgenome sets and verified reciprocal detections. The 179 slots represent 176 distinct loci (143 strict slots at 143 loci and 36 provisional-only slots at 33 loci). Ten strict Ta sets also occur among the 15 expression triads. (C) The 125 historically classified edges involve 121 loci. The 123 local edges connect 117 loci in 44 clusters. Two other pairs have unresolved ancestry. Edges and clusters cannot be equated to evolutionary events.

![Figure 4](../figures/main/Figure_4.png)

**Figure 4. SDR117E on wheat chromosomes 4A and 7A.** (A) Full-tree leaf sets, SH-aLRT ranges and UFBoot support across seven scenarios. Row numbers refer to Figure S2B. The 7A side contains four leaves. (B) Exons of evidence models. The Td 7A tree uses .1 and the primary rate comparison uses .8. (C) Genomic counterparts and ordered flanks. Svevo versions represent one cultivar. (D) Published 4AL–7BS bounds [6] located by anchor starts in Zavitan release 63. These observations are consistent with coexistence in the tetraploid lineage. They leave the origin of the two copies unresolved.

![Figure 5](../figures/main/Figure_5.png)

**Figure 5. Chinese Spring atlas expression patterns.** (A) Percentage of loci reaching mean TPM ≥1 whose peak was observed in each organ, counting tied organs once per gene, and breadth across all 95 profiles, each with 15 PRJEB5314 conditions. Breadth boxes and points follow Figure 2. (B) Mean atlas TPM for the 4A and 7A candidates and the locus encoding the exact TaFAR4 peptide match. Error bars are the provider SD and scales differ. Gene-level profiles are descriptive. The peak denominators in family order are 30, 37, 15 and 3. Z denotes Zadoks growth stage.
