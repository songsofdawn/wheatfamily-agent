# Phase 05D figure legends

### Figure D1. Developmental expression across Chinese Spring organs

The heatmap shows log₂(mean TPM + 1) for 95 strict SDR loci and 15 organ–stage conditions in the paired Chinese Spring PRJEB5314 atlas. The two side strips indicate family and reference subgenome assignment. Loci are ordered by family, subgenome and official gene identifier. Zadoks growth-stage labels are grouped by organ. Source data are in `figure_data/expression_matrix_log2.tsv`.

### Figure D2. Organ of maximum expression and expression breadth

(A) Fraction of genes in each family whose highest atlas mean TPM was observed in each organ. The denominator is the number of complete profiles with at least one mean TPM ≥1. A gene contributes once to each organ containing a tied maximum. (B) Fraction of complete profiles with at least the indicated number of atlas conditions above or equal to mean TPM 1. The legend reports family denominators for each panel. Source data are in `figure_data/tissue_expression_preference.tsv` and `figure_data/gene_expression_summary.tsv`.

### Figure D3. Expression of the 4A and 7A SDR117E candidates and the TaFAR4 locus

(A) Mean atlas TPM for the 4A and 7A candidates in the 15 Chinese Spring conditions. (B) Mean atlas TPM for the gene encoding the exact match to the published TaFAR4 construct. Error bars show the standard deviation reported by WheatOmics. Panel scales differ. All three profiles are gene-level. Source data are in `figure_data/focal_SDR117E_expression.tsv` and `figure_data/TaFAR4_expression.tsv`.

### Figure D4. Upstream sequence availability and candidate TF motif composition

(A) Length distribution of the retained sequences from each nominal upstream window, with five unavailable loci represented at length zero when the sequence was fully removed by clipping. The plotted lengths include ambiguous bases where present. Boxes indicate the median and interquartile range and whiskers indicate the observed range. (B) Hit positions per kilobase of ACGT in the 2 kb target windows, grouped by JASPAR profile class and family. The six highest-count classes across the pooled strict loci and a remainder category are plotted. The legend gives the number of loci with usable sequence in each family. Hits met both the per-position tail probability and within-profile BH thresholds. Source data are in `figure_data/promoter_qc.tsv` and `figure_data/promoter_TF_classes.tsv`.

### Figure D5. GO coverage and functional over-representation in Chinese Spring SDRs

(A) Loci with a reported GO association divided by all strict loci in each species. (B) Selected significant GO terms for the 95 Chinese Spring loci, compared with whole-annotation, domain-specific coding backgrounds. (C) Significant KEGG pathways for the combined Chinese Spring cohort among the 51 strict loci and 13,087 coding genes with eligible pathway annotations. Horizontal bars show −log₁₀(BH FDR) and the dashed line marks FDR 0.05. Selection and full denominators are recorded in `figure_data/Ta_enrichment_display.tsv`. Coverage counts are in `figure_data/GO_species_coverage.tsv`. 

### Figure DS1. Within-gene expression profiles

Rows show Z scores of log₂(mean TPM + 1) within individual genes across 15 organ–stage conditions. Grey indicates an undefined score for the zero-variance profile. The scale is capped at ±3 for display. Source data are in `figure_data/expression_matrix_z.tsv`.

### Figure DS2. Candidate motif positions at the 4A and 7A upstream regions

Marks show retained JASPAR profile matches in 2 kb windows for Chinese Spring (first two rows) and Svevo (last two rows). Marks below the track represent matches on the strand of the evidence transcript. Marks above the track represent matches on the opposite strand. Colors indicate the most frequent TF classes in these windows and other classes are grey. Source data are in `figure_data/focal_motif_sites.tsv` and `figure_data/focal_promoter_intervals.tsv`.

### Figure DS3. Relative atlas TPM in historical strict homoeolog triads

Each row is one complete three-edge A/B/D group. Colored segments show the mean TPM of each copy divided by the sum of the three stage means. Empty columns have a triad sum below 1 TPM. Source data are in `figure_data/homoeolog_expression_comparison.tsv`.
