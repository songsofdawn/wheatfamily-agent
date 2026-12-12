# Supplementary materials draft

Tables S1–S9 are linked bundles of source tables. Use the official assembly-qualified locus key and the original stage identifiers when joining related tables. For paths within `sources.tsv`, an @ prefix resolves to `projects/SDR/`.

## Table notes and linked source files

### Table S1. Reference resources, frozen locus classification and cohort sensitivity

Distinguish the full candidate screen, provisional SDR catalogue, four-family core provisional cohort and strict cohort.

- [database/metadata/genome_catalog.json](../../../../database/metadata/genome_catalog.json)
- [database/metadata/genome_manifest.tsv](../../../../database/metadata/genome_manifest.tsv)
- [database/metadata/cross_file_consistency.tsv](../../../../database/metadata/cross_file_consistency.tsv)
- [projects/SDR/phase02c/reports/SDR_Identification_Protocol_v0.3.md](../../../../projects/SDR/phase02c/reports/SDR_Identification_Protocol_v0.3.md)
- [projects/SDR/phase03b2/config/v03_execution_snapshot.yaml](../../../../projects/SDR/phase03b2/config/v03_execution_snapshot.yaml)
- [projects/SDR/phase03b2/integration/Triticeae_SDR_gene_catalog.tsv](../../../../projects/SDR/phase03b2/integration/Triticeae_SDR_gene_catalog.tsv)
- [projects/SDR/phase03b2/datasets/strict_comparison_set.tsv](../../../../projects/SDR/phase03b2/datasets/strict_comparison_set.tsv)
- [projects/SDR/phase03b2/datasets/provisional_accepted_set.tsv](../../../../projects/SDR/phase03b2/datasets/provisional_accepted_set.tsv)
- [projects/SDR/phase05b/sensitivity/cohort_membership.tsv](../../../../projects/SDR/phase05b/sensitivity/cohort_membership.tsv)
- [projects/SDR/phase05b/sensitivity/cohort_comparison.tsv](../../../../projects/SDR/phase05b/sensitivity/cohort_comparison.tsv)
- [projects/SDR/phase05b/sensitivity/strict_exclusion_reasons.tsv](../../../../projects/SDR/phase05b/sensitivity/strict_exclusion_reasons.tsv)

### Table S2. Structures, locations and phylogenies

E, R and T are separate model roles. Counts and lengths use the denominator on each row. Supplemental tree records use the archived input tips.

- [projects/SDR/phase05b/expansion/species_family_summary.tsv](../../../../projects/SDR/phase05b/expansion/species_family_summary.tsv)
- [projects/SDR/phase05b/expansion/family_distribution.tsv](../../../../projects/SDR/phase05b/expansion/family_distribution.tsv)
- [projects/SDR/phase05b/expansion/chromosome_denominators.tsv](../../../../projects/SDR/phase05b/expansion/chromosome_denominators.tsv)
- [projects/SDR/phase05b/expansion/locus_features.tsv](../../../../projects/SDR/phase05b/expansion/locus_features.tsv)
- [projects/SDR/phase05b/expansion/isoform_features.tsv](../../../../projects/SDR/phase05b/expansion/isoform_features.tsv)
- [projects/SDR/phase05b/expansion/trait_statistics.tsv](../../../../projects/SDR/phase05b/expansion/trait_statistics.tsv)
- [projects/SDR/phase05b/expansion/domain_hits.tsv](../../../../projects/SDR/phase05b/expansion/domain_hits.tsv)
- [projects/SDR/phase05b/expansion/motif_occurrences.tsv](../../../../projects/SDR/phase05b/expansion/motif_occurrences.tsv)
- [projects/SDR/phase05b/expansion/tree_tip_reconciliation.tsv](../../../../projects/SDR/phase05b/expansion/tree_tip_reconciliation.tsv)
- [projects/SDR/phase05b/sensitivity/claim_robustness.tsv](../../../../projects/SDR/phase05b/sensitivity/claim_robustness.tsv)
- [projects/SDR/phase05b/sensitivity/isoform_pair_sensitivity.tsv](../../../../projects/SDR/phase05b/sensitivity/isoform_pair_sensitivity.tsv)
- [projects/SDR/phase03c/scenario_summary.tsv](../../../../projects/SDR/phase03c/scenario_summary.tsv)
- [projects/SDR/phase03c/run_manifest.json](../../../../projects/SDR/phase03c/run_manifest.json)
- [projects/SDR/phase05b/tree_sensitivity/tree_scenario_manifest.tsv](../../../../projects/SDR/phase05b/tree_sensitivity/tree_scenario_manifest.tsv)
- [projects/SDR/phase05b/tree_sensitivity/tree_comparison.tsv](../../../../projects/SDR/phase05b/tree_sensitivity/tree_comparison.tsv)
- [projects/SDR/phase05b/tree_sensitivity/supported_split_comparison.tsv](../../../../projects/SDR/phase05b/tree_sensitivity/supported_split_comparison.tsv)

### Table S3. Versioned collinearity, candidate orthogroups and triads

04D is the primary pair version. Compare the 04A records under matched filters. Complete candidate groups and historical three-edge triads have different definitions.

- [projects/SDR/phase04/04A/pairwise_evolutionary_evidence.tsv](../../../../projects/SDR/phase04/04A/pairwise_evolutionary_evidence.tsv)
- [projects/SDR/phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv](../../../../projects/SDR/phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv)
- [projects/SDR/phase04d/01_methods/relationships_before_after.tsv](../../../../projects/SDR/phase04d/01_methods/relationships_before_after.tsv)
- [projects/SDR/phase04d/01_methods/diamond_saturated_queries.tsv](../../../../projects/SDR/phase04d/01_methods/diamond_saturated_queries.tsv)
- [projects/SDR/phase04d/01_methods/replayed/ABD_homeolog_groups.tsv](../../../../projects/SDR/phase04d/01_methods/replayed/ABD_homeolog_groups.tsv)
- [projects/SDR/phase05b/sensitivity/orthology_group_reconciliation.tsv](../../../../projects/SDR/phase05b/sensitivity/orthology_group_reconciliation.tsv)
- [projects/SDR/phase05b/sensitivity/orthogroup_structure_comparison.tsv](../../../../projects/SDR/phase05b/sensitivity/orthogroup_structure_comparison.tsv)
- [projects/SDR/phase05c/full_analysis/homoeolog_cooccurrence.tsv](../../../../projects/SDR/phase05c/full_analysis/homoeolog_cooccurrence.tsv)

### Table S4. Copy slots, duplication edges and connected clusters

Candidate duplication edges, clusters, assembly projections and verified reciprocal slots are different units. No ancestral-copy denominator was available.

- [projects/SDR/phase04/04A/copy_slot_audit.tsv](../../../../projects/SDR/phase04/04A/copy_slot_audit.tsv)
- [projects/SDR/phase05c/full_analysis/copy_slot_detection_audit.tsv](../../../../projects/SDR/phase05c/full_analysis/copy_slot_detection_audit.tsv)
- [projects/SDR/phase05c/full_analysis/copy_retention_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/copy_retention_summary.tsv)
- [projects/SDR/phase05c/full_analysis/duplication_pair_registry.tsv](../../../../projects/SDR/phase05c/full_analysis/duplication_pair_registry.tsv)
- [projects/SDR/phase05c/full_analysis/duplication_family_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/duplication_family_summary.tsv)
- [projects/SDR/phase05c/full_analysis/duplication_cluster_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/duplication_cluster_summary.tsv)

### Table S5. Alignment and rate eligibility, estimates and sensitivities

Rate qualification depends on sequence, codon alignment, synonymous information and estimator diagnostics. Group medians and pair-level records are retained.

- [projects/SDR/phase03b2/integration/sequences/sequence_id_mapping.tsv](../../../../projects/SDR/phase03b2/integration/sequences/sequence_id_mapping.tsv)
- [projects/SDR/phase05c/full_analysis/formal_pair_registry.tsv](../../../../projects/SDR/phase05c/full_analysis/formal_pair_registry.tsv)
- [projects/SDR/phase05c/full_analysis/formal_pair_eligibility.tsv](../../../../projects/SDR/phase05c/full_analysis/formal_pair_eligibility.tsv)
- [projects/SDR/phase05c/full_analysis/codon_alignment_qc.tsv](../../../../projects/SDR/phase05c/full_analysis/codon_alignment_qc.tsv)
- [projects/SDR/phase05c/full_analysis/pairwise_rates.tsv](../../../../projects/SDR/phase05c/full_analysis/pairwise_rates.tsv)
- [projects/SDR/phase05c/full_analysis/rate_coverage_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/rate_coverage_summary.tsv)
- [projects/SDR/phase05c/full_analysis/family_rate_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/family_rate_summary.tsv)
- [projects/SDR/phase05c/full_analysis/orthogroup_rate_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/orthogroup_rate_summary.tsv)
- [projects/SDR/phase05c/full_analysis/relationship_rate_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/relationship_rate_summary.tsv)
- [projects/SDR/phase05c/full_analysis/rate_method_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/rate_method_summary.tsv)
- [projects/SDR/phase05c/full_analysis/species_lineage_rate_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/species_lineage_rate_summary.tsv)
- [projects/SDR/phase05c/full_analysis/rate_filter_sensitivity.tsv](../../../../projects/SDR/phase05c/full_analysis/rate_filter_sensitivity.tsv)
- [projects/SDR/phase05c/full_analysis/version_sensitivity_summary.tsv](../../../../projects/SDR/phase05c/full_analysis/version_sensitivity_summary.tsv)
- [projects/SDR/phase05c/full_analysis/shallow_divergence_and_filtering.tsv](../../../../projects/SDR/phase05c/full_analysis/shallow_divergence_and_filtering.tsv)

### Table S6. Focal loci, synteny, independent assembly and exon-model sensitivity

Zavitan 4A and both Svevo Rel.2.0 correspondences are independent overlays. The G04/G05 annotation records support reference-model visibility. Short reads support a shared G04 GT–AG junction and local G07 signals, with full models unresolved and no direct G05 splice confirmation.

- [projects/SDR/phase04e/SDR117E_Locus_Coordinates.tsv](../../../../projects/SDR/phase04e/SDR117E_Locus_Coordinates.tsv)
- [projects/SDR/phase04e/SDR117E_Local_Synteny.tsv](../../../../projects/SDR/phase04e/SDR117E_Local_Synteny.tsv)
- [projects/SDR/phase04e/SDR117E_Independent_Assembly_Alignments.tsv](../../../../projects/SDR/phase04e/SDR117E_Independent_Assembly_Alignments.tsv)
- [projects/SDR/phase04e/SDR117E_Breakpoint_Evidence.tsv](../../../../projects/SDR/phase04e/SDR117E_Breakpoint_Evidence.tsv)
- [projects/SDR/phase04e/candidate_transcript_evidence.tsv](../../../../projects/SDR/phase04e/candidate_transcript_evidence.tsv)
- [projects/SDR/phase04e/splice_junction_evidence.tsv](../../../../projects/SDR/phase04e/splice_junction_evidence.tsv)
- [projects/SDR/phase05b/tree_sensitivity/focal_split_comparison.tsv](../../../../projects/SDR/phase05b/tree_sensitivity/focal_split_comparison.tsv)
- [projects/SDR/phase05c/full_analysis/focal_SDR117E_integrated_evidence.tsv](../../../../projects/SDR/phase05c/full_analysis/focal_SDR117E_integrated_evidence.tsv)
- [projects/SDR/phase05c/full_analysis/focal_Td7A_common_codon_audit.tsv](../../../../projects/SDR/phase05c/full_analysis/focal_Td7A_common_codon_audit.tsv)

### Table S7. Atlas design, expression profiles, triads and Kronos

Atlas TPM is a descriptive gene-level mean. Kronos values refer to two catalogued transcript entries in dissected endosperm. PRJNA780107 replication and native Svevo expression are BLOCKED.

- [projects/SDR/phase05d/final_analysis/public_input_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/public_input_audit.tsv)
- [projects/SDR/phase05d/final_analysis/sample_metadata.tsv](../../../../projects/SDR/phase05d/final_analysis/sample_metadata.tsv)
- [projects/SDR/phase05d/final_analysis/expression_id_mapping_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/expression_id_mapping_audit.tsv)
- [projects/SDR/phase05d/final_analysis/expression_matrix.tsv](../../../../projects/SDR/phase05d/final_analysis/expression_matrix.tsv)
- [projects/SDR/phase05d/final_analysis/gene_expression_summary.tsv](../../../../projects/SDR/phase05d/final_analysis/gene_expression_summary.tsv)
- [projects/SDR/phase05d/final_analysis/family_expression_summary.tsv](../../../../projects/SDR/phase05d/final_analysis/family_expression_summary.tsv)
- [projects/SDR/phase05d/final_analysis/tissue_expression_preference.tsv](../../../../projects/SDR/phase05d/final_analysis/tissue_expression_preference.tsv)
- [projects/SDR/phase05d/final_analysis/homoeolog_group_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/homoeolog_group_audit.tsv)
- [projects/SDR/phase05d/final_analysis/homoeolog_expression_comparison.tsv](../../../../projects/SDR/phase05d/final_analysis/homoeolog_expression_comparison.tsv)
- [projects/SDR/phase05d/final_analysis/focal_SDR117E_expression.tsv](../../../../projects/SDR/phase05d/final_analysis/focal_SDR117E_expression.tsv)
- [projects/SDR/phase05d/final_analysis/TaFAR4_expression.tsv](../../../../projects/SDR/phase05d/final_analysis/TaFAR4_expression.tsv)
- [projects/SDR/phase05d/final_analysis/kronos_focal_expression.tsv](../../../../projects/SDR/phase05d/final_analysis/kronos_focal_expression.tsv)
- [projects/SDR/phase05d/final_analysis/kronos_sample_metadata.tsv](../../../../projects/SDR/phase05d/final_analysis/kronos_sample_metadata.tsv)
- [projects/SDR/phase05d/expression/public_receipts/PRJEB5314_runs.tsv](../../../../projects/SDR/phase05d/expression/public_receipts/PRJEB5314_runs.tsv)
- [projects/SDR/phase05d/expression/public_receipts/PRJNA780107_runs.tsv](../../../../projects/SDR/phase05d/expression/public_receipts/PRJNA780107_runs.tsv)

### Table S8. Upstream intervals and JASPAR scan

Both nominal lengths are included. Count matches by window and profile family, respecting sequence eligibility, overlapping profiles and ACGT content.

- [projects/SDR/phase05d/final_analysis/motif_database_manifest.tsv](../../../../projects/SDR/phase05d/final_analysis/motif_database_manifest.tsv)
- [projects/SDR/phase05d/final_analysis/promoter_intervals.tsv](../../../../projects/SDR/phase05d/final_analysis/promoter_intervals.tsv)
- [projects/SDR/phase05d/final_analysis/promoter_qc.tsv](../../../../projects/SDR/phase05d/final_analysis/promoter_qc.tsv)
- [projects/SDR/phase05d/final_analysis/cis_element_summary.tsv](../../../../projects/SDR/phase05d/final_analysis/cis_element_summary.tsv)
- [projects/SDR/phase05d/final_analysis/cis_element_multiplicity.tsv](../../../../projects/SDR/phase05d/final_analysis/cis_element_multiplicity.tsv)
- [projects/SDR/phase05d/final_analysis/cis_element_gene_presence.tsv](../../../../projects/SDR/phase05d/final_analysis/cis_element_gene_presence.tsv)

### Table S9. Annotation eligibility, all tests and FAR mapping

The domain-specific GO and cohort-specific KEGG test families include eligible denominator records and all tests. Construct matches use the complete published peptide.

- [projects/SDR/phase05d/final_analysis/annotation_coverage_summary.tsv](../../../../projects/SDR/phase05d/final_analysis/annotation_coverage_summary.tsv)
- [projects/SDR/phase05d/final_analysis/GO_annotation.tsv](../../../../projects/SDR/phase05d/final_analysis/GO_annotation.tsv)
- [projects/SDR/phase05d/final_analysis/KO_annotation.tsv](../../../../projects/SDR/phase05d/final_analysis/KO_annotation.tsv)
- [projects/SDR/phase05d/final_analysis/kegg_assembly_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/kegg_assembly_audit.tsv)
- [projects/SDR/phase05d/final_analysis/enrichment_cohort_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/enrichment_cohort_audit.tsv)
- [projects/SDR/phase05d/final_analysis/enrichment_background_audit.tsv](../../../../projects/SDR/phase05d/final_analysis/enrichment_background_audit.tsv)
- [projects/SDR/phase05d/final_analysis/GO_enrichment_results.tsv](../../../../projects/SDR/phase05d/final_analysis/GO_enrichment_results.tsv)
- [projects/SDR/phase05d/final_analysis/KEGG_enrichment_results.tsv](../../../../projects/SDR/phase05d/final_analysis/KEGG_enrichment_results.tsv)
- [projects/SDR/phase05d/final_analysis/functional_reference_mapping.tsv](../../../../projects/SDR/phase05d/final_analysis/functional_reference_mapping.tsv)
- [projects/SDR/phase05d/final_analysis/functional_reference_similarity.tsv](../../../../projects/SDR/phase05d/final_analysis/functional_reference_similarity.tsv)
- [projects/SDR/phase05d/final_analysis/annotation_resource_receipts.tsv](../../../../projects/SDR/phase05d/final_analysis/annotation_resource_receipts.tsv)
- [projects/SDR/phase05d/expression/public_receipts/KJ675403.embl](../../../../projects/SDR/phase05d/expression/public_receipts/KJ675403.embl)
- [projects/SDR/phase05d/expression/public_receipts/KT963076.embl](../../../../projects/SDR/phase05d/expression/public_receipts/KT963076.embl)
- [projects/SDR/phase05d/expression/public_receipts/KT963077.embl](../../../../projects/SDR/phase05d/expression/public_receipts/KT963077.embl)

## Figures and analysis entry points

See the [panel and source index](../figure_index.tsv) and [legends](../figure_legends.md). Legacy 03C overviews and redundant 04A views remain linked as archival sources.

- [Frozen identification and inputs](../../../../projects/SDR/phase03b2/config/v03_execution_snapshot.yaml)
- [Tree execution receipts](../../../../projects/SDR/phase03c/run_manifest.json)
- [Historical collinearity rules](../../../../projects/SDR/phase04/04A/Report.md)
- [Uncapped search replay](../../../../projects/SDR/phase04d/01_methods/Report.md)
- [Independent assembly overlays](../../../../projects/SDR/phase04e/Handoff.md)
- [Gene structures and denominators](../../../../projects/SDR/phase05b/expansion/run_manifest.json)
- [Cohort sensitivity](../../../../projects/SDR/phase05b/sensitivity/run_manifest.json)
- [Tree model sensitivity](../../../../projects/SDR/phase05b/tree_sensitivity/run_manifest.json)
- [Coding-rate and duplication workflows](../../../../projects/SDR/phase05c/full_analysis/run_manifest.json)
- [Expression, upstream and annotation workflows](../../../../projects/SDR/phase05d/final_analysis/run_manifest.json)
