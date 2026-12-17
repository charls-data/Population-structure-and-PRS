# Script index

[Study overview](README.md)

The sections follow the analysis modules. Numbers within a module indicate the order of related steps.

## [00  Variant calling and recalibration](00_variant_calling/README.md)

- [config.sh](00_variant_calling/config.sh)
- [01_haplotypecaller.sh](00_variant_calling/01_haplotypecaller.sh)
- [02_joint_genotyping.sh](00_variant_calling/02_joint_genotyping.sh)
- [03_prepare_sitesonly.sh](00_variant_calling/03_prepare_sitesonly.sh)
- [04_variant_recalibrator.sh](00_variant_calling/04_variant_recalibrator.sh)
- [05_apply_vqsr.sh](00_variant_calling/05_apply_vqsr.sh)
- [06_prepare_analysis_vcf.sh](00_variant_calling/06_prepare_analysis_vcf.sh)

## [01  Genotype quality control](01_sequencing_and_qc/README.md)

### 01  Variant preparation

- [01_extract_snps_by_batch.sh](01_sequencing_and_qc/01_variant_preparation/01_extract_snps_by_batch.sh)
- [02_identify_indels_by_set_difference.sh](01_sequencing_and_qc/01_variant_preparation/02_identify_indels_by_set_difference.sh)
- [03_merge_genotype_batches_by_variant_type.sh](01_sequencing_and_qc/01_variant_preparation/03_merge_genotype_batches_by_variant_type.sh)

### 02  Common-variant QC

- [01_filter_maf_missingness_and_merge.sh](01_sequencing_and_qc/02_common_variant_qc/01_filter_maf_missingness_and_merge.sh)
- [02_exclude_flagged_and_low_call_rate_samples.sh](01_sequencing_and_qc/02_common_variant_qc/02_exclude_flagged_and_low_call_rate_samples.sh)
- [03_filter_heterozygosity_outliers.sh](01_sequencing_and_qc/02_common_variant_qc/03_filter_heterozygosity_outliers.sh)

### 03  Relatedness

- [01_prune_markers_and_estimate_ibd.sh](01_sequencing_and_qc/03_relatedness/01_prune_markers_and_estimate_ibd.sh)
- [02_select_related_samples_for_removal.sh](01_sequencing_and_qc/03_relatedness/02_select_related_samples_for_removal.sh)
- [03_remove_related_samples_and_filter_hwe.sh](01_sequencing_and_qc/03_relatedness/03_remove_related_samples_and_filter_hwe.sh)

## [02  Variant annotation](02_variant_annotation/README.md)

- [01_annotate_variants_with_snpeff.sh](02_variant_annotation/01_annotate_variants_with_snpeff.sh)
- [02_join_allele_frequencies_and_coding_consequences.sh](02_variant_annotation/02_join_allele_frequencies_and_coding_consequences.sh)
- [03_summarize_indel_length_by_frequency.py](02_variant_annotation/03_summarize_indel_length_by_frequency.py)
- [04_extract_significant_gene_variants_from_pvar.py](02_variant_annotation/04_extract_significant_gene_variants_from_pvar.py)
- [05_validate_reference_alleles_grch38.py](02_variant_annotation/05_validate_reference_alleles_grch38.py)
- [06_run_reference_allele_validation.sh](02_variant_annotation/06_run_reference_allele_validation.sh)

## [03  Population structure](03_population_structure/README.md)

### 01  PCA

- [01_ld_prune_for_population_pca.sh](03_population_structure/01_pca/01_ld_prune_for_population_pca.sh)
- [02_estimate_principal_components_plink.sh](03_population_structure/01_pca/02_estimate_principal_components_plink.sh)

### 02  ADMIXTURE

- [01_ld_prune_for_admixture.sh](03_population_structure/02_admixture/01_ld_prune_for_admixture.sh)
- [02_prepare_admixture_bed.sh](03_population_structure/02_admixture/02_prepare_admixture_bed.sh)
- [03_estimate_ancestry_and_cross_validate.sh](03_population_structure/02_admixture/03_estimate_ancestry_and_cross_validate.sh)

### 03  FST and MDS

- [01_align_merged_panel_to_grch38.sh](03_population_structure/03_fst_and_mds/01_align_merged_panel_to_grch38.sh)
- [02_assign_reference_and_han_populations.py](03_population_structure/03_fst_and_mds/02_assign_reference_and_han_populations.py)
- [03_format_population_labels_for_plink.sh](03_population_structure/03_fst_and_mds/03_format_population_labels_for_plink.sh)
- [04_estimate_pairwise_fst_plink2.sh](03_population_structure/03_fst_and_mds/04_estimate_pairwise_fst_plink2.sh)

## [04  Genetic diversity](04_genetic_diversity/README.md)

### 01  Singleton burden

- [01_classify_singleton_panel_snps_and_indels.sh](04_genetic_diversity/01_singleton_burden/01_classify_singleton_panel_snps_and_indels.sh)
- [02_count_per_sample_singletons_plink2.sh](04_genetic_diversity/01_singleton_burden/02_count_per_sample_singletons_plink2.sh)

### 02  MSMC2

- [01_prepare_multihetsep_by_population_pair.sh](04_genetic_diversity/02_msmc2/01_prepare_multihetsep_by_population_pair.sh)
- [02_estimate_within_population_coalescence.sh](04_genetic_diversity/02_msmc2/02_estimate_within_population_coalescence.sh)
- [03_estimate_pairwise_cross_coalescence.sh](04_genetic_diversity/02_msmc2/03_estimate_pairwise_cross_coalescence.sh)
- [04_combine_cross_coalescence_rates.sh](04_genetic_diversity/02_msmc2/04_combine_cross_coalescence_rates.sh)

## [05  SNP heritability](05_heritability/README.md)

- [01_build_autosomal_grm_gcta.sh](05_heritability/01_build_autosomal_grm_gcta.sh)
- [02_estimate_quantitative_trait_heritability.sh](05_heritability/02_estimate_quantitative_trait_heritability.sh)
- [03_estimate_binary_and_disease_heritability.sh](05_heritability/03_estimate_binary_and_disease_heritability.sh)
- [04_collect_quantitative_greml_estimates.py](05_heritability/04_collect_quantitative_greml_estimates.py)
- [05_collect_binary_greml_estimates.py](05_heritability/05_collect_binary_greml_estimates.py)
- [06_collect_disease_greml_estimates.py](05_heritability/06_collect_disease_greml_estimates.py)

## [06  Common-variant association](06_common_variant_gwas/README.md)

### 01  Phenotypes

- [01_format_phenotype_matrix.py](06_common_variant_gwas/01_phenotypes/01_format_phenotype_matrix.py)
- [02_extract_covariates.py](06_common_variant_gwas/01_phenotypes/02_extract_covariates.py)
- [03_encode_missing_covariates.py](06_common_variant_gwas/01_phenotypes/03_encode_missing_covariates.py)
- [04_prepare_quantitative_traits.py](06_common_variant_gwas/01_phenotypes/04_prepare_quantitative_traits.py)
- [05_prepare_binary_traits.py](06_common_variant_gwas/01_phenotypes/05_prepare_binary_traits.py)
- [06_prepare_disease_traits.py](06_common_variant_gwas/01_phenotypes/06_prepare_disease_traits.py)

### 02  Association

- [01_estimate_gwas_principal_components.sh](06_common_variant_gwas/02_association/01_estimate_gwas_principal_components.sh)
- [02_plink2_linear_quantitative_traits.sh](06_common_variant_gwas/02_association/02_plink2_linear_quantitative_traits.sh)
- [03_plink2_logistic_binary_traits.sh](06_common_variant_gwas/02_association/03_plink2_logistic_binary_traits.sh)
- [04_plink2_logistic_disease_traits.sh](06_common_variant_gwas/02_association/04_plink2_logistic_disease_traits.sh)

### 03  Locus definition

- [01_extract_gwas_catalog_trait_associations.R](06_common_variant_gwas/03_locus_definition/01_extract_gwas_catalog_trait_associations.R)
- [02_clump_lead_variants_and_match_catalog_traits.R](06_common_variant_gwas/03_locus_definition/02_clump_lead_variants_and_match_catalog_traits.R)
- [03_refine_trait_specific_loci_by_ld.R](06_common_variant_gwas/03_locus_definition/03_refine_trait_specific_loci_by_ld.R)

### 04  Fine mapping

- [01_prepare_quantitative_loci_and_ld.sh](06_common_variant_gwas/04_fine_mapping/01_prepare_quantitative_loci_and_ld.sh)
- [02_susie_rss_quantitative_traits.R](06_common_variant_gwas/04_fine_mapping/02_susie_rss_quantitative_traits.R)
- [03_prepare_binary_loci_and_ld.sh](06_common_variant_gwas/04_fine_mapping/03_prepare_binary_loci_and_ld.sh)
- [04_susie_rss_binary_traits.R](06_common_variant_gwas/04_fine_mapping/04_susie_rss_binary_traits.R)

## [07  Cross-trait analysis](07_cross_trait_analysis/README.md)

- [01_compile_lead_associations_and_shared_loci.R](07_cross_trait_analysis/01_compile_lead_associations_and_shared_loci.R)
- [02_compute_cross_trait_gene_overlap_and_modules.R](07_cross_trait_analysis/02_compute_cross_trait_gene_overlap_and_modules.R)

## [08  Polygenic scores](08_polygenic_risk_scores/README.md)

### 01  LDpred2

- [01_build_ld_reference_and_match_variants.R](08_polygenic_risk_scores/01_ldpred2/01_build_ld_reference_and_match_variants.R)
- [02_fit_ldpred2_auto_and_score_traits.R](08_polygenic_risk_scores/01_ldpred2/02_fit_ldpred2_auto_and_score_traits.R)

### 02  PRS-CSx

- [01_estimate_and_score_asthma.sh](08_polygenic_risk_scores/02_prs_csx/01_estimate_and_score_asthma.sh)
- [02_estimate_and_score_copd.sh](08_polygenic_risk_scores/02_prs_csx/02_estimate_and_score_copd.sh)
- [03_estimate_and_score_coronary_artery_disease.sh](08_polygenic_risk_scores/02_prs_csx/03_estimate_and_score_coronary_artery_disease.sh)

### 03  Performance

- [01_evaluate_quantitative_and_binary_scores.R](08_polygenic_risk_scores/03_performance/01_evaluate_quantitative_and_binary_scores.R)

## [09  Rare-variant association](09_rare_variant_analysis/README.md)

### 01  Genotypes

- [01_generate_rare_variant_selection_jobs.sh](09_rare_variant_analysis/01_genotypes/01_generate_rare_variant_selection_jobs.sh)
- [02_generate_chromosome_pgen_jobs.sh](09_rare_variant_analysis/01_genotypes/02_generate_chromosome_pgen_jobs.sh)
- [03_merge_rare_genotype_panels.sh](09_rare_variant_analysis/01_genotypes/03_merge_rare_genotype_panels.sh)
- [04_prepare_whole_genome_step2_panel.sh](09_rare_variant_analysis/01_genotypes/04_prepare_whole_genome_step2_panel.sh)

### 02  Gene masks

- [01_parse_snpeff_for_regenie.py](09_rare_variant_analysis/02_gene_masks/01_parse_snpeff_for_regenie.py)
- [02_generate_chromosome_annotation_jobs.sh](09_rare_variant_analysis/02_gene_masks/02_generate_chromosome_annotation_jobs.sh)
- [03_merge_gene_sets_and_define_nested_masks.sh](09_rare_variant_analysis/02_gene_masks/03_merge_gene_sets_and_define_nested_masks.sh)

### 03  Variant QC

- [01_apply_giab_high_confidence_regions.sh](09_rare_variant_analysis/03_variant_qc/01_apply_giab_high_confidence_regions.sh)
- [02_filter_batch_effects_and_rebuild_gene_sets.sh](09_rare_variant_analysis/03_variant_qc/02_filter_batch_effects_and_rebuild_gene_sets.sh)

### 04  REGENIE

- [01_fit_binary_null_models.sh](09_rare_variant_analysis/04_regenie/01_fit_binary_null_models.sh)
- [02_fit_quantitative_null_models.sh](09_rare_variant_analysis/04_regenie/02_fit_quantitative_null_models.sh)
- [03_partition_gene_sets_for_step2.sh](09_rare_variant_analysis/04_regenie/03_partition_gene_sets_for_step2.sh)
- [04_test_binary_gene_masks_by_partition.sh](09_rare_variant_analysis/04_regenie/04_test_binary_gene_masks_by_partition.sh)
- [05_test_quantitative_gene_masks_by_partition.sh](09_rare_variant_analysis/04_regenie/05_test_quantitative_gene_masks_by_partition.sh)
- [06_merge_binary_gene_tests.sh](09_rare_variant_analysis/04_regenie/06_merge_binary_gene_tests.sh)
- [07_merge_quantitative_gene_tests.sh](09_rare_variant_analysis/04_regenie/07_merge_quantitative_gene_tests.sh)

### 05  Association summary

- [01_correct_gene_tests_and_select_associations.py](09_rare_variant_analysis/05_association_summary/01_correct_gene_tests_and_select_associations.py)
- [02_extract_fixed_mask_additive_effects.py](09_rare_variant_analysis/05_association_summary/02_extract_fixed_mask_additive_effects.py)
- [03_tabulate_gene_and_variant_annotations.py](09_rare_variant_analysis/05_association_summary/03_tabulate_gene_and_variant_annotations.py)

## [10  Regional comparisons](10_regional_analysis/README.md)

### 01  Polygenic scores

- [01_standardize_scores_and_summarize_regions.py](10_regional_analysis/01_polygenic_scores/01_standardize_scores_and_summarize_regions.py)
- [02_compare_regional_and_national_prs_percentiles.R](10_regional_analysis/01_polygenic_scores/02_compare_regional_and_national_prs_percentiles.R)

### 02  Urate loci

- [01_match_samples_and_compute_regional_allele_frequencies.py](10_regional_analysis/02_urate_loci/01_match_samples_and_compute_regional_allele_frequencies.py)

### 03  Carrier rates

- [01_estimate_regional_carrier_rates_and_permute.py](10_regional_analysis/03_carrier_rates/01_estimate_regional_carrier_rates_and_permute.py)
- [02_run_regional_carrier_analysis.sh](10_regional_analysis/03_carrier_rates/02_run_regional_carrier_analysis.sh)

## [11  Main figures](11_main_figures/README.md)

### Figure 1

- [fig01a_map_city_sample_counts.R](11_main_figures/figure_01/fig01a_map_city_sample_counts.R)
- [fig01b_plot_singleton_burden_by_province.R](11_main_figures/figure_01/fig01b_plot_singleton_burden_by_province.R)
- [fig01cd_plot_variant_spectrum_and_database_overlap.R](11_main_figures/figure_01/fig01cd_plot_variant_spectrum_and_database_overlap.R)

### Figure 2

- [fig02a_plot_principal_components_by_birthplace.R](11_main_figures/figure_02/fig02a_plot_principal_components_by_birthplace.R)
- [fig02b_plot_pairwise_fst_matrix.R](11_main_figures/figure_02/fig02b_plot_pairwise_fst_matrix.R)
- [fig02c_compute_and_plot_fst_mds.R](11_main_figures/figure_02/fig02c_compute_and_plot_fst_mds.R)
- [fig02d_plot_admixture_k07_by_province.R](11_main_figures/figure_02/fig02d_plot_admixture_k07_by_province.R)

### Figure 3

- [fig03acd_map_regional_standardized_scores.R](11_main_figures/figure_03/fig03acd_map_regional_standardized_scores.R)
- [fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R](11_main_figures/figure_03/fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R)

### Figure 4

- [fig04a_plot_circular_heritability.R](11_main_figures/figure_04/fig04a_plot_circular_heritability.R)
- [fig04b_plot_multitrait_manhattan_3d.R](11_main_figures/figure_04/fig04b_plot_multitrait_manhattan_3d.R)
- [fig04c_plot_anchored_gene_overlap.R](11_main_figures/figure_04/fig04c_plot_anchored_gene_overlap.R)
- [fig04d_analyze_ld_and_plot_abo_locus.R](11_main_figures/figure_04/fig04d_analyze_ld_and_plot_abo_locus.R)

### Figure 5

- [fig05_plot_helpers.py](11_main_figures/figure_05/fig05_plot_helpers.py)
- [fig05a_plot_gene_association_manhattan.py](11_main_figures/figure_05/fig05a_plot_gene_association_manhattan.py)
- [fig05a_run_gene_association_plot.sh](11_main_figures/figure_05/fig05a_run_gene_association_plot.sh)
- [fig05b_plot_fixed_mask_effects.py](11_main_figures/figure_05/fig05b_plot_fixed_mask_effects.py)
- [fig05b_run_effect_plot.sh](11_main_figures/figure_05/fig05b_run_effect_plot.sh)
- [fig05c_plot_regional_carrier_heatmap.py](11_main_figures/figure_05/fig05c_plot_regional_carrier_heatmap.py)

## [12  Supplementary visualizations](12_supplementary_figures/README.md)

### 01  Variant spectra

- [01_plot_indel_lengths_and_frequencies.R](12_supplementary_figures/01_variant_spectra/01_plot_indel_lengths_and_frequencies.R)
- [02_plot_database_overlap.R](12_supplementary_figures/01_variant_spectra/02_plot_database_overlap.R)

### 02  Population genetics

- [01_plot_provincial_ancestry.R](12_supplementary_figures/02_population_genetics/01_plot_provincial_ancestry.R)
- [02_plot_demographic_history.R](12_supplementary_figures/02_population_genetics/02_plot_demographic_history.R)

### 03  Association statistics

- [01_plot_genomic_inflation.R](12_supplementary_figures/03_association_statistics/01_plot_genomic_inflation.R)
- [02_plot_locus_associations_and_gene_tracks.R](12_supplementary_figures/03_association_statistics/02_plot_locus_associations_and_gene_tracks.R)

### 04  Regional comparisons

- [01_plot_urate_effects_and_frequencies.R](12_supplementary_figures/04_regional_comparisons/01_plot_urate_effects_and_frequencies.R)

## [13  Source data preparation](13_source_data/README.md)

- [01_tabulate_city_sample_counts.R](13_source_data/01_tabulate_city_sample_counts.R)
- [02_export_singleton_burden_summary.R](13_source_data/02_export_singleton_burden_summary.R)
- [03_export_hyperuricaemia_odds_ratios.R](13_source_data/03_export_hyperuricaemia_odds_ratios.R)
- [04_export_abo_association_and_ld_tables.R](13_source_data/04_export_abo_association_and_ld_tables.R)
- [05_export_rare_variant_panel_tables.py](13_source_data/05_export_rare_variant_panel_tables.py)
