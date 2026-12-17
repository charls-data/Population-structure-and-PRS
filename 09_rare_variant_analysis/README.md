# Rare-variant association

The association summary derives the reference gene count from distinct genes in the batch-filtered set list. Figure 5a reads the corresponding gene summary. Match these inputs across binary and quantitative analyses before interpreting the threshold. The number of genes with evaluable results can differ from the reference count.

The optional raw variant count precedes reference allele verification. Use the 2,115 verified records for the functional annotation table. The local output labels Sx1, Sx2, Sx3, Sx4, Sx4b and Sx5 correspond to Supplementary Tables 11–16, respectively.

Rare genotype preparation, functional masks, batch filters, REGENIE and post-association summaries.

Run the partition and association steps from a working directory containing rare_analysis. Use two-digit partitions 01 through 32. The two binary trait files denote the stage-specific exports. Match sample keys, trait names and encoding before using the step 1 predictions.

### 01  Genotypes

- [01_generate_rare_variant_selection_jobs.sh](01_genotypes/01_generate_rare_variant_selection_jobs.sh)
- [02_generate_chromosome_pgen_jobs.sh](01_genotypes/02_generate_chromosome_pgen_jobs.sh)
- [03_merge_rare_genotype_panels.sh](01_genotypes/03_merge_rare_genotype_panels.sh)
- [04_prepare_whole_genome_step2_panel.sh](01_genotypes/04_prepare_whole_genome_step2_panel.sh)

### 02  Gene masks

- [01_parse_snpeff_for_regenie.py](02_gene_masks/01_parse_snpeff_for_regenie.py)
- [02_generate_chromosome_annotation_jobs.sh](02_gene_masks/02_generate_chromosome_annotation_jobs.sh)
- [03_merge_gene_sets_and_define_nested_masks.sh](02_gene_masks/03_merge_gene_sets_and_define_nested_masks.sh)

### 03  Variant QC

- [01_apply_giab_high_confidence_regions.sh](03_variant_qc/01_apply_giab_high_confidence_regions.sh)
- [02_filter_batch_effects_and_rebuild_gene_sets.sh](03_variant_qc/02_filter_batch_effects_and_rebuild_gene_sets.sh)

### 04  REGENIE

- [01_fit_binary_null_models.sh](04_regenie/01_fit_binary_null_models.sh)
- [02_fit_quantitative_null_models.sh](04_regenie/02_fit_quantitative_null_models.sh)
- [03_partition_gene_sets_for_step2.sh](04_regenie/03_partition_gene_sets_for_step2.sh)
- [04_test_binary_gene_masks_by_partition.sh](04_regenie/04_test_binary_gene_masks_by_partition.sh)
- [05_test_quantitative_gene_masks_by_partition.sh](04_regenie/05_test_quantitative_gene_masks_by_partition.sh)
- [06_merge_binary_gene_tests.sh](04_regenie/06_merge_binary_gene_tests.sh)
- [07_merge_quantitative_gene_tests.sh](04_regenie/07_merge_quantitative_gene_tests.sh)

### 05  Association summary

- [01_correct_gene_tests_and_select_associations.py](05_association_summary/01_correct_gene_tests_and_select_associations.py)
- [02_extract_fixed_mask_additive_effects.py](05_association_summary/02_extract_fixed_mask_additive_effects.py)
- [03_tabulate_gene_and_variant_annotations.py](05_association_summary/03_tabulate_gene_and_variant_annotations.py)

[Return to the study overview](../README.md)
