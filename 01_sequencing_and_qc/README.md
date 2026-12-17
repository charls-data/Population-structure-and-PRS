# Genotype quality control

The scripts start with post-calling PLINK files, a harmonized marker list and sample exclusion lists. See [variant calling](../00_variant_calling/) for the upstream GATK workflow.

Pairs with PI_HAT ≥ 0.1875 enter screening. The removal step considers pairs with PI_HAT > 0.20 and removes the participant with the most remaining connections at each iteration. This implementation assumes FID equals IID.

After relatedness filtering, PLINK 2 records Hardy–Weinberg equilibrium (HWE) P values. PLINK 1.9 excludes variants with P < 10⁻¹⁵. GWAS lead variants with 10⁻¹⁵ ≤ P < 10⁻⁶ underwent manual review (Supplementary Table 8).

### 01  Variant preparation

- [01_extract_snps_by_batch.sh](01_variant_preparation/01_extract_snps_by_batch.sh)
- [02_identify_indels_by_set_difference.sh](01_variant_preparation/02_identify_indels_by_set_difference.sh)
- [03_merge_genotype_batches_by_variant_type.sh](01_variant_preparation/03_merge_genotype_batches_by_variant_type.sh)

### 02  Common-variant QC

- [01_filter_maf_missingness_and_merge.sh](02_common_variant_qc/01_filter_maf_missingness_and_merge.sh)
- [02_exclude_flagged_and_low_call_rate_samples.sh](02_common_variant_qc/02_exclude_flagged_and_low_call_rate_samples.sh)
- [03_filter_heterozygosity_outliers.sh](02_common_variant_qc/03_filter_heterozygosity_outliers.sh)

### 03  Relatedness

- [01_prune_markers_and_estimate_ibd.sh](03_relatedness/01_prune_markers_and_estimate_ibd.sh)
- [02_select_related_samples_for_removal.sh](03_relatedness/02_select_related_samples_for_removal.sh)
- [03_remove_related_samples_and_filter_hwe.sh](03_relatedness/03_remove_related_samples_and_filter_hwe.sh)

[Return to the study overview](../README.md)
