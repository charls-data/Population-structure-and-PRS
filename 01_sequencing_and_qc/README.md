# Genotype quality control

This module starts from two cohort-wide PLINK panels, `merged_snp` for SNPs and `merged_indel` for short indels. Each prefix requires matching `.bed`, `.bim` and `.fam` files. The panels reflect an initial MAF threshold of 0.02 applied separately to each of two input batches and harmonization of variant IDs. The upstream preparation commands are documented separately in the *CHARLS genotype panel preparation* supplement.

For each variant class, the first script retains variants with MAF ≥ 0.05 and genotype missingness ≤ 2%. It combines the filtered SNP and indel panels into `merged_common` for sample QC. Provide `initial_exclusions.tsv` for the sample exclusion step. See [variant calling](../00_variant_calling/) for upstream GATK processing and [rare-variant QC](../09_rare_variant_analysis/03_variant_qc/) for the independent rare-variant filters.

Pairs with PI_HAT ≥ 0.1875 enter screening. The removal step considers pairs with PI_HAT > 0.20 and removes the participant with the most remaining connections at each iteration. This implementation assumes FID equals IID.

After relatedness filtering, PLINK 2 records Hardy–Weinberg equilibrium (HWE) P values. PLINK 1.9 excludes variants with P < 10⁻¹⁵. GWAS lead variants with 10⁻¹⁵ ≤ P < 10⁻⁶ underwent manual review (Supplementary Table 8).

### 01  Common-variant QC

- [01_filter_maf_missingness_and_merge.sh](01_common_variant_qc/01_filter_maf_missingness_and_merge.sh)
- [02_exclude_flagged_and_low_call_rate_samples.sh](01_common_variant_qc/02_exclude_flagged_and_low_call_rate_samples.sh)
- [03_filter_heterozygosity_outliers.sh](01_common_variant_qc/03_filter_heterozygosity_outliers.sh)

### 02  Relatedness

- [01_prune_markers_and_estimate_ibd.sh](02_relatedness/01_prune_markers_and_estimate_ibd.sh)
- [02_select_related_samples_for_removal.sh](02_relatedness/02_select_related_samples_for_removal.sh)
- [03_remove_related_samples_and_filter_hwe.sh](02_relatedness/03_remove_related_samples_and_filter_hwe.sh)

[Return to the study overview](../README.md)
