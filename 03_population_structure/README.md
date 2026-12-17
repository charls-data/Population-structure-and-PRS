# Population structure

The population PCA script uses a 50-marker window, a step of 5 and an r² threshold of 0.5. The precise marker list for Figure 2a could not be verified. ADMIXTURE uses 1,500 markers, a step of 150 and r² of 0.2. The [GWAS covariates](../06_common_variant_gwas/) use a separate panel.

Principal components, [ancestry estimation](02_admixture/README.md) and between-population differentiation. The MDS projection is part of the Figure 2c script.

### 01  PCA

- [01_ld_prune_for_population_pca.sh](01_pca/01_ld_prune_for_population_pca.sh)
- [02_estimate_principal_components_plink.sh](01_pca/02_estimate_principal_components_plink.sh)

### 02  ADMIXTURE

- [01_ld_prune_for_admixture.sh](02_admixture/01_ld_prune_for_admixture.sh)
- [02_prepare_admixture_bed.sh](02_admixture/02_prepare_admixture_bed.sh)
- [03_estimate_ancestry_and_cross_validate.sh](02_admixture/03_estimate_ancestry_and_cross_validate.sh)

### 03  FST and MDS

- [01_align_merged_panel_to_grch38.sh](03_fst_and_mds/01_align_merged_panel_to_grch38.sh)
- [02_assign_reference_and_han_populations.py](03_fst_and_mds/02_assign_reference_and_han_populations.py)
- [03_format_population_labels_for_plink.sh](03_fst_and_mds/03_format_population_labels_for_plink.sh)
- [04_estimate_pairwise_fst_plink2.sh](03_fst_and_mds/04_estimate_pairwise_fst_plink2.sh)

[Return to the study overview](../README.md)
