# Common-variant association

The GWAS covariate PCA uses a 50-marker window, a step of 5 and an r² threshold of 0.2. Use 0/1 coding for binary outcomes.

The quantitative extraction script calculates quartiles before encoding missing values as −9. The fine-mapping scripts compare numeric P values, match additive associations by position and alleles, and orient signed LD to the effect allele. They use ±500 kb windows around significant sites, merge overlapping windows and handle the MHC separately. The regional sample size comes from the first matched OBS_CT value. Differences in these steps from earlier implementations can change estimates.

Raw phenotype extracts require study-specific ID alignment and trait selection. Quantitative regression uses the aligned quantitative_traits.tsv file directly. Fine mapping uses uncompressed additive PLINK 2 results and an aligned LD panel.

### 01  Phenotypes

- [01_format_phenotype_matrix.py](01_phenotypes/01_format_phenotype_matrix.py)
- [02_extract_covariates.py](01_phenotypes/02_extract_covariates.py)
- [03_encode_missing_covariates.py](01_phenotypes/03_encode_missing_covariates.py)
- [04_prepare_quantitative_traits.py](01_phenotypes/04_prepare_quantitative_traits.py)
- [05_prepare_binary_traits.py](01_phenotypes/05_prepare_binary_traits.py)
- [06_prepare_disease_traits.py](01_phenotypes/06_prepare_disease_traits.py)

### 02  Association

- [01_estimate_gwas_principal_components.sh](02_association/01_estimate_gwas_principal_components.sh)
- [02_plink2_linear_quantitative_traits.sh](02_association/02_plink2_linear_quantitative_traits.sh)
- [03_plink2_logistic_binary_traits.sh](02_association/03_plink2_logistic_binary_traits.sh)
- [04_plink2_logistic_disease_traits.sh](02_association/04_plink2_logistic_disease_traits.sh)

### 03  Locus definition

- [01_extract_gwas_catalog_trait_associations.R](03_locus_definition/01_extract_gwas_catalog_trait_associations.R)
- [02_clump_lead_variants_and_match_catalog_traits.R](03_locus_definition/02_clump_lead_variants_and_match_catalog_traits.R)
- [03_refine_trait_specific_loci_by_ld.R](03_locus_definition/03_refine_trait_specific_loci_by_ld.R)

### 04  Fine mapping

- [01_prepare_quantitative_loci_and_ld.sh](04_fine_mapping/01_prepare_quantitative_loci_and_ld.sh)
- [02_susie_rss_quantitative_traits.R](04_fine_mapping/02_susie_rss_quantitative_traits.R)
- [03_prepare_binary_loci_and_ld.sh](04_fine_mapping/03_prepare_binary_loci_and_ld.sh)
- [04_susie_rss_binary_traits.R](04_fine_mapping/04_susie_rss_binary_traits.R)

[Return to the study overview](../README.md)
