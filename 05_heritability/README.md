# SNP heritability

The GRM uses autosomal variants with MAF ≥ 0.05 in the common QC panel. No further HWE threshold is applied. The summary scripts pair each numbered phenotype with its own variance estimate and standard error, preserving the column mapping when a result file is missing.

GCTA genomic relationship matrix and trait-specific GREML estimates.

Keep the trait header and the two identifier columns in the same order for collection. The numbered jobs cover input columns for each trait class. The manuscript uses a selected set of phenotypes.

- [01_build_autosomal_grm_gcta.sh](01_build_autosomal_grm_gcta.sh)
- [02_estimate_quantitative_trait_heritability.sh](02_estimate_quantitative_trait_heritability.sh)
- [03_estimate_binary_and_disease_heritability.sh](03_estimate_binary_and_disease_heritability.sh)
- [04_collect_quantitative_greml_estimates.py](04_collect_quantitative_greml_estimates.py)
- [05_collect_binary_greml_estimates.py](05_collect_binary_greml_estimates.py)
- [06_collect_disease_greml_estimates.py](06_collect_disease_greml_estimates.py)

[Return to the study overview](../README.md)
