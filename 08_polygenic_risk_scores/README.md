# Polygenic scores

The LD reference example uses serum urate. Each trait requires harmonized summary statistics, a compatible LD reference and aligned weights. Use separate directories for PRS-CSx jobs. See Supplementary Table 5 for the base GWAS sources.

TPMI LDpred2 and PRS-CSx are separate workflows. Regional models are in module 10.

### 01  LDpred2

- [01_build_ld_reference_and_match_variants.R](01_ldpred2/01_build_ld_reference_and_match_variants.R)
- [02_fit_ldpred2_auto_and_score_traits.R](01_ldpred2/02_fit_ldpred2_auto_and_score_traits.R)

### 02  PRS-CSx

- [01_estimate_and_score_asthma.sh](02_prs_csx/01_estimate_and_score_asthma.sh)
- [02_estimate_and_score_copd.sh](02_prs_csx/02_estimate_and_score_copd.sh)
- [03_estimate_and_score_coronary_artery_disease.sh](02_prs_csx/03_estimate_and_score_coronary_artery_disease.sh)

### 03  Performance

- [01_evaluate_quantitative_and_binary_scores.R](03_performance/01_evaluate_quantitative_and_binary_scores.R)

[Return to the study overview](../README.md)
