#!/usr/bin/env bash
# Quantitative-trait GWAS using the analysis-ready phenotype table.
set -euo pipefail

plink2 \
    --bfile common_qc \
    --linear hide-covar \
    --pheno quantitative_traits.tsv \
    --covar covariates_with_pcs.tsv \
    --covar-variance-standardize \
    --ci 0.95 \
    --adjust \
    --out gwas_cont_filt_withpca > quantitative.stdout 2> quantitative.stderr
