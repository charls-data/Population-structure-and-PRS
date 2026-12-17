#!/usr/bin/env bash
# PLINK2 logistic binary traits

plink2 \
    --bfile common_qc \
    --logistic hide-covar \
    --pheno binary_traits.tsv \
    --covar covariates_with_pcs.tsv \
    --covar-variance-standardize \
    --ci 0.95 --1 \
    --adjust \
    --out gwas_pheno_bi_withpca
