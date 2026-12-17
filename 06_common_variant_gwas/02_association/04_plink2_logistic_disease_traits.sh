#!/usr/bin/env bash
# PLINK2 logistic disease traits

plink2 \
    --bfile common_qc \
    --logistic hide-covar \
    --pheno disease_traits.tsv \
    --covar covariates_with_pcs.tsv \
    --covar-variance-standardize \
    --ci 0.95 --1 \
    --adjust \
    --out gwas_disease_bi_withpca
