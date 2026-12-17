#!/usr/bin/env bash
# Estimate GWAS principal components

plink --bfile common_qc \
      --indep-pairwise 50 5 0.2 \
      --out pruned_data

plink --bfile common_qc \
      --extract pruned_data.prune.in \
      --make-bed \
      --out gwas_pruned

plink --bfile gwas_pruned \
      --pca 10 \
      --out gwas_pruned_pca
