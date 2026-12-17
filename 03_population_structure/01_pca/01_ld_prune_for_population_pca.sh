#!/usr/bin/env bash
# LD prune for population PCA

plink \
  --bfile common_qc \
  --indep-pairwise 50 5 0.5 \
  --out pca_pruning
