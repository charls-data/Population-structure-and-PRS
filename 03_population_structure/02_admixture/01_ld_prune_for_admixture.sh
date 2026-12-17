#!/usr/bin/env bash
# LD prune for ADMIXTURE

plink \
  --bfile common_qc \
  --indep-pairwise 1500 150 0.2 \
  --out ancestry_pruning
