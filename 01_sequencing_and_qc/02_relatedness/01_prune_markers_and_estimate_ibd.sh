#!/usr/bin/env bash
# Prune markers and estimate IBD

# LD pruning
plink \
  --bfile het_pass \
  --indep-pairwise 1500 150 0.2 \
  --out ibd_pruning

# Pruned panel
plink \
  --bfile het_pass \
  --extract ibd_pruning.prune.in \
  --make-bed \
  --out ibd_pruned

# IBD estimation
plink \
  --bfile ibd_pruned \
  --genome full \
  --min 0.1875 \
  --out pairwise_ibd
