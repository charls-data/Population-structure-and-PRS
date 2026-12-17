#!/usr/bin/env bash
# Prepare ADMIXTURE BED

plink \
  --bfile common_qc \
  --extract ancestry_pruning.prune.in \
  --make-bed \
  --out ancestry_panel
