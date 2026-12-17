#!/usr/bin/env bash
# Estimate principal components PLINK

plink \
    --bfile common_qc \
    --extract pca_pruning.prune.in \
    --out population_pca \
    --pca 10 \
    --threads 6
