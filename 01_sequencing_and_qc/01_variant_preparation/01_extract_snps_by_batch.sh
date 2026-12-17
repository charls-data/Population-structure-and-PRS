#!/usr/bin/env bash
# Extract SNPs by batch

# Batch A
plink --bfile batch_a --snps-only --make-bed --out batch_a_snp

# Batch B
plink --bfile batch_b --snps-only --make-bed --out batch_b_snp
