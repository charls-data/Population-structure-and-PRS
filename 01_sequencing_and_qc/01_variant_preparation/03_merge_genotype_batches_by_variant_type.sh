#!/usr/bin/env bash
# Merge genotype batches by variant type

# SNPs
plink --bfile batch_a_snp_harmonized --bmerge batch_b_snp_harmonized --make-bed --out merged_snp

# Indels
plink --bfile batch_a_indel --bmerge batch_b_indel --make-bed --out merged_indel
