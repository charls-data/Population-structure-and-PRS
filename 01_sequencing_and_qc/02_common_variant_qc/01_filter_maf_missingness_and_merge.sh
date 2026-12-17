#!/usr/bin/env bash
# Filter MAF missingness and merge

# SNP allele frequency
plink --bfile merged_snp --maf 0.05 --make-bed --out merged_snp_maf0.05

# Indel allele frequency
plink --bfile merged_indel --maf 0.05 --make-bed --out merged_indel_maf0.05

# SNP missingness
plink \
  --bfile merged_snp_maf0.05 \
  --geno 0.02 \
  --make-bed \
  --out merged_snp_maf0.05_geno0.02

# Indel missingness
plink \
  --bfile merged_indel_maf0.05 \
  --geno 0.02 \
  --make-bed \
  --out merged_indel_maf0.05_geno0.02

# Merged common variants
plink --bfile merged_snp_maf0.05_geno0.02 --bmerge merged_indel_maf0.05_geno0.02 --make-bed --out merged_common
