#!/usr/bin/env bash
# Relatedness exclusions and Hardy-Weinberg equilibrium (HWE) testing.
set -euo pipefail

# Relatedness exclusions
plink \
  --bfile het_pass \
  --remove related_exclusions.tsv \
  --make-bed \
  --out unrelated

# Record HWE exact-test P values before filtering. The .hardy report
# supplies the per-variant statistics for GWAS annotation.
plink2 \
  --bfile unrelated \
  --hardy \
  --out unrelated_hwe_results

# Exclude variants with HWE P < 1e-15 before association testing.
# GWAS lead variants with 1e-15 <= HWE P < 1e-6 were reviewed manually.
# The upper bound was a review threshold, not a second exclusion filter.
plink \
  --bfile unrelated \
  --hwe 1e-15 \
  --make-bed \
  --out common_qc
