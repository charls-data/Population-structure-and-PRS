#!/usr/bin/env bash
# Filter heterozygosity outliers

# Heterozygosity statistics
plink \
  --bfile callrate_pass \
  --het \
  --out sample_inbreeding

awk 'NR>1 {if ($6 < -0.2 || $6 > 0.2) print $1, $2}' sample_inbreeding.het > fail_het.qc

# Sample exclusions
plink \
  --bfile callrate_pass \
  --remove fail_het.qc \
  --make-bed \
  --out het_pass
