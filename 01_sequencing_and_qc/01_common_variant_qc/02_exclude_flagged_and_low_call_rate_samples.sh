#!/usr/bin/env bash
# Exclude flagged and low call rate samples

# Initial exclusions
plink \
  --bfile merged_common \
  --remove initial_exclusions.tsv \
  --make-bed \
  --out initial_qc_pass

# Sample missingness
plink \
  --bfile initial_qc_pass \
  --mind 0.02 \
  --make-bed \
  --out callrate_pass
