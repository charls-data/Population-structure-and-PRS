#!/usr/bin/env bash
# Estimate and score copd

# PRS-CSx
export MKL_NUM_THREADS=12
export NUMEXPR_NUM_THREADS=12
export OMP_NUM_THREADS=12

python tools/PRScsx.py \
    --ref_dir=reference/1kg_ld \
    --bim_prefix=../target_gbmi_overlap \
    --sst_file=copd_eur_gwas.tsv,copd_eas_gwas.tsv,copd_amr_gwas.tsv \
    --n_gwas=995917,329733,15086 \
    --pop=EUR,EAS,AMR \
    --out_dir=. \
    --out_name=PRScsx_POP3

# Target scoring
plink \
    --bfile ../target_gbmi_overlap \
    --score PRScsx_POP3_EAS_pst_eff_a1_b0.5_phiauto_chrall.txt 2 4 6 header \
    --out COPD.pop3
