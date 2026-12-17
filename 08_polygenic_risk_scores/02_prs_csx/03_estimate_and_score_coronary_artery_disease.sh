#!/usr/bin/env bash
# Estimate and score coronary artery disease

# PRS-CSx
export MKL_NUM_THREADS=12
export NUMEXPR_NUM_THREADS=12
export OMP_NUM_THREADS=12

python tools/PRScsx.py \
    --ref_dir=reference/1kg_ld \
    --bim_prefix=../common_qc \
    --sst_file=cad_eur_gwas.tsv \
    --n_gwas=336924 \
    --pop=EUR \
    --out_dir=./ \
    --out_name=PRScsx_POP1

# Target scoring
plink2 \
    --bfile ../common_qc \
    --score PRScsx_POP1_EUR_pst_eff_a1_b0.5_phiauto_chrall.txt 2 4 6 header \
    --out CAD.pop1
