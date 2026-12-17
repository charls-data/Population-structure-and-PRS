#!/usr/bin/env bash
# Estimate and score asthma

# PRS-CSx
export MKL_NUM_THREADS=12
export NUMEXPR_NUM_THREADS=12
export OMP_NUM_THREADS=12

python tools/PRScsx.py \
    --ref_dir=reference/1kg_ld \
    --bim_prefix=../common_qc \
    --sst_file=asthma_eur_gwas.tsv,asthma_eas_gwas.tsv,asthma_amr_gwas.tsv \
    --n_gwas=1376071,341204,18173 \
    --pop=EUR,EAS,AMR \
    --out_dir=./ \
    --out_name=PRScsx_POP3

# Target scoring
plink2 \
    --bfile ../common_qc \
    --score PRScsx_POP3_EAS_pst_eff_a1_b0.5_phiauto_chrall.txt 2 4 6 header \
    --out asthma.pop3
