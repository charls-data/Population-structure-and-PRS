#!/usr/bin/env bash
# Build autosomal GRM GCTA

gcta \
    --bfile common_qc \
    --autosome \
    --maf 0.05 \
    --make-grm \
    --out result_charls_gcta \
    --thread-num 4
