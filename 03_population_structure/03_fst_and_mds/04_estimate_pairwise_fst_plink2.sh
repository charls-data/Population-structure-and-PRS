#!/usr/bin/env bash
# Estimate pairwise FST PLINK2

plink2 --bfile ../CHARLS_1kGP_hg38_ref \
         --fst Group \
         --pheno pop_file_fixed.txt \
         --out CHARLS_Han_Fst_Result
