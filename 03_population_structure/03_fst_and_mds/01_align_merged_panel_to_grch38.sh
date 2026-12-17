#!/usr/bin/env bash
# Align merged panel to GRCh38

plink2 --bfile CHARLS_1kGP_merge \
      --ref-from-fa hg38.fa \
      --make-bed \
      --out CHARLS_1kGP_hg38_ref
