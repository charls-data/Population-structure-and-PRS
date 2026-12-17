#!/usr/bin/env bash
# Run reference allele validation

python 05_validate_reference_alleles_grch38.py \
  --input 04_unique_variants_for_database_match.tsv \
  --fasta reference/hg38.fa \
  --out-prefix charls_hg38_check
