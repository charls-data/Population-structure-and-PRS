#!/usr/bin/env bash
# Estimate quantitative trait heritability

for i in {1..24}
do
  gcta --grm result_charls_gcta --pheno quantitative_traits.tsv --reml --out pheno_cont_filt_$i --mpheno $i --thread-num 4
done
