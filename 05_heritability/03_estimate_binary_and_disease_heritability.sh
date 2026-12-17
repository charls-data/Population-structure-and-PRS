#!/usr/bin/env bash
# Estimate binary and disease heritability

for i in {1..28}
do
  gcta --grm result_charls_gcta --pheno binary_traits.tsv --reml --out pheno_bi_$i --mpheno $i --thread-num 4
done

for i in {1..16}
do
  gcta --grm result_charls_gcta --pheno disease_traits.tsv --reml --out pheno_disease_$i --mpheno $i --thread-num 4
done
