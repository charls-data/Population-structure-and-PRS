#!/usr/bin/env bash
# Count per sample singletons PLINK2

plink2 --bfile selected_snps --sample-counts --out singleton_snps
plink2 --bfile selected_indels --sample-counts --out singleton_indels
