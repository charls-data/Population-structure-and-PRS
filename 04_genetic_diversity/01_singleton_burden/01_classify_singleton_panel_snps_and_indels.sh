#!/usr/bin/env bash
# Classify singleton panel SNPs and INDELs

# 提取SNP的ID列表 (REF和ALT长度均为1，且都不是特殊符号)
awk 'length($5) == 1 && length($6) == 1 && $5 != "*" && $6 != "*" && $5 !~ /^</ && $6 !~ /^</ {print $2}' selected_variants.bim > snp_ids.txt

# 提取InDel的ID列表 (包括所有非SNP的情况)
awk 'length($5) != 1 || length($6) != 1 || $5 == "*" || $6 == "*" || $5 ~ /^</ || $6 ~ /^</ {print $2}' selected_variants.bim > indel_ids.txt

plink2 --bfile selected_variants --extract snp_ids.txt --make-bed --out selected_snps
plink2 --bfile selected_variants --exclude snp_ids.txt --make-bed --out selected_indels
