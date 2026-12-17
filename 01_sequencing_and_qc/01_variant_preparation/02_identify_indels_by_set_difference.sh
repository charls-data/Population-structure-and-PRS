#!/usr/bin/env bash
# Identify INDELs by set difference

# Batch A
plink --bfile batch_a_harmonized --write-snplist --out file1_all_list.txt

cut -f2 batch_a_snp_harmonized.bim > file1_snp_list.txt

comm -23 <(sort file1_all_list.txt.snplist) <(sort file1_snp_list.txt) > file1_indel_list.txt

plink --bfile batch_a_harmonized --extract file1_indel_list.txt --make-bed --out batch_a_indel

# Batch B
plink --bfile batch_b_harmonized --write-snplist --out file2_all_list.txt

cut -f2 batch_b_snp_harmonized_source.bim > file2_snp_list.txt

comm -23 <(sort file2_all_list.txt.snplist) <(sort file2_snp_list.txt) > file2_indel_list.txt

plink --bfile batch_b_harmonized --extract file2_indel_list.txt --make-bed --out batch_b_indel
