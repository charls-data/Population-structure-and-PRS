#!/usr/bin/env bash
# Format population labels for PLINK

# 将 IID 复制一份作为 FID，生成三列格式：#FID IID Group
awk 'BEGIN{OFS="\t"} NR==1{print "#FID", $1, $2} NR>1{print $1, $1, $2}' pop_file_han_only.txt > pop_file_fixed.txt
