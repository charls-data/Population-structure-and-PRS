#!/usr/bin/env bash
# Partition gene sets for step2

set -euo pipefail
cd ./rare_analysis/batch_variant_QC_strict/batch_clean
mkdir -p gene_parts

awk -v N=32 '
NF>=1 {
    p=((NR-1)%N)+1
    f=sprintf("gene_parts/part_%02d.txt",p)
    print $1 > f
}
' regenie.setlist.txt
