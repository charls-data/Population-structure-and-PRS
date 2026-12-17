#!/usr/bin/env bash
# Corrected indexing for the 40-individual branch. Each diploid contributes two haplotypes.
set -euo pipefail

for pop in 1 2 3 4; do
    # Retain the original pair files used for each population.
    case "$pop" in
        1) prefix=pop1_pop2; start=0 ;;
        2) prefix=pop2_pop3; start=0 ;;
        3) prefix=pop3_pop4; start=0 ;;
        4) prefix=pop1_pop4; start=20 ;;
    esac
    indices=$(seq -s, "$start" "$((start + 19))")
    msmc2 -o "pop${pop}.ne_estimate" -t 8 \
        -p '1*2+25*1+1*2+1*3' -I "$indices" -i 40 \
        "${prefix}_chr"{1..22}.multihetsep.txt
done
