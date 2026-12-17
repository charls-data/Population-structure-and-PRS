#!/usr/bin/env bash
# Between-population pairs only. The two haplotype blocks are 0-19 and 20-39.
set -euo pipefail

indices=()
for i in {0..19}; do
    for j in {20..39}; do
        indices+=("$i-$j")
    done
done
cross_pairs=$(IFS=,; echo "${indices[*]}")

for pair in 12 13 14 23 24 34; do
    prefix="pop${pair:0:1}_pop${pair:1:1}"
    # Use the MSMC2 default iteration limit for cross-population estimates.
    msmc2 -o "${prefix}.cross_coal" -t 16 \
        -p '1*2+25*1+1*2+1*3' -s -I "$cross_pairs" \
        "${prefix}_chr"{1..22}.multihetsep.txt
done
