#!/usr/bin/env bash
# Cross rate first, followed by the two within-population rates.
set -euo pipefail

for pair in 12 13 14 23 24 34; do
    a=${pair:0:1}
    b=${pair:1:1}
    prefix="pop${a}_pop${b}"
    python3 tools/combineCrossCoal.py \
        "${prefix}.cross_coal.final.txt" \
        "pop${a}.ne_estimate.final.txt" \
        "pop${b}.ne_estimate.final.txt" \
        > "${prefix}.combined.msmc2.final.txt"
done
