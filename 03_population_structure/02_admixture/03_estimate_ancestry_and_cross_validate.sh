#!/usr/bin/env bash
# ADMIXTURE cross-validation on the LD-pruned panel.
set -euo pipefail

for k in {2..10}; do
    admixture -j6 --cv ancestry_panel.bed "$k" > "log$k.out" 2>&1
done
