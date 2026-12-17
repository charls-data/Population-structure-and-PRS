#!/usr/bin/env bash
# Figure 5b | Run effect plot

python fig05b_plot_fixed_mask_effects.py \
  --root ./rare_analysis \
  --top-hits gene_manhattan_ADD_strict_clean/manhattan_top_hits.tsv \
  --qt-pheno ./rare_analysis/input/pheno_QT.tsv \
  --qt-scale observed-sd \
  --layout compact \
  --out-dir ./rare_analysis/Fig5_effects_published
