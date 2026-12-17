# ADMIXTURE ancestry estimation

1. [LD pruning](01_ld_prune_for_admixture.sh) uses a 1,500-marker window, 150-marker step and r² threshold of 0.2.
2. [BED preparation](02_prepare_admixture_bed.sh) creates the ancestry_panel files.
3. [Ancestry estimation](03_estimate_ancestry_and_cross_validate.sh) runs K = 2 through 10 with six threads. Each log retains the corresponding cross-validation output.

[Figure 2d](../../11_main_figures/figure_02/fig02d_plot_admixture_k07_by_province.R) uses ancestry_panel.7.Q. Its ancestry_order.fam must have the same row order as ancestry_panel.fam. Use the cross-validation logs to compare values of K for a new panel.
