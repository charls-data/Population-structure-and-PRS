# Main figures

Figure 1a uses the first matching geographic feature for a city name. In the study map, 12 rows matched unnamed features and one matched a district in another province. Check names and province codes when reusing the map. The complete mapping input includes small cities omitted from the public table (minimum 50 observations).

Figure 3b compares the top and bottom quintiles within each region. Under nationwide cutoffs, participants in each region who fall in the national top quintile are compared with the pooled bottom quintile. Figure 4c uses the [display rule for shared genes](../07_cross_trait_analysis/). For Figure 4d, distinguish genomic coordinates from the direction of transcription of ABO on the reverse strand. Figure 5b reports fixed-mask additive burden effects, which may differ from the strongest test in Figure 5a.

Original panel routines grouped by manuscript figure. Some scripts include estimates or input preparation alongside graphics.

### Figure 1

- [fig01a_map_city_sample_counts.R](figure_01/fig01a_map_city_sample_counts.R)
- [fig01b_plot_singleton_burden_by_province.R](figure_01/fig01b_plot_singleton_burden_by_province.R)
- [fig01cd_plot_variant_spectrum_and_database_overlap.R](figure_01/fig01cd_plot_variant_spectrum_and_database_overlap.R)

### Figure 2

- [fig02a_plot_principal_components_by_birthplace.R](figure_02/fig02a_plot_principal_components_by_birthplace.R)
- [fig02b_plot_pairwise_fst_matrix.R](figure_02/fig02b_plot_pairwise_fst_matrix.R)
- [fig02c_compute_and_plot_fst_mds.R](figure_02/fig02c_compute_and_plot_fst_mds.R)
- [fig02d_plot_admixture_k07_by_province.R](figure_02/fig02d_plot_admixture_k07_by_province.R)

### Figure 3

- [fig03acd_map_regional_standardized_scores.R](figure_03/fig03acd_map_regional_standardized_scores.R)
- [fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R](figure_03/fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R)

### Figure 4

- [fig04a_plot_circular_heritability.R](figure_04/fig04a_plot_circular_heritability.R)
- [fig04b_plot_multitrait_manhattan_3d.R](figure_04/fig04b_plot_multitrait_manhattan_3d.R)
- [fig04c_plot_anchored_gene_overlap.R](figure_04/fig04c_plot_anchored_gene_overlap.R)
- [fig04d_analyze_ld_and_plot_abo_locus.R](figure_04/fig04d_analyze_ld_and_plot_abo_locus.R)

### Figure 5

- [fig05_plot_helpers.py](figure_05/fig05_plot_helpers.py)
- [fig05a_plot_gene_association_manhattan.py](figure_05/fig05a_plot_gene_association_manhattan.py)
- [fig05a_run_gene_association_plot.sh](figure_05/fig05a_run_gene_association_plot.sh)
- [fig05b_plot_fixed_mask_effects.py](figure_05/fig05b_plot_fixed_mask_effects.py)
- [fig05b_run_effect_plot.sh](figure_05/fig05b_run_effect_plot.sh)
- [fig05c_plot_regional_carrier_heatmap.py](figure_05/fig05c_plot_regional_carrier_heatmap.py)

[Return to the study overview](../README.md)
