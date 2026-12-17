# Genetic diversity

Singleton burden and demographic history use separate inputs. See the [MSMC2 design and provenance](02_msmc2/README.md).

### 01  Singleton burden

- [01_classify_singleton_panel_snps_and_indels.sh](01_singleton_burden/01_classify_singleton_panel_snps_and_indels.sh)
- [02_count_per_sample_singletons_plink2.sh](01_singleton_burden/02_count_per_sample_singletons_plink2.sh)

### 02  MSMC2

- [01_prepare_multihetsep_by_population_pair.sh](02_msmc2/01_prepare_multihetsep_by_population_pair.sh)
- [02_estimate_within_population_coalescence.sh](02_msmc2/02_estimate_within_population_coalescence.sh)
- [03_estimate_pairwise_cross_coalescence.sh](02_msmc2/03_estimate_pairwise_cross_coalescence.sh)
- [04_combine_cross_coalescence_rates.sh](02_msmc2/04_combine_cross_coalescence_rates.sh)

[Return to the study overview](../README.md)
