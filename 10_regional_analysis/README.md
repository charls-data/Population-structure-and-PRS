# Regional comparisons

UA_h denotes hyperuricemia. Figure 3b uses the serum urate score. The TPMI gout score is a separate predictor evaluated against hyperuricemia. The hypertension and type 2 diabetes regional comparisons use TPMI LDpred2 scores. Keep sample membership and individual scores in the controlled environment.

For carrier analyses, provide `CHARLS_province_to_region5.tsv` next to the Python script or specify a mapping file with `--region-map`. Run the shell example from a separate working copy in the approved data environment.

### 01  Polygenic scores

- [01_standardize_scores_and_summarize_regions.py](01_polygenic_scores/01_standardize_scores_and_summarize_regions.py)
- [02_compare_regional_and_national_prs_percentiles.R](01_polygenic_scores/02_compare_regional_and_national_prs_percentiles.R)

### 02  Urate loci

- [01_match_samples_and_compute_regional_allele_frequencies.py](02_urate_loci/01_match_samples_and_compute_regional_allele_frequencies.py)

### 03  Carrier rates

- [01_estimate_regional_carrier_rates_and_permute.py](03_carrier_rates/01_estimate_regional_carrier_rates_and_permute.py)
- [02_run_regional_carrier_analysis.sh](03_carrier_rates/02_run_regional_carrier_analysis.sh)

[Return to the study overview](../README.md)
