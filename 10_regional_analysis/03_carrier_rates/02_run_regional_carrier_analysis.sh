#!/usr/bin/env bash
# Run regional carrier analysis

python 01_estimate_regional_carrier_rates_and_permute.py inspect \
    --metadata cohort_metadata.csv \
    --province-col birthprov --ethnicity-col ethnicity

python 01_estimate_regional_carrier_rates_and_permute.py prepare \
    --work ./rare_analysis --threads 8 \
    --keep ./rare_analysis/step1_model/analysis_samples.keep

python 01_estimate_regional_carrier_rates_and_permute.py analyze \
    --work ./rare_analysis \
    --metadata cohort_metadata.csv \
    --iid-col IID \
    --province-col birthprov \
    --ethnicity-col ethnicity \
    --grouping both \
    --min-carriers 50 \
    --permutations 10000
