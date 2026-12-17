#!/usr/bin/env bash
# Test binary gene masks by partition

set -euo pipefail

WORK=./rare_analysis

REGENIE=regenie

PART=${PART:?ERROR: PART not specified}
[[ "$PART" =~ ^(0[1-9]|[12][0-9]|3[0-2])$ ]] || { echo "Expected PART 01 to 32" >&2; exit 1; }
# Genotype

GENO=${WORK}/batch_variant_QC_strict/batch_clean/rare_burden_strict_batchclean

# phenotype / covariate / sample

PHENO=${WORK}/input/pheno_BT.tsv
COVAR=${WORK}/input/covariates_with_pcs.tsv

KEEP=${WORK}/step1_model/analysis_samples.keep

# Step1 prediction

PRED=${WORK}/regenie_step1_BT/step1_BT_pred.list

# Gene files

ANNO=${WORK}/batch_variant_QC_strict/batch_clean/regenie.annotation.txt

GENE_PART=${WORK}/batch_variant_QC_strict/batch_clean/gene_parts/part_${PART}.txt

SETLIST=${WORK}/batch_variant_QC_strict/batch_clean/regenie.setlist.txt

MASK=${WORK}/batch_variant_QC_strict/batch_clean/regenie.masks.txt

# Output

OUTDIR=${WORK}/regenie_step2_BT_strict_clean

mkdir -p "${OUTDIR}"

OUT=${OUTDIR}/rare_BT_part${PART}

# Run

test -s "$PRED"
test -s "$GENE_PART"

"${REGENIE}" \
    --step 2 \
    --pgen "${GENO}" \
    --keep "${KEEP}" \
    --phenoFile "${PHENO}" \
    --covarFile "${COVAR}" \
    --catCovarList sex,Smoke_current,Drink_current \
    --bt \
    --firth \
    --approx \
    --pThresh 0.01 \
    --pred "${PRED}" \
    --anno-file "${ANNO}" \
    --set-list "${SETLIST}" \
    --extract-sets "${GENE_PART}" \
    --mask-def "${MASK}" \
    --aaf-bins 0.0001,0.001,0.01 \
    --vc-tests skato,acato-full \
    --vc-maxAAF 0.01 \
    --vc-MACthr 10 \
    --bsize 200 \
    --threads 2 \
    --gz \
    --out "${OUT}"
