#!/usr/bin/env bash
# Fit quantitative null models

set -euo pipefail

WORK=./rare_analysis

REGENIE=regenie

GENO=${WORK}/step1_model/step1_predictors

KEEP=${WORK}/step1_model/analysis_samples.keep

PHENO=${WORK}/input/quantitative_traits.tsv
COVAR=${WORK}/input/covariates_with_pcs.tsv

OUTDIR=${WORK}/regenie_step1_QT
TMPDIR=${OUTDIR}/tmp

mkdir -p "${OUTDIR}" "${TMPDIR}"

OUT=${OUTDIR}/step1_QT

"${REGENIE}" \
    --step 1 \
    --bed "${GENO}" \
    --keep "${KEEP}" \
    --phenoFile "${PHENO}" \
    --covarFile "${COVAR}" \
    --catCovarList sex,Smoke_current,Drink_current \
    --qt \
    --bsize 1000 \
    --threads 16 \
    --lowmem \
    --lowmem-prefix "${TMPDIR}/QT_l0" \
    --out "${OUT}"

echo ""
echo "Prediction list:"
echo "${OUT}_pred.list"

test -f "${OUT}_pred.list"
