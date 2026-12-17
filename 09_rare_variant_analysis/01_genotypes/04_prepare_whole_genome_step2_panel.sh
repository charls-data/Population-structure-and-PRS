#!/usr/bin/env bash
# Prepare whole genome step2 panel

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

PLINK2=plink2

# INPUT 1
# Merged AF<1% PGEN
# IMPORTANT:
# rare_AF1_all.psam must already have corrected sample IDs.

AF1_PREFIX=${WORK}/rare_AF1_merged/rare_AF1_all

# INPUT 2
# Step1 genotype
# Used to define the EXACT analysis sample set.

STEP1_PREFIX=${WORK}/step1_model/step1_predictors

# INPUT 3
# Whole-genome REGENIE files

GENE_DIR=${WORK}/regenie_gene_files

ANNOTATION=${GENE_DIR}/regenie.annotation.txt

SETLIST=${GENE_DIR}/regenie.setlist.txt

MASK=${GENE_DIR}/regenie.masks.txt

# OUTPUT

OUTDIR=${WORK}/step2_genotype

mkdir -p "${OUTDIR}"

KEEP=${OUTDIR}/step1_samples.keep

ANNOTATION_IDS=${OUTDIR}/annotation_variants.ids

FINAL=${OUTDIR}/rare_burden_all

SUMMARY=${OUTDIR}/rare_burden_all.summary.tsv

echo "============================================================"
echo "Prepare REGENIE Step2 whole-genome genotype"
echo "============================================================"

echo "Merged AF1 : ${AF1_PREFIX}"
echo "Step1      : ${STEP1_PREFIX}"
echo "Annotation : ${ANNOTATION}"
echo "Output     : ${FINAL}"

echo "START      : $(date)"
echo "HOST       : $(hostname)"

echo "============================================================"

# STEP 0
# Check inputs

for EXT in pgen pvar psam
do

    if [ ! -f "${AF1_PREFIX}.${EXT}" ]; then

        echo ""
        echo "ERROR: missing:"
        echo "${AF1_PREFIX}.${EXT}"

        exit 1
    fi

done

for FILE in \
    "${STEP1_PREFIX}.fam" \
    "${ANNOTATION}" \
    "${SETLIST}" \
    "${MASK}"
do

    if [ ! -f "${FILE}" ]; then

        echo ""
        echo "ERROR: missing:"
        echo "${FILE}"

        exit 1
    fi

done

# STEP 1
# Build Step1 sample list

echo ""
echo "============================================================"
echo "STEP 1: build Step1 sample list"
echo "============================================================"

awk '
    BEGIN {
        OFS="\t"
    }

    NF>=2 {
        print $1,$2
    }
' "${STEP1_PREFIX}.fam" \
> "${KEEP}"

N_STEP1_SAMPLE=$(
    awk '
        NF>=2 {
            n++
        }
        END {
            print n+0
        }
    ' "${KEEP}"
)

N_STEP1_UNIQUE=$(
    sort -u "${KEEP}" \
    | wc -l
)

echo "Step1 samples        : ${N_STEP1_SAMPLE}"
echo "Unique Step1 samples : ${N_STEP1_UNIQUE}"

if [ "${N_STEP1_SAMPLE}" -ne "${N_STEP1_UNIQUE}" ]; then

    echo ""
    echo "ERROR:"
    echo "Duplicated FID/IID in Step1 FAM."

    exit 1
fi

# STEP 2
# Check merged AF1 sample IDs

echo ""
echo "============================================================"
echo "STEP 2: check corrected AF1 sample IDs"
echo "============================================================"

AF1_SAMPLE_LIST=${OUTDIR}/AF1_samples.sorted.tmp

STEP1_SAMPLE_SORTED=${OUTDIR}/step1_samples.sorted.tmp

awk '
    BEGIN {
        OFS="\t"
    }

    !/^#/ && NF>=2 {
        print $1,$2
    }
' "${AF1_PREFIX}.psam" \
| sort -u \
> "${AF1_SAMPLE_LIST}"

sort -u "${KEEP}" \
> "${STEP1_SAMPLE_SORTED}"

N_AF1_SAMPLE=$(wc -l < "${AF1_SAMPLE_LIST}")

echo "AF1 samples   : ${N_AF1_SAMPLE}"
echo "Step1 samples : ${N_STEP1_SAMPLE}"

# Every Step1 sample MUST exist in AF1.
# AF1 may contain extra samples; that is fine.

MISSING_STEP1=$(
    comm -23 \
        "${STEP1_SAMPLE_SORTED}" \
        "${AF1_SAMPLE_LIST}" \
    | wc -l
)

echo "Step1 samples missing from AF1: ${MISSING_STEP1}"

if [ "${MISSING_STEP1}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "Sample ID correction is not complete."

    echo ""
    echo "First Step1 samples not found in AF1:"
    echo ""

    comm -23 \
        "${STEP1_SAMPLE_SORTED}" \
        "${AF1_SAMPLE_LIST}" \
    | head -30

    exit 1
fi

echo "All Step1 samples found in AF1: YES"

# STEP 3
# Build annotation variant ID list

echo ""
echo "============================================================"
echo "STEP 3: annotation variant IDs"
echo "============================================================"

awk '
    NF>=1 {
        print $1
    }
' "${ANNOTATION}" \
| sort -u \
> "${ANNOTATION_IDS}"

N_ANNOTATION_VARIANTS=$(wc -l < "${ANNOTATION_IDS}")

echo "Unique annotation variants:"
echo "${N_ANNOTATION_VARIANTS}"

# STEP 4
# Check annotation variants exist in merged AF1 PVAR
# This avoids discovering an ID mismatch after PLINK finishes.

echo ""
echo "============================================================"
echo "STEP 4: check annotation/PGEN variant IDs"
echo "============================================================"

AF1_VARIANT_IDS=${OUTDIR}/AF1_variant_ids.sorted.tmp

awk '
    !/^#/ && NF>=3 {
        print $3
    }
' "${AF1_PREFIX}.pvar" \
| sort -u \
> "${AF1_VARIANT_IDS}"

MISSING_VARIANTS=$(
    comm -23 \
        "${ANNOTATION_IDS}" \
        "${AF1_VARIANT_IDS}" \
    | wc -l
)

echo "Annotation variants missing from AF1: ${MISSING_VARIANTS}"

if [ "${MISSING_VARIANTS}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "Some annotation variants are absent from merged AF1 PGEN."

    echo ""
    echo "First missing IDs:"
    echo ""

    comm -23 \
        "${ANNOTATION_IDS}" \
        "${AF1_VARIANT_IDS}" \
    | head -30

    exit 1
fi

echo "All annotation variants found in AF1: YES"

rm -f "${AF1_VARIANT_IDS}"

# STEP 5
# Create FINAL Step2 genotype:
# Samples:
# exactly Step1 sample set
# Variants:
# exactly annotation variants

echo ""
echo "============================================================"
echo "STEP 5: create final Step2 PGEN"
echo "============================================================"

rm -f \
    "${FINAL}.pgen" \
    "${FINAL}.pvar" \
    "${FINAL}.psam" \
    "${FINAL}.log"

"${PLINK2}" \
    --pfile "${AF1_PREFIX}" \
    --keep "${KEEP}" \
    --extract "${ANNOTATION_IDS}" \
    --make-pgen \
    --sort-vars \
    --threads 8 \
    --memory 60000 \
    --out "${FINAL}"

# STEP 6
# Final counts

N_FINAL_SAMPLE=$(
    awk '
        !/^#/ && NF>=2 {
            n++
        }
        END {
            print n+0
        }
    ' "${FINAL}.psam"
)

N_FINAL_VARIANT=$(
    awk '
        !/^#/ {
            n++
        }
        END {
            print n+0
        }
    ' "${FINAL}.pvar"
)

echo ""
echo "============================================================"
echo "FINAL COUNTS"
echo "============================================================"

echo "Step1 samples        : ${N_STEP1_SAMPLE}"
echo "Step2 samples        : ${N_FINAL_SAMPLE}"

echo ""
echo "Annotation variants  : ${N_ANNOTATION_VARIANTS}"
echo "Step2 variants       : ${N_FINAL_VARIANT}"

if [ "${N_FINAL_SAMPLE}" -ne "${N_STEP1_SAMPLE}" ]; then

    echo ""
    echo "ERROR:"
    echo "Final Step2 sample count != Step1."

    exit 1
fi

if [ "${N_FINAL_VARIANT}" -ne "${N_ANNOTATION_VARIANTS}" ]; then

    echo ""
    echo "ERROR:"
    echo "Final Step2 variant count != annotation."

    exit 1
fi

# STEP 7
# Exact final sample ID check

FINAL_SAMPLE_SORTED=${OUTDIR}/final_samples.sorted.tmp

awk '
    BEGIN {
        OFS="\t"
    }

    !/^#/ && NF>=2 {
        print $1,$2
    }
' "${FINAL}.psam" \
| sort -u \
> "${FINAL_SAMPLE_SORTED}"

if ! cmp -s \
    "${STEP1_SAMPLE_SORTED}" \
    "${FINAL_SAMPLE_SORTED}"
then

    echo ""
    echo "ERROR:"
    echo "Final Step2 samples differ from Step1."

    echo ""
    echo "Step1 only:"
    comm -23 \
        "${STEP1_SAMPLE_SORTED}" \
        "${FINAL_SAMPLE_SORTED}" \
    | head -20

    echo ""
    echo "Step2 only:"
    comm -13 \
        "${STEP1_SAMPLE_SORTED}" \
        "${FINAL_SAMPLE_SORTED}" \
    | head -20

    exit 1
fi

echo "Final sample IDs     : EXACT MATCH"

# STEP 8
# Exact final variant ID check

FINAL_VARIANT_IDS=${OUTDIR}/final_variant_ids.sorted.tmp

awk '
    !/^#/ && NF>=3 {
        print $3
    }
' "${FINAL}.pvar" \
| sort -u \
> "${FINAL_VARIANT_IDS}"

if ! cmp -s \
    "${ANNOTATION_IDS}" \
    "${FINAL_VARIANT_IDS}"
then

    echo ""
    echo "ERROR:"
    echo "Final Step2 variant IDs differ from annotation."

    exit 1
fi

echo "Final variant IDs    : EXACT MATCH"

# STEP 9
# Summary

{
    echo -e "METRIC\tVALUE"

    echo -e "AF1_INPUT_SAMPLES\t${N_AF1_SAMPLE}"

    echo -e "STEP1_SAMPLES\t${N_STEP1_SAMPLE}"

    echo -e "STEP2_SAMPLES\t${N_FINAL_SAMPLE}"

    echo -e "ANNOTATION_VARIANTS\t${N_ANNOTATION_VARIANTS}"

    echo -e "STEP2_VARIANTS\t${N_FINAL_VARIANT}"

    echo -e "SAMPLE_ID_MATCH\tYES"

    echo -e "VARIANT_ID_MATCH\tYES"

} > "${SUMMARY}"

# Cleanup

rm -f \
    "${AF1_SAMPLE_LIST}" \
    "${STEP1_SAMPLE_SORTED}" \
    "${FINAL_SAMPLE_SORTED}" \
    "${FINAL_VARIANT_IDS}"

# DONE

echo ""
echo "============================================================"
echo "FINAL STEP2 GENOTYPE"
echo "============================================================"

echo ""
cat "${SUMMARY}"

echo ""
echo "PGEN:"
echo "${FINAL}.pgen"

echo ""
echo "PVAR:"
echo "${FINAL}.pvar"

echo ""
echo "PSAM:"
echo "${FINAL}.psam"

echo ""
echo "Finished:"
date

echo "============================================================"
echo "SUCCESS"
echo "============================================================"
