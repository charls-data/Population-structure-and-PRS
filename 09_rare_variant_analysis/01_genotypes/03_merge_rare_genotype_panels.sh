#!/usr/bin/env bash
# Merge rare genotype panels

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

PLINK2=plink2

# INPUT
# chr1.AF1.primary.pgen
# chr1.AF1.primary.pvar
# chr1.AF1.primary.psam
# chr22.AF1.primary.*

PGEN_DIR=${WORK}/rare_AF1_pgen

# OUTPUT

OUTDIR=${WORK}/rare_AF1_merged

mkdir -p "${OUTDIR}"

LIST=${OUTDIR}/AF1_pmerge.list

FINAL=${OUTDIR}/rare_AF1_all

echo "============================================================"
echo "Merge chr1-22 AF1 PGEN"
echo "============================================================"

echo "INPUT : ${PGEN_DIR}"
echo "OUTPUT: ${FINAL}"

echo "START : $(date)"
echo "HOST  : $(hostname)"

echo "============================================================"

# STEP 1
# Check input files

rm -f "${LIST}"

REFERENCE_SAMPLE_LIST=${OUTDIR}/reference.samples.sorted.tmp

TOTAL_VARIANTS=0

for CHR in {1..22}
do

    PREFIX=${PGEN_DIR}/chr${CHR}.AF1.primary

    echo ""
    echo "Checking chr${CHR} ..."

    # Required files

    for EXT in pgen pvar psam
    do

        if [ ! -f "${PREFIX}.${EXT}" ]; then

            echo ""
            echo "ERROR: missing file:"
            echo "${PREFIX}.${EXT}"

            exit 1
        fi

    done

    # Sample list

    SAMPLE_TMP=${OUTDIR}/chr${CHR}.samples.sorted.tmp

    awk '
        !/^#/ && NF>=2 {
            print $1 "\t" $2
        }
    ' "${PREFIX}.psam" \
    | sort -u \
    > "${SAMPLE_TMP}"

    N_SAMPLE=$(wc -l < "${SAMPLE_TMP}")

    echo "Samples : ${N_SAMPLE}"

    # Duplicate samples

    N_RAW_SAMPLE=$(
        awk '
            !/^#/ && NF>=2 {
                n++
            }
            END {
                print n+0
            }
        ' "${PREFIX}.psam"
    )

    if [ "${N_SAMPLE}" -ne "${N_RAW_SAMPLE}" ]; then

        echo ""
        echo "ERROR:"
        echo "Duplicate FID/IID detected on chr${CHR}."

        exit 1
    fi

    # chr1 becomes reference sample set

    if [ "${CHR}" -eq 1 ]; then

        cp "${SAMPLE_TMP}" "${REFERENCE_SAMPLE_LIST}"

        N_REFERENCE_SAMPLE=${N_SAMPLE}

    else

        if ! cmp -s \
            "${REFERENCE_SAMPLE_LIST}" \
            "${SAMPLE_TMP}"
        then

            echo ""
            echo "ERROR:"
            echo "Sample set on chr${CHR} differs from chr1."

            echo ""
            echo "chr1 only:"
            comm -23 \
                "${REFERENCE_SAMPLE_LIST}" \
                "${SAMPLE_TMP}" \
            | head -20

            echo ""
            echo "chr${CHR} only:"
            comm -13 \
                "${REFERENCE_SAMPLE_LIST}" \
                "${SAMPLE_TMP}" \
            | head -20

            exit 1
        fi

    fi

    rm -f "${SAMPLE_TMP}"

    # Variant count

    N_VARIANT=$(
        awk '
            !/^#/ {
                n++
            }
            END {
                print n+0
            }
        ' "${PREFIX}.pvar"
    )

    echo "Variants: ${N_VARIANT}"

    TOTAL_VARIANTS=$((TOTAL_VARIANTS + N_VARIANT))

    # Add prefix to pmerge list
    # One prefix per line.
    # PLINK2 interprets this as:
    # prefix.pgen
    # prefix.pvar
    # prefix.psam

    echo "${PREFIX}" >> "${LIST}"

done

rm -f "${REFERENCE_SAMPLE_LIST}"

echo ""
echo "============================================================"
echo "INPUT SUMMARY"
echo "============================================================"

echo "Samples               : ${N_REFERENCE_SAMPLE}"
echo "Total input variants  : ${TOTAL_VARIANTS}"

echo ""
echo "Merge list:"
cat "${LIST}"

# STEP 2
# Merge chr1-22

echo ""
echo "============================================================"
echo "MERGING chr1-22"
echo "============================================================"

rm -f \
    "${FINAL}.pgen" \
    "${FINAL}.pvar" \
    "${FINAL}.psam" \
    "${FINAL}.log"

"${PLINK2}" \
    --pmerge-list "${LIST}" \
    --make-pgen \
    --sort-vars \
    --threads 16 \
    --memory 60000 \
    --out "${FINAL}"

# STEP 3
# Final QC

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
echo "FINAL QC"
echo "============================================================"

echo "Input samples       : ${N_REFERENCE_SAMPLE}"
echo "Merged samples      : ${N_FINAL_SAMPLE}"

echo ""
echo "Input variants      : ${TOTAL_VARIANTS}"
echo "Merged variants     : ${N_FINAL_VARIANT}"

if [ "${N_FINAL_SAMPLE}" -ne "${N_REFERENCE_SAMPLE}" ]; then

    echo ""
    echo "ERROR:"
    echo "Sample count changed during merge."

    exit 1
fi

if [ "${N_FINAL_VARIANT}" -ne "${TOTAL_VARIANTS}" ]; then

    echo ""
    echo "ERROR:"
    echo "Variant count changed during merge."

    exit 1
fi

echo ""
echo "============================================================"
echo "SUCCESS"
echo "============================================================"

echo ""
echo "Merged PGEN:"
echo "${FINAL}.pgen"

echo ""
echo "Merged PVAR:"
echo "${FINAL}.pvar"

echo ""
echo "Merged PSAM:"
echo "${FINAL}.psam"

echo ""
echo "IMPORTANT:"
echo "Sample identifier table:"
echo "${FINAL}.psam"

echo ""
echo "DO NOT change sample order or sample count."

echo ""
echo "Finished:"
date
