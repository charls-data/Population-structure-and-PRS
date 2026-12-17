#!/usr/bin/env bash
# Generate chromosome PGEN jobs

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

PLINK2=plink2

BCFTOOLS=bcftools

# INPUT
# chr1.AF1.primary.vcf.gz
# chr22.AF1.primary.vcf.gz

VCF_DIR=${WORK}/rare_AF1_stable

# OUTPUT

OUT_DIR=${WORK}/rare_AF1_pgen

SCRIPT_DIR=${WORK}/scripts

mkdir -p \
    "${OUT_DIR}" \
    "${SCRIPT_DIR}"

# Generate chr1 - chr22 scripts

for CHR in {1..22}
do

SCRIPT=${SCRIPT_DIR}/convert_rare_pgen_chr${CHR}.sh

cat > "${SCRIPT}" <<EOF
#!/bin/bash
set -euo pipefail

# CHROMOSOME

CHR=${CHR}

# SETTINGS

WORK="${WORK}"

PLINK2="${PLINK2}"

BCFTOOLS="${BCFTOOLS}"

VCF_DIR="\${WORK}/rare_AF1_stable"

OUT_DIR="\${WORK}/rare_AF1_pgen"

mkdir -p "\${OUT_DIR}"

# INPUT / OUTPUT

IN=\${VCF_DIR}/chr\${CHR}.AF1.primary.vcf.gz

OUT=\${OUT_DIR}/chr\${CHR}.AF1.primary

echo "============================================================"
echo "Convert rare VCF -> PLINK2 PGEN"
echo "============================================================"

echo "CHR    : chr\${CHR}"
echo "INPUT  : \${IN}"
echo "OUTPUT : \${OUT}"

echo "START  : \$(date)"
echo "HOST   : \$(hostname)"

echo "============================================================"

# Check software

if [ ! -x "\${PLINK2}" ]; then

    echo ""
    echo "ERROR: PLINK2 executable not found:"
    echo "\${PLINK2}"

    exit 1
fi

echo ""
echo "PLINK2 version:"

"\${PLINK2}" --version | head -1

# Check input

if [ ! -f "\${IN}" ]; then

    echo ""
    echo "ERROR: input VCF missing:"
    echo "\${IN}"

    exit 1
fi

# Input QC

echo ""
echo "============================================================"
echo "Input QC"
echo "============================================================"

N_VCF_SAMPLE=\$(
    "\${BCFTOOLS}" query -l "\${IN}" \
    | wc -l
)

N_VCF_VARIANT=\$(
    "\${BCFTOOLS}" view -H "\${IN}" \
    | wc -l
)

N_MISSING_ID=\$(
    "\${BCFTOOLS}" query \
        -f '%ID\\n' \
        "\${IN}" \
    | awk '\$1=="." || \$1=="" {n++} END{print n+0}'
)

N_DUP_ID=\$(
    "\${BCFTOOLS}" query \
        -f '%ID\\n' \
        "\${IN}" \
    | sort \
    | uniq -d \
    | wc -l
)

echo "VCF samples      : \${N_VCF_SAMPLE}"
echo "VCF variants     : \${N_VCF_VARIANT}"
echo "Missing IDs      : \${N_MISSING_ID}"
echo "Duplicated IDs   : \${N_DUP_ID}"

# Variant IDs are critical for:
# annotation.txt
# setlist.txt
# PGEN/PVAR
# They must match exactly.

if [ "\${N_MISSING_ID}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "Missing variant IDs detected."
    echo "Do not convert before fixing IDs."

    exit 1
fi

if [ "\${N_DUP_ID}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "Duplicated variant IDs detected."
    echo "Do not continue because REGENIE burden files"
    echo "depend on unique variant IDs."

    exit 1
fi

# Remove possible previous output

rm -f \
    "\${OUT}.pgen" \
    "\${OUT}.pvar" \
    "\${OUT}.psam" \
    "\${OUT}.log"

# Convert VCF -> PGEN
# --double-id:
# VCF contains one sample ID.
# Convert:
# sample123
# to:
# FID       IID
# sample123 sample123
# IMPORTANT:
# This assumes phenotype/covariate files also use FID=IID.
# PLINK2 preserves VCF REF allele information in PGEN/PVAR.

echo ""
echo "============================================================"
echo "VCF -> PGEN"
echo "============================================================"

"\${PLINK2}" \
    --vcf "\${IN}" \
    --double-id \
    --make-pgen \
    --threads 8 \
    --memory 12000 \
    --out "\${OUT}"

# Check output

for EXT in pgen pvar psam
do

    if [ ! -f "\${OUT}.\${EXT}" ]; then

        echo ""
        echo "ERROR: output missing:"
        echo "\${OUT}.\${EXT}"

        exit 1
    fi

done

# Count PVAR variants

N_PGEN_VARIANT=\$(
    awk '
        !/^#/ {
            n++
        }
        END {
            print n+0
        }
    ' "\${OUT}.pvar"
)

# Count PSAM samples

N_PGEN_SAMPLE=\$(
    awk '
        !/^#/ {
            n++
        }
        END {
            print n+0
        }
    ' "\${OUT}.psam"
)

# QC

echo ""
echo "============================================================"
echo "Conversion QC"
echo "============================================================"

echo "VCF variants  : \${N_VCF_VARIANT}"
echo "PGEN variants : \${N_PGEN_VARIANT}"

echo ""
echo "VCF samples   : \${N_VCF_SAMPLE}"
echo "PGEN samples  : \${N_PGEN_SAMPLE}"

if [ "\${N_VCF_VARIANT}" -ne "\${N_PGEN_VARIANT}" ]; then

    echo ""
    echo "ERROR:"
    echo "Variant count changed during conversion."

    exit 1
fi

if [ "\${N_VCF_SAMPLE}" -ne "\${N_PGEN_SAMPLE}" ]; then

    echo ""
    echo "ERROR:"
    echo "Sample count changed during conversion."

    exit 1
fi

# Verify variant IDs remain identical

VCF_ID_TMP=\${OUT}.vcf_ids.tmp

PVAR_ID_TMP=\${OUT}.pvar_ids.tmp

"\${BCFTOOLS}" query \
    -f '%ID\\n' \
    "\${IN}" \
> "\${VCF_ID_TMP}"

awk '
    !/^#/ {
        print \$3
    }
' "\${OUT}.pvar" \
> "\${PVAR_ID_TMP}"

N_ID_DIFF=\$(
    diff \
        "\${VCF_ID_TMP}" \
        "\${PVAR_ID_TMP}" \
    | wc -l || true
)

echo ""
echo "Variant ID differences: \${N_ID_DIFF}"

if [ "\${N_ID_DIFF}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "VCF and PVAR variant IDs/order differ."

    exit 1
fi

rm -f \
    "\${VCF_ID_TMP}" \
    "\${PVAR_ID_TMP}"

# Display PSAM

echo ""
echo "============================================================"
echo "First 5 PSAM lines"
echo "============================================================"

head -6 "\${OUT}.psam"

# Display PVAR

echo ""
echo "============================================================"
echo "First 5 variants"
echo "============================================================"

grep -v '^##' "\${OUT}.pvar" \
| head -6

# Final

echo ""
echo "============================================================"
echo "chr\${CHR} SUCCESS"
echo "============================================================"

echo ""
echo "PGEN:"
echo "\${OUT}.pgen"

echo ""
echo "PVAR:"
echo "\${OUT}.pvar"

echo ""
echo "PSAM:"
echo "\${OUT}.psam"

echo ""
echo "Variants : \${N_PGEN_VARIANT}"
echo "Samples  : \${N_PGEN_SAMPLE}"

echo ""
echo "Finished:"
date

echo "============================================================"

EOF

chmod +x "${SCRIPT}"

echo "Generated: ${SCRIPT}"

done

echo ""
echo "============================================================"
echo "DONE"
echo "============================================================"

echo ""
echo "Generated 22 scripts:"
echo ""

echo "${SCRIPT_DIR}/convert_rare_pgen_chr1.sh"
echo "..."
echo "${SCRIPT_DIR}/convert_rare_pgen_chr22.sh"
