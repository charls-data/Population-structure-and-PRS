#!/usr/bin/env bash
# Generate chromosome annotation jobs

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

BCFTOOLS=bcftools

SNPEFF_JAR=tools/snpEff.jar

# 例如：
# GRCh38.105
SNPEFF_DB=GRCh38.99

# PATH

INPUT_DIR=${WORK}/rare_AF1_stable

OUT_DIR=${WORK}/regenie_annotation

SCRIPT_DIR=${WORK}/scripts

PARSER=01_parse_snpeff_for_regenie.py

mkdir -p \
    "${OUT_DIR}" \
    "${SCRIPT_DIR}"

# Generate chr1-22 scripts

for CHR in {1..22}
do

SCRIPT=${SCRIPT_DIR}/annotate_rare_chr${CHR}.sh

cat > "${SCRIPT}" <<EOF
#!/bin/bash
set -euo pipefail

CHR=${CHR}

WORK="${WORK}"

BCFTOOLS="${BCFTOOLS}"

SNPEFF_JAR="${SNPEFF_JAR}"

SNPEFF_DB="${SNPEFF_DB}"

INPUT_DIR="\${WORK}/rare_AF1_stable"

OUT_DIR="\${WORK}/regenie_annotation"

PARSER="01_parse_snpeff_for_regenie.py"

mkdir -p "\${OUT_DIR}"

# INPUT

IN=\${INPUT_DIR}/chr\${CHR}.AF1.primary.vcf.gz

# OUTPUT

SITES=\${OUT_DIR}/chr\${CHR}.AF1.sites.vcf.gz

ANN_VCF=\${OUT_DIR}/chr\${CHR}.AF1.snpeff.vcf.gz

ANNO=\${OUT_DIR}/chr\${CHR}.regenie.annotation.txt

SETLIST=\${OUT_DIR}/chr\${CHR}.regenie.setlist.txt

echo "============================================================"
echo "chr\${CHR} rare variant functional annotation"
echo "============================================================"

echo "Input: \${IN}"

echo "START: \$(date)"

# CHECK INPUT

if [ ! -f "\${IN}" ]; then

    echo "ERROR: input VCF missing:"
    echo "\${IN}"

    exit 1
fi

# IMPORTANT:
# REGENIE annotation variant IDs must match genotype IDs.
# Stop if any ID is missing.

N_MISSING_ID=\$(
    "\${BCFTOOLS}" query \
        -f '%ID\\n' \
        "\${IN}" \
    | awk '\$1=="." || \$1=="" {n++} END{print n+0}'
)

echo "Missing variant IDs: \${N_MISSING_ID}"

if [ "\${N_MISSING_ID}" -ne 0 ]; then

    echo ""
    echo "ERROR:"
    echo "VCF contains missing variant IDs."
    echo "Do NOT continue because annotation IDs must match PGEN IDs."

    exit 1
fi

# STEP 1
# Remove genotype/sample columns before annotation.
# SnpEff only needs variant sites.

echo ""
echo "Creating sites-only VCF..."

"\${BCFTOOLS}" view \
    -G \
    -Oz \
    --threads 4 \
    -o "\${SITES}" \
    "\${IN}"

"\${BCFTOOLS}" index \
    -f \
    "\${SITES}"

# STEP 2
# SnpEff annotation

echo ""
echo "Running SnpEff..."

java -Xmx24g \
    -jar "\${SNPEFF_JAR}" \
    -noStats \
    -noLog \
    "\${SNPEFF_DB}" \
    "\${SITES}" \
| bgzip -@ 4 -c \
> "\${ANN_VCF}"

tabix -f -p vcf "\${ANN_VCF}"

# STEP 3
# Convert SnpEff ANN -> REGENIE files

echo ""
echo "Generating REGENIE annotation/set-list..."

python3 "\${PARSER}" \
    "\${ANN_VCF}" \
    "\${ANNO}" \
    "\${SETLIST}"

# QC

echo ""
echo "Annotation lines:"
wc -l "\${ANNO}"

echo ""
echo "Genes:"
wc -l "\${SETLIST}"

echo ""
echo "Annotation categories:"

awk '{n[\$3]++} END{for(x in n) print x,n[x]}' \
    "\${ANNO}" \
| sort

echo ""
echo "============================================================"
echo "chr\${CHR} DONE"
echo "============================================================"

date

EOF

chmod +x "${SCRIPT}"

echo "Generated: ${SCRIPT}"

done

echo ""
echo "Generated chr1-22 annotation scripts."
