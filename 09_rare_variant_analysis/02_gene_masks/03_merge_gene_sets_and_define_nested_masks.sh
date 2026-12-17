#!/usr/bin/env bash
# Merge gene sets and define nested masks

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

# INPUT / OUTPUT DIR

# chr1-22 的 annotation / set-list 所在目录
# 例如：
# chr1.regenie.annotation.txt
# chr1.regenie.setlist.txt
# chr22.regenie.annotation.txt
# chr22.regenie.setlist.txt

DIR=${WORK}/regenie_annotation

# 最终输出目录

FINAL=${WORK}/regenie_gene_files

mkdir -p "${FINAL}"

# FINAL OUTPUT FILES

ANNOTATION=${FINAL}/regenie.annotation.txt

SETLIST=${FINAL}/regenie.setlist.txt

MASK=${FINAL}/regenie.masks.txt

# 删除旧文件，避免重复追加

rm -f \
    "${ANNOTATION}" \
    "${SETLIST}" \
    "${MASK}"

echo "============================================================"
echo "Merge REGENIE gene-based files"
echo "============================================================"

echo "Input directory : ${DIR}"
echo "Output directory: ${FINAL}"

echo "START: $(date)"
echo "============================================================"

# STEP 1
# Check chr1-22 input files

echo ""
echo "Checking chr1-22 input files..."

for CHR in {1..22}
do

    ANNO_CHR=${DIR}/chr${CHR}.regenie.annotation.txt
    SET_CHR=${DIR}/chr${CHR}.regenie.setlist.txt

    if [ ! -f "${ANNO_CHR}" ]; then

        echo ""
        echo "ERROR: missing annotation file:"
        echo "${ANNO_CHR}"

        exit 1

    fi

    if [ ! -f "${SET_CHR}" ]; then

        echo ""
        echo "ERROR: missing set-list file:"
        echo "${SET_CHR}"

        exit 1

    fi

    echo "chr${CHR}: OK"

done

# STEP 2
# Merge annotation files

echo ""
echo "============================================================"
echo "Merging annotation files"
echo "============================================================"

for CHR in {1..22}
do

    cat \
        "${DIR}/chr${CHR}.regenie.annotation.txt" \
        >> "${ANNOTATION}"

done

echo "Annotation merge finished."

# STEP 3
# Merge set-list files

echo ""
echo "============================================================"
echo "Merging set-list files"
echo "============================================================"

for CHR in {1..22}
do

    cat \
        "${DIR}/chr${CHR}.regenie.setlist.txt" \
        >> "${SETLIST}"

done

echo "Set-list merge finished."

# STEP 4
# Generate mask definition file
# Current annotation categories:
# LoF
# missense
# inframe
# splice_region
# synonymous
# synonymous is kept in annotation for QC/reference,
# but is NOT included in the main damaging masks.

echo ""
echo "============================================================"
echo "Generating mask definition"
echo "============================================================"

cat > "${MASK}" <<EOF
LoF	LoF
LoF_missense	LoF,missense
Protein_altering	LoF,missense,inframe
Protein_altering_splice	LoF,missense,inframe,splice_region
EOF

# STEP 5
# QC: annotation file

echo ""
echo "============================================================"
echo "QC: annotation file"
echo "============================================================"

N_ANNO=$(wc -l < "${ANNOTATION}")

echo "Annotation:"
echo "${ANNOTATION}"

echo ""
echo "Total annotation lines:"
echo "${N_ANNO}"

# Unique genes in annotation

N_ANNO_GENES=$(
    awk '{print $2}' "${ANNOTATION}" \
    | sort -u \
    | wc -l
)

echo ""
echo "Unique genes in annotation:"
echo "${N_ANNO_GENES}"

# Unique variants in annotation
# One variant may appear multiple times if it maps to
# multiple genes, therefore this number can be smaller
# than annotation line count.

N_ANNO_VARIANTS=$(
    awk '{print $1}' "${ANNOTATION}" \
    | sort -u \
    | wc -l
)

echo ""
echo "Unique variants in annotation:"
echo "${N_ANNO_VARIANTS}"

# Annotation categories

echo ""
echo "Annotation categories:"
echo ""

awk '
{
    n[$3]++
}
END {
    for (x in n)
        print x, n[x]
}
' "${ANNOTATION}" \
| sort

# STEP 6
# QC: duplicated annotation rows

echo ""
echo "============================================================"
echo "QC: duplicated annotation rows"
echo "============================================================"

N_DUP_ANNO=$(
    sort "${ANNOTATION}" \
    | uniq -d \
    | wc -l
)

echo "Duplicated complete annotation rows:"
echo "${N_DUP_ANNO}"

if [ "${N_DUP_ANNO}" -ne 0 ]; then

    echo ""
    echo "WARNING:"
    echo "Duplicated annotation rows detected."
    echo ""
    echo "First 20 duplicates:"
    echo ""

    sort "${ANNOTATION}" \
        | uniq -d \
        | head -20

fi

# STEP 7
# QC: set-list

echo ""
echo "============================================================"
echo "QC: set-list"
echo "============================================================"

N_SET=$(wc -l < "${SETLIST}")

echo "Set-list:"
echo "${SETLIST}"

echo ""
echo "Total gene/set lines:"
echo "${N_SET}"

# Duplicate gene/set names

N_DUP_SET=$(
    awk '{print $1}' "${SETLIST}" \
    | sort \
    | uniq -d \
    | wc -l
)

echo ""
echo "Duplicated gene/set names:"
echo "${N_DUP_SET}"

if [ "${N_DUP_SET}" -ne 0 ]; then

    echo ""
    echo "WARNING:"
    echo "Duplicate set names detected."
    echo ""
    echo "First 20:"
    echo ""

    awk '{print $1}' "${SETLIST}" \
        | sort \
        | uniq -d \
        | head -20

fi

# STEP 8
# QC: annotation genes vs set-list genes

echo ""
echo "============================================================"
echo "QC: annotation vs set-list"
echo "============================================================"

ANNO_GENE_TMP=${FINAL}/annotation.genes.tmp
SET_GENE_TMP=${FINAL}/setlist.genes.tmp

awk '{print $2}' "${ANNOTATION}" \
    | sort -u \
    > "${ANNO_GENE_TMP}"

awk '{print $1}' "${SETLIST}" \
    | sort -u \
    > "${SET_GENE_TMP}"

ONLY_ANNO=$(
    comm -23 "${ANNO_GENE_TMP}" "${SET_GENE_TMP}" \
    | wc -l
)

ONLY_SET=$(
    comm -13 "${ANNO_GENE_TMP}" "${SET_GENE_TMP}" \
    | wc -l
)

echo "Genes only in annotation : ${ONLY_ANNO}"
echo "Genes only in set-list   : ${ONLY_SET}"

if [ "${ONLY_ANNO}" -ne 0 ]; then

    echo ""
    echo "First genes only in annotation:"
    echo ""

    comm -23 \
        "${ANNO_GENE_TMP}" \
        "${SET_GENE_TMP}" \
    | head -20

fi

if [ "${ONLY_SET}" -ne 0 ]; then

    echo ""
    echo "First genes only in set-list:"
    echo ""

    comm -13 \
        "${ANNO_GENE_TMP}" \
        "${SET_GENE_TMP}" \
    | head -20

fi

rm -f \
    "${ANNO_GENE_TMP}" \
    "${SET_GENE_TMP}"

# STEP 9
# Display mask definition

echo ""
echo "============================================================"
echo "MASK DEFINITIONS"
echo "============================================================"

cat "${MASK}"

# FINAL

echo ""
echo "============================================================"
echo "FINAL REGENIE FILES"
echo "============================================================"

echo ""
echo "1. Annotation:"
echo "${ANNOTATION}"

echo ""
echo "2. Set-list:"
echo "${SETLIST}"

echo ""
echo "3. Mask definition:"
echo "${MASK}"

echo ""
echo "------------------------------------------------------------"
echo "SUMMARY"
echo "------------------------------------------------------------"

echo "Annotation lines : ${N_ANNO}"
echo "Unique variants  : ${N_ANNO_VARIANTS}"
echo "Annotation genes : ${N_ANNO_GENES}"
echo "Set-list lines   : ${N_SET}"
echo "Duplicate anno   : ${N_DUP_ANNO}"
echo "Duplicate sets   : ${N_DUP_SET}"
echo "Anno-only genes  : ${ONLY_ANNO}"
echo "Set-only genes   : ${ONLY_SET}"

echo ""
echo "Finished:"
date

echo "============================================================"
echo "DONE"
echo "============================================================"
