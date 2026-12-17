#!/usr/bin/env bash
# Merge quantitative gene tests

set -euo pipefail

# SETTINGS

RESULT_DIR=./rare_analysis/regenie_step2_QT_strict_clean
MERGED_DIR=./rare_analysis/regenie_step2_QT_strict_clean_merged

N_PARTS=32

mkdir -p "${MERGED_DIR}"

MANIFEST=${MERGED_DIR}/merge_manifest.tsv

# Functions

read_file()
{
    local f="$1"

    if [[ "${f}" == *.gz ]]; then
        gzip -cd -- "${f}"
    else
        cat -- "${f}"
    fi
}

count_data_rows()
{
    local f="$1"

    read_file "${f}" | \
    awk '
        BEGIN {
            FS="[ \t]+"
        }

        NF==0 {
            next
        }

        /^#/ {
            next
        }

        $1=="CHROM" || $1=="#CHROM" {
            next
        }

        {
            n++
        }

        END {
            print n+0
        }
    '
}

strip_header()
{
    awk '
        BEGIN {
            FS="[ \t]+"
        }

        NF==0 {
            next
        }

        /^#/ {
            next
        }

        $1=="CHROM" || $1=="#CHROM" {
            next
        }

        {
            print
        }
    '
}

# STEP 1
# Build manifest

echo "============================================================"
echo "STEP 1: Find part result files"
echo "============================================================"

rm -f "${MANIFEST}"

find "${RESULT_DIR}" -maxdepth 1 -type f \
    \( -name "*.regenie" -o -name "*.regenie.gz" \) \
    -print0 \
| while IFS= read -r -d '' f
do

    b=$(basename "${f}")

    # Remove _part01 / _part_01 / _part1 etc.
    key=$(
        printf '%s\n' "${b}" \
        | sed -E 's/_part_?[0-9]+//'
    )

    part=$(
        printf '%s\n' "${b}" \
        | sed -nE 's/.*_part_?([0-9]+).*/\1/p'
    )

    if [[ -z "${part}" ]]; then
        continue
    fi

    printf "%s\t%s\t%s\n" \
        "${key}" \
        "${part}" \
        "${f}"

done \
| sort -t$'\t' -k1,1 -k2,2n \
> "${MANIFEST}"

echo ""
echo "Number of input result files:"
wc -l "${MANIFEST}"

echo ""
echo "Number of phenotypes:"
cut -f1 "${MANIFEST}" | sort -u | wc -l

# STEP 2
# Merge phenotype by phenotype

echo ""
echo "============================================================"
echo "STEP 2: Merge"
echo "============================================================"

cut -f1 "${MANIFEST}" \
| sort -u \
| while read -r KEY
do

    echo ""
    echo "------------------------------------------------------------"
    echo "Phenotype output: ${KEY}"
    echo "------------------------------------------------------------"

    mapfile -t FILES < <(
        awk -F'\t' -v k="${KEY}" '
            $1==k {
                print $3
            }
        ' "${MANIFEST}"
    )

    N_FILES=${#FILES[@]}

    echo "Parts found: ${N_FILES}"

    if [[ "${N_FILES}" -ne "${N_PARTS}" ]]; then

        echo ""
        echo "ERROR:"
        echo "${KEY} has ${N_FILES} parts; expected ${N_PARTS}."

        exit 1
    fi

    # Check part numbers

    N_UNIQUE_PARTS=$(
        awk -F'\t' -v k="${KEY}" '
            $1==k {
                print $2
            }
        ' "${MANIFEST}" \
        | sort -nu \
        | wc -l
    )

    if [[ "${N_UNIQUE_PARTS}" -ne "${N_PARTS}" ]]; then

        echo ""
        echo "ERROR:"
        echo "Duplicated/missing part numbers for ${KEY}"

        exit 1
    fi

    # Count expected rows

    EXPECTED_ROWS=0

    for f in "${FILES[@]}"
    do
        n=$(count_data_rows "${f}")
        EXPECTED_ROWS=$((EXPECTED_ROWS + n))
    done

    echo "Expected data rows: ${EXPECTED_ROWS}"

    # Output file

    OUT=${MERGED_DIR}/${KEY}
    TMP=${OUT}.tmp.$$

    FIRST=${FILES[0]}

    if [[ "${OUT}" == *.gz ]]; then

        {
            # First file: retain metadata/header
            read_file "${FIRST}"

            # Remaining parts: data only
            for ((i=1; i<N_FILES; i++))
            do
                read_file "${FILES[$i]}" \
                | strip_header
            done

        } | gzip -c > "${TMP}"

    else

        {
            read_file "${FIRST}"

            for ((i=1; i<N_FILES; i++))
            do
                read_file "${FILES[$i]}" \
                | strip_header
            done

        } > "${TMP}"

    fi

    mv "${TMP}" "${OUT}"

    # Final row count

    MERGED_ROWS=$(count_data_rows "${OUT}")

    echo "Merged data rows  : ${MERGED_ROWS}"

    if [[ "${MERGED_ROWS}" -ne "${EXPECTED_ROWS}" ]]; then

        echo ""
        echo "ERROR:"
        echo "Row count mismatch for ${KEY}"

        exit 1
    fi

    echo "STATUS            : OK"

done

# DONE

echo ""
echo "============================================================"
echo "MERGE FINISHED SUCCESSFULLY"
echo "============================================================"

echo ""
echo "Merged results:"
echo "${MERGED_DIR}"

echo ""
echo "Manifest:"
echo "${MANIFEST}"

date
