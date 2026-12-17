#!/usr/bin/env bash
# Generate rare variant selection jobs

set -euo pipefail

# USER SETTINGS

WORK=./rare_analysis

BCFTOOLS=bcftools

# INPUT
# comparison:
# rare_beagle_compare/chr1.rare_compare.tsv.gz
# POST-Beagle VCF:
# refined/chr1.strict.vcf.gz

COMPARE_DIR=${WORK}/rare_beagle_compare
REFINED_DIR=${WORK}/refined

OUT_DIR=${WORK}/rare_AF1_stable
SCRIPT_DIR=${WORK}/scripts

mkdir -p \
    "${OUT_DIR}" \
    "${SCRIPT_DIR}"

# GENERATE chr1 - chr22

for CHR in {1..22}
do

SCRIPT=${SCRIPT_DIR}/rare_AF1_chr${CHR}.sh

cat > "${SCRIPT}" <<EOF
#!/bin/bash
set -euo pipefail

CHR=${CHR}

# SETTINGS

WORK="${WORK}"

BCFTOOLS="${BCFTOOLS}"

COMPARE_DIR="\${WORK}/rare_beagle_compare"
REFINED_DIR="\${WORK}/refined"

OUT_DIR="\${WORK}/rare_AF1_stable"

mkdir -p "\${OUT_DIR}"

# INPUT

COMPARE=\${COMPARE_DIR}/chr\${CHR}.rare_compare.tsv.gz

VCF=\${REFINED_DIR}/chr\${CHR}.strict.vcf.gz

# OUTPUT

# 推荐主分析
PRIMARY_POS=\${OUT_DIR}/chr\${CHR}.AF1.primary.positions.tsv
PRIMARY_VCF=\${OUT_DIR}/chr\${CHR}.AF1.primary.vcf.gz
PRIMARY_IDS=\${OUT_DIR}/chr\${CHR}.AF1.primary.ids

# 严格敏感性分析：所有AF<1%均要求Delta_AC=0
STRICT_POS=\${OUT_DIR}/chr\${CHR}.AF1.strict_delta0.positions.tsv
STRICT_IDS=\${OUT_DIR}/chr\${CHR}.AF1.strict_delta0.ids

# 被排除位点及原因
EXCLUDED=\${OUT_DIR}/chr\${CHR}.AF1.excluded.tsv.gz

# 汇总
SUMMARY=\${OUT_DIR}/chr\${CHR}.AF1.summary.tsv

echo "============================================================"
echo "AF < 1% stable rare variant extraction"
echo "============================================================"

echo "CHR     : \${CHR}"
echo "COMPARE : \${COMPARE}"
echo "VCF     : \${VCF}"

echo "START   : \$(date)"
echo "HOST    : \$(hostname)"

echo "============================================================"

# CHECK INPUT

if [ ! -f "\${COMPARE}" ]; then

    echo "ERROR: comparison file missing:"
    echo "\${COMPARE}"

    exit 1

fi

if [ ! -f "\${VCF}" ]; then

    echo "ERROR: refined VCF missing:"
    echo "\${VCF}"

    exit 1

fi

# comparison columns
# 1  CHROM
# 2  POS
# 3  REF
# 4  ALT
# 5  PRE_AC
# 6  PRE_AN
# 7  PRE_AF
# 8  POST_AC
# 9  POST_AN
# 10 POST_AF
# 11 DELTA_AC
# 12 DELTA_AN
# 13 PRE_MISS_RATE
# 14 POST_MISS_RATE
# 15 AC_STATUS

# STEP 1
# PRIMARY rare variant definition
# PRE_AF > 0
# PRE_AF < 0.01
# Stability:
# if PRE_AC <= 20:
# DELTA_AC == 0
# if PRE_AC > 20:
# abs(DELTA_AC) / PRE_AC <= 0.05
# and:
# POST_AF < 0.01

echo ""
echo "============================================================"
echo "STEP 1: build PRIMARY AF<1% stable variant list"
echo "============================================================"

zcat "\${COMPARE}" \
| awk -F '\\t' '
BEGIN {
    OFS="\\t"
}

function abs(x) {
    if (x < 0)
        return -x
    return x
}

NR==1 {
    next
}

{
    pre_ac=\$5+0
    pre_af=\$7+0
    post_af=\$10+0
    delta_ac=\$11+0

    # rare definition
    if (pre_af <= 0 || pre_af >= 0.01)
        next

    keep=0

    # Ultra-rare: strict
    if (pre_ac <= 20) {

        if (delta_ac == 0 && post_af < 0.01)
            keep=1
    }

    # Rare with AC >20:
    # allow <=5% relative AC change
    else {

        relative_change = abs(delta_ac) / pre_ac

        if (relative_change <= 0.05 && post_af < 0.01)
            keep=1
    }

    if (keep == 1)
        print \$1,\$2
}
' > "\${PRIMARY_POS}"

# STEP 2
# STRICT sensitivity set
# PRE_AF <1%
# DELTA_AC == 0
# POST_AF <1%

echo ""
echo "============================================================"
echo "STEP 2: build STRICT Delta_AC=0 list"
echo "============================================================"

zcat "\${COMPARE}" \
| awk -F '\\t' '
BEGIN {
    OFS="\\t"
}

NR==1 {
    next
}

\$7>0 && \$7<0.01 && \$10<0.01 && \$11==0 {

    print \$1,\$2
}
' > "\${STRICT_POS}"

# STEP 3
# Record excluded AF<1% variants and reason

echo ""
echo "============================================================"
echo "STEP 3: record excluded variants"
echo "============================================================"

(
echo -e "CHROM\\tPOS\\tREF\\tALT\\tPRE_AC\\tPRE_AF\\tPOST_AC\\tPOST_AF\\tDELTA_AC\\tRELATIVE_AC_CHANGE\\tREASON"

zcat "\${COMPARE}" \
| awk -F '\\t' '
BEGIN {
    OFS="\\t"
}

function abs(x) {
    if (x < 0)
        return -x
    return x
}

NR==1 {
    next
}

{
    pre_ac=\$5+0
    pre_af=\$7+0

    post_ac=\$8+0
    post_af=\$10+0

    delta_ac=\$11+0

    if (pre_af <= 0 || pre_af >= 0.01)
        next

    if (pre_ac > 0)
        rel=abs(delta_ac)/pre_ac
    else
        rel=0

    reason=""

    # POST is no longer rare

    if (post_af >= 0.01) {

        reason="POST_AF_GE_1PCT"
    }

    # ultra-rare changed AC

    else if (pre_ac <= 20 && delta_ac != 0) {

        reason="ULTRARARE_AC_CHANGED"
    }

    # AC >20 but change >5%

    else if (pre_ac > 20 && rel > 0.05) {

        reason="RELATIVE_AC_CHANGE_GT_5PCT"
    }

    if (reason != "") {

        print \
            \$1,\$2,\$3,\$4, \
            pre_ac,pre_af, \
            post_ac,post_af, \
            delta_ac,rel,reason
    }
}
'

) | gzip -c > "\${EXCLUDED}"

# COUNTS

N_PRIMARY=\$(wc -l < "\${PRIMARY_POS}")

N_STRICT=\$(wc -l < "\${STRICT_POS}")

N_PRE_AF1=\$(
    zcat "\${COMPARE}" \
    | awk -F '\\t' '
        NR>1 && \$7>0 && \$7<0.01 {n++}
        END {print n+0}
    '
)

N_ULTRA=\$(
    zcat "\${COMPARE}" \
    | awk -F '\\t' '
        NR>1 && \$7>0 && \$7<0.01 && \$5<=20 {n++}
        END {print n+0}
    '
)

N_ACGT20=\$(
    zcat "\${COMPARE}" \
    | awk -F '\\t' '
        NR>1 && \$7>0 && \$7<0.01 && \$5>20 {n++}
        END {print n+0}
    '
)

N_EXCLUDED=\$(
    zcat "\${EXCLUDED}" \
    | awk 'NR>1 {n++} END {print n+0}'
)

# EXCLUSION REASONS

N_POST_AF_FAIL=\$(
    zcat "\${EXCLUDED}" \
    | awk -F '\\t' '
        NR>1 && \$11=="POST_AF_GE_1PCT" {n++}
        END {print n+0}
    '
)

N_ULTRA_CHANGED=\$(
    zcat "\${EXCLUDED}" \
    | awk -F '\\t' '
        NR>1 && \$11=="ULTRARARE_AC_CHANGED" {n++}
        END {print n+0}
    '
)

N_REL_GT5=\$(
    zcat "\${EXCLUDED}" \
    | awk -F '\\t' '
        NR>1 && \$11=="RELATIVE_AC_CHANGE_GT_5PCT" {n++}
        END {print n+0}
    '
)

# STEP 4
# Extract PRIMARY variants from POST-Beagle refined VCF

echo ""
echo "============================================================"
echo "STEP 4: extract PRIMARY variants from refined VCF"
echo "============================================================"

rm -f \
    "\${PRIMARY_VCF}" \
    "\${PRIMARY_VCF}.csi" \
    "\${PRIMARY_VCF}.tbi"

"\${BCFTOOLS}" view \
    -T "\${PRIMARY_POS}" \
    -Oz \
    --threads 4 \
    -o "\${PRIMARY_VCF}" \
    "\${VCF}"

# INDEX

"\${BCFTOOLS}" index \
    -f \
    --threads 4 \
    "\${PRIMARY_VCF}"

# IDs

"\${BCFTOOLS}" query \
    -f '%ID\\n' \
    "\${PRIMARY_VCF}" \
> "\${PRIMARY_IDS}"

# Strict set only needs ID list at this stage.
# If later sensitivity analysis is required,
# these IDs can be extracted from refined VCF.

"\${BCFTOOLS}" view \
    -T "\${STRICT_POS}" \
    -Ou \
    "\${VCF}" \
| "\${BCFTOOLS}" query \
    -f '%ID\\n' \
> "\${STRICT_IDS}"

# QC

N_VCF=\$("\${BCFTOOLS}" index -n "\${PRIMARY_VCF}")

N_ID=\$(wc -l < "\${PRIMARY_IDS}")

N_SAMPLE=\$("\${BCFTOOLS}" query -l "\${PRIMARY_VCF}" | wc -l)

echo ""
echo "============================================================"
echo "QC"
echo "============================================================"

echo "PRE AF<1% total       : \${N_PRE_AF1}"
echo "  PRE AC<=20          : \${N_ULTRA}"
echo "  PRE AC>20           : \${N_ACGT20}"

echo ""
echo "PRIMARY stable        : \${N_PRIMARY}"
echo "STRICT Delta_AC=0     : \${N_STRICT}"
echo "Excluded              : \${N_EXCLUDED}"

echo ""
echo "Output VCF variants   : \${N_VCF}"
echo "Output variant IDs    : \${N_ID}"
echo "Samples               : \${N_SAMPLE}"

if [ "\${N_PRIMARY}" -ne "\${N_VCF}" ]; then

    echo ""
    echo "ERROR:"
    echo "PRIMARY position count != output VCF count"

    echo "Expected = \${N_PRIMARY}"
    echo "Observed = \${N_VCF}"

    exit 1

fi

if [ "\${N_VCF}" -ne "\${N_ID}" ]; then

    echo ""
    echo "ERROR:"
    echo "VCF variant count != ID count"

    exit 1

fi

# PERCENTAGES

if [ "\${N_PRE_AF1}" -gt 0 ]; then

    PRIMARY_PCT=\$(
        awk \
            -v x="\${N_PRIMARY}" \
            -v n="\${N_PRE_AF1}" \
            'BEGIN{printf "%.4f",100*x/n}'
    )

    EXCLUDED_PCT=\$(
        awk \
            -v x="\${N_EXCLUDED}" \
            -v n="\${N_PRE_AF1}" \
            'BEGIN{printf "%.4f",100*x/n}'
    )

else

    PRIMARY_PCT=0
    EXCLUDED_PCT=0

fi

# SUMMARY

{
    echo -e "METRIC\\tVALUE"

    echo -e "CHR\\t\${CHR}"

    echo -e "PRE_AF_LT_1PCT_TOTAL\\t\${N_PRE_AF1}"

    echo -e "PRE_AF_LT_1PCT_AC_LE20\\t\${N_ULTRA}"

    echo -e "PRE_AF_LT_1PCT_AC_GT20\\t\${N_ACGT20}"

    echo -e "PRIMARY_STABLE\\t\${N_PRIMARY}"

    echo -e "PRIMARY_STABLE_PERCENT\\t\${PRIMARY_PCT}"

    echo -e "STRICT_DELTA_AC0\\t\${N_STRICT}"

    echo -e "EXCLUDED_TOTAL\\t\${N_EXCLUDED}"

    echo -e "EXCLUDED_PERCENT\\t\${EXCLUDED_PCT}"

    echo -e "EXCLUDED_POST_AF_GE_1PCT\\t\${N_POST_AF_FAIL}"

    echo -e "EXCLUDED_ULTRARARE_AC_CHANGED\\t\${N_ULTRA_CHANGED}"

    echo -e "EXCLUDED_RELATIVE_AC_CHANGE_GT_5PCT\\t\${N_REL_GT5}"

    echo -e "OUTPUT_VCF_VARIANTS\\t\${N_VCF}"

    echo -e "SAMPLES\\t\${N_SAMPLE}"

} > "\${SUMMARY}"

echo ""
echo "============================================================"
echo "SUMMARY"
echo "============================================================"

cat "\${SUMMARY}"

echo ""
echo "============================================================"
echo "chr\${CHR} SUCCESS"
echo "============================================================"

echo ""
echo "PRIMARY VCF:"
echo "\${PRIMARY_VCF}"

echo ""
echo "PRIMARY IDs:"
echo "\${PRIMARY_IDS}"

echo ""
echo "STRICT Delta_AC=0 IDs:"
echo "\${STRICT_IDS}"

echo ""
echo "Excluded variants:"
echo "\${EXCLUDED}"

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

echo "${SCRIPT_DIR}/rare_AF1_chr1.sh"
echo "..."
echo "${SCRIPT_DIR}/rare_AF1_chr22.sh"
