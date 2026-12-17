#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# Fit separate SNP and indel models on the cohort-wide sites-only VCF.
if (( $# != 2 )); then
  echo "Usage: $0 QC_directory SNP|INDEL|ALL" >&2; exit 2
fi
qc=$1; mode=$2; input="$qc/result_sitesonly.vcf.gz"
[[ -s "$input" ]] || { echo "Missing sites-only VCF: $input" >&2; exit 1; }
tranches=(-tranche 100.0 -tranche 99.9 -tranche 99.5 -tranche 99.0
          -tranche 97.0 -tranche 95.0 -tranche 93.0 -tranche 90.0)
if [[ "$mode" == SNP || "$mode" == ALL ]]; then
  "$GATK" --java-options "-Xmx${SNP_RECAL_HEAP} -Xms${SNP_RECAL_HEAP}" VariantRecalibrator \
    -R "$REF" -V "$input" --trust-all-polymorphic "${tranches[@]}" \
    -an QD -an FS -an MQ -an SOR -an DP -an MQRankSum -an ReadPosRankSum \
    -mode SNP \
    -resource:hapmap,known=false,training=true,truth=true,prior=15.0 "$HAPMAP" \
    -resource:omni,known=false,training=true,truth=true,prior=12.0 "$OMNI" \
    -resource:1000G,known=false,training=true,truth=false,prior=10.0 "$KG_SNP" \
    -resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "$DBSNP" \
    -O "$qc/result_snps.recal" --tranches-file "$qc/result_snps.tranches" \
    --rscript-file "$qc/result_snps.plots.R"
fi
if [[ "$mode" == INDEL || "$mode" == ALL ]]; then
  "$GATK" --java-options "-Xmx${INDEL_RECAL_HEAP} -Xms${INDEL_RECAL_HEAP}" VariantRecalibrator \
    -R "$REF" -V "$input" --trust-all-polymorphic "${tranches[@]}" \
    -an FS -an QD -an SOR -an DP -an ReadPosRankSum -an MQRankSum \
    -mode INDEL \
    -resource:mills,known=false,training=true,truth=true,prior=12.0 "$MILLS" \
    -resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "$DBSNP" \
    -O "$qc/result_indels.recal" --tranches-file "$qc/result_indels.tranches" \
    --rscript-file "$qc/result_indels.plots.R"
fi
case "$mode" in SNP|INDEL|ALL) ;; *) echo 'Choose SNP, INDEL or ALL' >&2; exit 2;; esac
