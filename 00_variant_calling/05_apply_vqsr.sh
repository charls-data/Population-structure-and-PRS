#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# Apply the cohort-wide models to the genotype-bearing VCF, INDEL then SNP.
# Truth sensitivity is 99.0% for indels and 99.5% for SNPs.
if (( $# != 4 )); then
  echo "Usage: $0 joint.vcf.gz chromosome_or_interval QC_directory output_directory" >&2; exit 2
fi
input=$1; interval=$2; qc=$3; outdir=$4
[[ "$interval" =~ ^[A-Za-z0-9_.:-]+$ ]] || { echo 'Invalid interval label' >&2; exit 2; }
mkdir -p "$outdir"
intermediate="$outdir/intermediate_indel.${interval}.vcf.gz"
"$GATK" --java-options "-Xmx${APPLY_HEAP}" ApplyVQSR \
  -R "$REF" -V "$input" -L "$interval" \
  --recal-file "$qc/result_indels.recal" --tranches-file "$qc/result_indels.tranches" \
  --truth-sensitivity-filter-level 99.0 -mode INDEL \
  --use-allele-specific-annotations false --exclude-filtered false \
  -O "$intermediate"
"$GATK" --java-options "-Xmx${APPLY_HEAP}" ApplyVQSR \
  -R "$REF" -V "$intermediate" -L "$interval" \
  --recal-file "$qc/result_snps.recal" --tranches-file "$qc/result_snps.tranches" \
  --truth-sensitivity-filter-level 99.5 -mode SNP \
  --use-allele-specific-annotations false --exclude-filtered false \
  -O "$outdir/VQSR.${interval}.vcf.gz"
