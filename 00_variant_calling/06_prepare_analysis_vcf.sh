#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# Two distinct outputs. No additional site-level hard filters are applied.
# This implementation applies no additional genotype quality mask.
# Do not run the SNP branch to construct the full variant catalog.
if (( $# != 2 )); then
  echo "Usage: $0 VQSR.chr.vcf.gz output_prefix" >&2; exit 2
fi
input=$1; prefix=$2
mkdir -p "$(dirname "$prefix")"
# Full PASS VCF preserves original site/genotype annotations and indels.
# This is the upstream catalog input, not the final sample-QC-filtered catalog.
"$BCFTOOLS" view -f PASS -Oz --threads "$THREADS" \
  -o "${prefix}.PASS.vcf.gz" "$input"
"$BCFTOOLS" index -f -t --threads "$THREADS" "${prefix}.PASS.vcf.gz"
# SNP-only genotype-analysis input; retain the documented operation order.
"$BCFTOOLS" view -Ou "${prefix}.PASS.vcf.gz" \
  | "$BCFTOOLS" view -m2 -M2 -v snps -Ou - \
  | "$BCFTOOLS" view -a -Ou - \
  | "$BCFTOOLS" norm -m - -f "$REF" -Ou - \
  | "$BCFTOOLS" annotate --set-id +'%CHROM\_%POS' --remove INFO,^FORMAT/GT -Ou - \
  | "$BCFTOOLS" view -U -Oz --threads "$THREADS" \
      -o "${prefix}.biallelic_snps.PASS.GT.vcf.gz" -
"$BCFTOOLS" index -f -t --threads "$THREADS" "${prefix}.biallelic_snps.PASS.GT.vcf.gz"
