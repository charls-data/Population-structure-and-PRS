#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# Remove sample genotype columns from each chromosome VCF,
# then concatenate the chromosome-level sites-only VCFs.
# Use a manifest of nonoverlapping joint-called VCFs, in reference order,
# with identical samples in each file. Do not prefilter SNPs or indels.
if (( $# != 2 )); then
  echo "Usage: $0 ordered_joint_vcf_paths.txt output_QC_directory" >&2; exit 2
fi
manifest=$1; qc=$2
mkdir -p "$qc/sites_parts"
mapfile -t files < <(awk 'NF && $0 !~ /^#/ {sub(/\r$/, ""); print}' "$manifest")
(( ${#files[@]} > 0 )) || { echo 'Empty joint VCF list' >&2; exit 1; }
"$BCFTOOLS" query -l "${files[0]}" > "$qc/joint_samples.txt"
parts=(); i=0
for f in "${files[@]}"; do
  "$BCFTOOLS" query -l "$f" | cmp -s - "$qc/joint_samples.txt" || { echo "Different sample set/order: $f" >&2; exit 1; }
  p="$qc/sites_parts/part_${i}.vcf.gz"
  # -G removes genotype columns; site-level VQSR annotations are retained.
  "$BCFTOOLS" view -G -Oz --threads "$THREADS" -o "$p" "$f"
  "$BCFTOOLS" index -f -t "$p"
  parts+=("$p"); i=$((i+1))
done
printf '%s\n' "${parts[@]}" > "$qc/sites_parts.list"
"$BCFTOOLS" concat -f "$qc/sites_parts.list" -Oz --threads "$THREADS" \
  -o "$qc/result_sitesonly.vcf.gz"
"$BCFTOOLS" index -f -t "$qc/result_sitesonly.vcf.gz"
