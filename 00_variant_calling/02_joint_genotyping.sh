#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# One CombineGVCFs run per chromosome, including all samples (no sample batching).
# Manifest: one indexed single-sample gVCF path per line.
if (( $# != 3 )); then
  echo "Usage: $0 gvcf_paths.txt chromosome_or_interval output_directory" >&2; exit 2
fi
manifest=$1; interval=$2; outdir=$3
[[ "$interval" =~ ^[A-Za-z0-9_.:-]+$ ]] || { echo 'Invalid interval label' >&2; exit 2; }
[[ -s "$manifest" ]] || { echo "Missing manifest: $manifest" >&2; exit 1; }
mkdir -p "$outdir"
mapfile -t inputs < <(awk 'NF && $0 !~ /^#/ {sub(/\r$/, ""); print}' "$manifest")
(( ${#inputs[@]} >= 2 )) || { echo 'At least two sample gVCFs required' >&2; exit 1; }
# Use GATK's argument file to avoid the operating system command-length limit.
argfile="$outdir/combine.${interval}.arguments.txt"
: > "$argfile"
for f in "${inputs[@]}"; do
  [[ -s "$f" ]] || { echo "Missing gVCF: $f" >&2; exit 1; }
  [[ ! "$f" =~ [[:space:]] ]] || { echo "Whitespace in gVCF path: $f" >&2; exit 1; }
  printf '%s\n' "-V $f" >> "$argfile"
done
combined="$outdir/combined.${interval}.g.vcf.gz"
"$GATK" --java-options "-Xmx${COMBINE_HEAP}" CombineGVCFs \
  -R "$REF" -L "$interval" --arguments_file "$argfile" -O "$combined"
"$GATK" --java-options "-Xmx${GENOTYPE_HEAP}" GenotypeGVCFs \
  -R "$REF" -V "$combined" -L "$interval" \
  -O "$outdir/joint.${interval}.vcf.gz"
