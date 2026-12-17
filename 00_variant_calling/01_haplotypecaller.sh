#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# Input is a duplicate-marked BAM after base quality score recalibration.
# GATK 4.3.0.0 default calling parameters; GVCF mode explicitly selected.
# PairHMM uses one thread by default.
# Run once per sample, or once per sample/interval if desired.
if (( $# < 2 || $# > 3 )); then
  echo "Usage: $0 input.bam output.g.vcf.gz [interval]" >&2; exit 2
fi
bam=$1; out=$2; interval=${3:-}
[[ -s "$bam" ]] || { echo "Missing BAM: $bam" >&2; exit 1; }
mkdir -p "$(dirname "$out")"
args=()
[[ -z "$interval" ]] || args=(-L "$interval")
"$GATK" --java-options "-Xmx${HC_HEAP}" HaplotypeCaller \
  -R "$REF" -I "$bam" -O "$out" -ERC GVCF \
  --native-pair-hmm-threads "$HC_THREADS" "${args[@]}"
