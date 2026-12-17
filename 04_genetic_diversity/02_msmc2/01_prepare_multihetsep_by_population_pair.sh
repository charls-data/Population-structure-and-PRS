#!/usr/bin/env bash
# Ten phased diploid genomes per population. Keep the same order across chromosomes.
set -euo pipefail

MSMC_TOOLS="tools/generate_multihetsep.py"
MASK="../sub_data/sorted_mask.bed"  # BED of jointly callable intervals, sorted within chromosome
[[ -s "$MASK" && -s "$MSMC_TOOLS" ]] || { echo "Missing BED or MSMC tool" >&2; exit 1; }

for pair in 12 13 14 23 24 34; do
    a=${pair:0:1}
    b=${pair:1:1}
    mapfile -t first < "pop${a}_ordered_samples.txt"
    mapfile -t second < "pop${b}_ordered_samples.txt"
    [[ ${#first[@]} == 10 && ${#second[@]} == 10 ]] || {
        echo "Expected 10 individuals per population" >&2
        exit 1
    }
    FIXED_ORDER=("${first[@]}" "${second[@]}")
    [[ $(printf '%s\n' "${FIXED_ORDER[@]}" | sort -u | wc -l) -eq 20 ]] || {
        echo "Repeated sample in pair $pair" >&2
        exit 1
    }

    for chr in chr{1..22}; do
        VCF_FILES=()
        for sample in "${FIXED_ORDER[@]}"; do
            vcf_path="split_${sample}/${sample}_${chr}.vcf.gz"
            [[ -n "$sample" && -s "$vcf_path" ]] || {
                echo "Incomplete VCF set for pair $pair, $chr" >&2
                exit 1
            }
            VCF_FILES+=("$vcf_path")
        done

        # The mask reader uses interval coordinates. Select the matching chromosome first.
        bed="callable_${chr}.bed"
        awk -v c="$chr" 'BEGIN {OFS="\t"; sub(/^chr/,"",c)}
            {g=$1; sub(/^chr/,"",g)}
            g==c && NF>=3 {print $1,$2,$3}' "$MASK" > "$bed"
        [[ -s "$bed" ]] || { echo "No callable intervals for $chr" >&2; exit 1; }

        output="pop${a}_pop${b}_${chr}.multihetsep.txt"
        python3 "$MSMC_TOOLS" --chr "$chr" --mask="$bed" "${VCF_FILES[@]}" > "$output.tmp"
        # Each comma-separated phase resolution must contain 40 haplotypes.
        awk 'NF<4 {exit 1}
             {n=split($4,x,","); for (i=1;i<=n;i++) if(length(x[i])!=40) exit 1}
             END {if(NR==0) exit 1}' "$output.tmp" || {
            echo "Empty or unexpected multihetsep data for $pair, $chr" >&2
            exit 1
        }
        mv "$output.tmp" "$output"
    done
done
