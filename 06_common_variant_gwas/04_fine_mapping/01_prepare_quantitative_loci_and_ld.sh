#!/usr/bin/env bash
# Prepare quantitative loci and LD
set -eo pipefail

GWAS_LIST="association_files.list"

# Use unrelated individuals from the analysis population for the LD reference.
RAW_BFILE="unrelated"

P_THRESH="5e-8"
WINDOW_PAD=500000

while IFS= read -r gwas_file || [[ -n "$gwas_file" ]]; do
    if [ -z "$gwas_file" ]; then continue; fi

    base_name=$(basename "$gwas_file")
    pheno=$(echo "$base_name" | sed 's/gwas_cont_filt_withpca\.//' | cut -d'.' -f1)

    intervals_file="tmp_${pheno}_regions.txt"
    raw_peaks_file="tmp_raw_peaks_${pheno}.txt"
    rm -f "$intervals_file" "$raw_peaks_file"

    # Read uncompressed PLINK 2 results. Compare the entire P value, including its mantissa.
    awk -v p_th="$P_THRESH" -v pad="$WINDOW_PAD" '
        NR==1 {
            for (i=1; i<=NF; i++) {
                name=$i; sub(/^#/, "", name)
                col[name]=i
            }
            if (!("CHROM" in col && "POS" in col && "P" in col && "TEST" in col)) {
                print "Missing GWAS column" > "/dev/stderr"; exit 1
            }
            next
        }
        $(col["TEST"])=="ADD" {
            p=$(col["P"])
            if (p !~ /^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$/ || p+0 >= p_th+0) next
            chr=$(col["CHROM"]); pos=$(col["POS"])
            if (chr !~ /^[0-9]+$/ || chr+0 < 1 || chr+0 > 22 || pos !~ /^[0-9]+$/) next
            if (chr == 6 && pos >= 28500000 && pos <= 33500000) {
                out_chr = 6; out_start = 28500000; out_end = 33500000;
            } else {
                out_chr = chr;
                out_start = pos - pad; if(out_start < 1) out_start = 1;
                out_end = pos + pad;
            }

            s_key = out_chr "_" out_start "_" out_end;
            if (!seen[s_key]++) {
                printf "%d\t%d\t%d\n", out_chr, out_start, out_end
            }
        }
    ' "$gwas_file" | sort -k1,1n -k2,2n -k3,3n -u > "$raw_peaks_file"

    if [ ! -s "$raw_peaks_file" ]; then
        rm -f "$raw_peaks_file"
        continue
    fi

    bedtools merge -i "$raw_peaks_file" > "$intervals_file"
    rm -f "$raw_peaks_file"

    while read -r chr start end; do
        locus_name="${pheno}_chr${chr}_${start}_${end}"

        plink --bfile "$RAW_BFILE" \
              --chr "$chr" --from-bp "$start" --to-bp "$end" \
              --keep-allele-order --make-bed \
              --out "bfile_${locus_name}" --silent

        plink --bfile "bfile_${locus_name}" \
              --keep-allele-order --r square \
              --out "ld_${locus_name}" --silent

        Rscript 02_susie_rss_quantitative_traits.R \
                --gwas "$gwas_file" \
                --bim "bfile_${locus_name}.bim" \
                --ld "ld_${locus_name}.ld" \
                --chr "$chr" \
                --start "$start" \
                --end "$end" \
                --prefix "$locus_name"

        rm -f "bfile_${locus_name}."* "ld_${locus_name}.log" "ld_${locus_name}.nosex"

    done < "$intervals_file"

    rm -f "$intervals_file"
done < "$GWAS_LIST"
