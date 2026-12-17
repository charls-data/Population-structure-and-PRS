#!/usr/bin/env python3
# Summarize indel length by frequency

import pysam
from collections import Counter

def calculate_indel_lengths(vcf_file):
    insertion_lengths = Counter()
    deletion_lengths = Counter()

    with pysam.VariantFile(vcf_file) as vcf:
        for record in vcf:
            for alt in record.alts:
                ref_seq = record.ref if record.ref != '*' else ''
                alt_seq = alt if alt != '*' else ''
                ref_len = len(ref_seq)
                alt_len = len(alt_seq)
                length_diff = alt_len - ref_len
                if length_diff > 0:
                    insertion_lengths[length_diff] += 1
                elif length_diff < 0:
                    deletion_lengths[-length_diff] += 1

    return insertion_lengths, deletion_lengths

def print_frequency_table(lengths, title):
    print(f"\n{title}:")
    print("Length\tFrequency")
    print("-" * 20)
    for length in sorted(lengths.keys()):
        print(f"{length}\t{lengths[length]}")

def main():
    vcf_file = "indels.vcf.gz"  # Updated to filtered VCF
    insertions, deletions = calculate_indel_lengths(vcf_file)
    print_frequency_table(insertions, "Insertion Length Frequencies")
    print_frequency_table(deletions, "Deletion Length Frequencies")

if __name__ == "__main__":
    main()
