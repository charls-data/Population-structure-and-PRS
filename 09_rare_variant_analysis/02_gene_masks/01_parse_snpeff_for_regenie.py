#!/usr/bin/env python3
# Parse SnpEff for REGENIE

import sys
import gzip
from collections import defaultdict

if len(sys.argv) != 4:
    print(
        "Usage: 01_parse_snpeff_for_regenie.py "
        "input.snpeff.vcf.gz output.annotation.txt output.setlist.txt",
        file=sys.stderr
    )
    sys.exit(1)

vcf_file = sys.argv[1]
anno_file = sys.argv[2]
setlist_file = sys.argv[3]

# Functional consequence categories

LOF = {
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "start_lost",
}

MISSENSE = {
    "missense_variant",
}

INFRAME = {
    "inframe_insertion",
    "inframe_deletion",
    "conservative_inframe_insertion",
    "disruptive_inframe_insertion",
    "conservative_inframe_deletion",
    "disruptive_inframe_deletion",
    "protein_altering_variant",
}

SPLICE_REGION = {
    "splice_region_variant",
    "splice_donor_5th_base_variant",
    "splice_polypyrimidine_tract_variant",
}

SYNONYMOUS = {
    "synonymous_variant",
    "stop_retained_variant",
    "start_retained_variant",
}

# Higher value = more severe
CATEGORY_RANK = {
    "LoF": 5,
    "missense": 4,
    "inframe": 3,
    "splice_region": 2,
    "synonymous": 1,
}

def classify(effect_string):

    effects = set(effect_string.split("&"))

    if effects & LOF:
        return "LoF"

    if effects & MISSENSE:
        return "missense"

    if effects & INFRAME:
        return "inframe"

    if effects & SPLICE_REGION:
        return "splice_region"

    if effects & SYNONYMOUS:
        return "synonymous"

    return None

# gene -> variants

gene_variants = defaultdict(list)

gene_chr = {}
gene_min_pos = {}

n_variant = 0
n_variant_annotated = 0
n_variant_gene_pairs = 0
n_missing_id = 0

opener = gzip.open if vcf_file.endswith(".gz") else open

with opener(vcf_file, "rt") as f, open(anno_file, "w") as fout:

    for line in f:

        if line.startswith("#"):
            continue

        cols = line.rstrip("\n").split("\t")

        if len(cols) < 8:
            continue

        chrom = cols[0]
        pos = int(cols[1])
        variant_id = cols[2]
        info = cols[7]

        n_variant += 1

        # Variant ID MUST exist

        if variant_id == "." or variant_id == "":

            n_missing_id += 1
            continue

        # Extract ANN

        ann_string = None

        for item in info.split(";"):

            if item.startswith("ANN="):
                ann_string = item[4:]
                break

        if not ann_string:
            continue

        # One variant may have many transcript annotations.
        # For each variant x gene:
        # retain the most severe protein-coding consequence.

        best_gene_annotation = {}

        for annotation in ann_string.split(","):

            fields = annotation.split("|")

            if len(fields) < 8:
                continue

            effect = fields[1]
            gene_name = fields[3]
            gene_id = fields[4]
            feature_type = fields[5]
            biotype = fields[7]

            # Only transcript annotations
            if feature_type != "transcript":
                continue

            # Main analysis: protein-coding genes only
            if biotype != "protein_coding":
                continue

            # Prefer HGNC gene symbol; fallback to Ensembl gene ID
            gene = gene_name if gene_name else gene_id

            if not gene:
                continue

            category = classify(effect)

            if category is None:
                continue

            old_category = best_gene_annotation.get(gene)

            if old_category is None:
                best_gene_annotation[gene] = category

            elif CATEGORY_RANK[category] > CATEGORY_RANK[old_category]:
                best_gene_annotation[gene] = category

        if not best_gene_annotation:
            continue

        n_variant_annotated += 1

        # Write REGENIE annotation lines
        # variant_id   gene   category

        for gene, category in sorted(best_gene_annotation.items()):

            fout.write(
                f"{variant_id}\t{gene}\t{category}\n"
            )

            gene_variants[gene].append(variant_id)

            n_variant_gene_pairs += 1

            if gene not in gene_chr:
                gene_chr[gene] = chrom
                gene_min_pos[gene] = pos

            else:

                if gene_chr[gene] != chrom:
                    print(
                        f"WARNING: gene {gene} found on "
                        f"multiple chromosomes: "
                        f"{gene_chr[gene]} and {chrom}",
                        file=sys.stderr
                    )

                if pos < gene_min_pos[gene]:
                    gene_min_pos[gene] = pos

# Write set-list
# gene  chromosome  position  variant1,variant2,...

def chr_sort_key(chrom):

    c = chrom.lower().replace("chr", "")

    try:
        return int(c)
    except ValueError:
        return 1000

genes_sorted = sorted(
    gene_variants.keys(),
    key=lambda g: (
        chr_sort_key(gene_chr[g]),
        gene_min_pos[g],
        g
    )
)

with open(setlist_file, "w") as fout:

    for gene in genes_sorted:

        # Remove possible duplicate IDs while preserving order
        variants = list(dict.fromkeys(gene_variants[gene]))

        fout.write(
            f"{gene}\t"
            f"{gene_chr[gene]}\t"
            f"{gene_min_pos[gene]}\t"
            f"{','.join(variants)}\n"
        )

# Report

print("==============================================")
print("SnpEff -> REGENIE conversion completed")
print("==============================================")
print(f"Input variants                : {n_variant}")
print(f"Variants with usable coding ANN: {n_variant_annotated}")
print(f"Variant-gene annotation pairs : {n_variant_gene_pairs}")
print(f"Genes                         : {len(gene_variants)}")
print(f"Missing variant IDs           : {n_missing_id}")
print("")
print(f"Annotation file: {anno_file}")
print(f"Set-list file : {setlist_file}")
