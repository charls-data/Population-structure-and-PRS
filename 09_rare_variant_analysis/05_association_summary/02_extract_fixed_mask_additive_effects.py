#!/usr/bin/env python3
# Extract fixed mask additive effects

import os
import glob
import math

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# SETTINGS

WORK = "./rare_analysis"

MODE_CONFIG = {

    "BT": {
        "ENRICHED_DIR":
            f"{WORK}/regenie_step2_BT_stats_v2_strict_clean/enriched_results_v2",

        "GENE_SUMMARY":
            f"{WORK}/regenie_step2_BT_stats_v2_strict_clean/03_gene_variant_summary.tsv"
    },

    "QT": {
        "ENRICHED_DIR":
            f"{WORK}/regenie_step2_QT_stats_v2_strict_clean/enriched_results_v2",

        "GENE_SUMMARY":
            f"{WORK}/regenie_step2_QT_stats_v2_strict_clean/03_gene_variant_summary.tsv"
    }
}

OUTDIR = f"{WORK}/gene_manhattan_ADD_strict_clean"

os.makedirs(
    OUTDIR,
    exist_ok=True
)

# PRIMARY ANALYSIS DEFINITION

TEST = "ADD"

MASK = "Protein_altering_splice"

AAF_BIN = 0.01

ALPHA = 0.05

# Maximum number of significant genes labelled per plot
MAX_LABELS = 10

# If no significant genes, label top few
TOP_LABEL_IF_NONE = 3

SAVE_PNG = True
SAVE_PDF = True

# PHENOTYPE LABEL MAPPING

PHENO_LABELS = {

    "Cdisease_1":
        "Hypertension",

    "Cdisease_2":
        "Dyslipidemia",

    "Cdisease_3":
        "Diabetes",

    "Cdisease_4":
        "Cancer",

    "Cdisease_5":
        "Lung diseases",

    "Cdisease_6":
        "Liver diseases",

    "Cdisease_7":
        "Heart diseases",

    "Cdisease_8":
        "Stroke",

    "Cdisease_9":
        "Kidney diseases",

    "Cdisease_10":
        "Digestive disease",

    "Cdisease_11":
        "Emotional problems",

    "Cdisease_12_2123":
        "Memory-related disease",

    "Cdisease_13":
        "Atrophy",

    "Cdisease_14":
        "Parkinson disease",

    "Cdisease_15":
        "Arthritis/rheumatism",

    "Cdisease_16":
        "Asthma"
}

def phenotype_label(pheno_code):

    return PHENO_LABELS.get(
        str(pheno_code),
        str(pheno_code)
    )

# GRCh38 chromosome lengths

CHR_LENGTHS = {

    1: 248956422,
    2: 242193529,
    3: 198295559,
    4: 190214555,
    5: 181538259,
    6: 170805979,
    7: 159345973,
    8: 145138636,
    9: 138394717,
    10: 133797422,
    11: 135086622,
    12: 133275309,
    13: 114364328,
    14: 107043718,
    15: 101991189,
    16: 90338345,
    17: 83257441,
    18: 80373285,
    19: 58617616,
    20: 64444167,
    21: 46709983,
    22: 50818468
}

# Genome offsets

CHR_OFFSET = {}

running = 0

for chrom in range(1, 23):

    CHR_OFFSET[chrom] = running

    running += CHR_LENGTHS[chrom]

GENOME_LENGTH = running

CHR_CENTER = {

    chrom:
        CHR_OFFSET[chrom]
        +
        CHR_LENGTHS[chrom] / 2

    for chrom in range(1, 23)
}

# Utilities

def safe_name(x):

    return (
        str(x)
        .replace("/", "_")
        .replace("\\", "_")
        .replace(" ", "_")
        .replace("|", "_")
        .replace(":", "_")
    )

def phenotype_from_file(path):

    x = os.path.basename(path)

    return x.replace(
        ".enriched_v2.tsv.gz",
        ""
    )

def normalize_chr(x):

    if pd.isna(x):
        return np.nan

    s = str(x).strip()

    if s.lower().startswith("chr"):
        s = s[3:]

    try:

        value = int(
            float(s)
        )

    except Exception:

        return np.nan

    if 1 <= value <= 22:
        return value

    return np.nan

def read_enriched(path):

    wanted = [

        "PHENO",
        "GENE",
        "TEST",
        "MASK",
        "AAF_BIN",
        "LOG10P",
        "BETA",
        "SE",
        "N"

    ]

    return pd.read_csv(

        path,

        sep="\t",

        compression="infer",

        usecols=lambda c: c in wanted,

        low_memory=False

    )

def save_figure(
    fig,
    base_path
):

    if SAVE_PNG:

        fig.savefig(

            base_path + ".png",

            dpi=300,

            bbox_inches="tight"

        )

    if SAVE_PDF:

        fig.savefig(

            base_path + ".pdf",

            bbox_inches="tight"

        )

    plt.close(fig)

# Read gene coordinates

def read_gene_coordinates(path):

    df = pd.read_csv(

        path,

        sep="\t",

        low_memory=False

    )

    required = [

        "GENE",
        "SET_CHROM",
        "SET_POS"

    ]

    missing = [

        c
        for c in required
        if c not in df.columns

    ]

    if missing:

        raise RuntimeError(
            f"{path}: missing columns {missing}"
        )

    x = df[

        [
            "GENE",
            "SET_CHROM",
            "SET_POS"
        ]

    ].copy()

    x["CHR"] = (

        x["SET_CHROM"]
        .map(
            normalize_chr
        )

    )

    x["POS"] = pd.to_numeric(

        x["SET_POS"],

        errors="coerce"

    )

    x = x[

        x["CHR"].notna()

        &

        x["POS"].notna()

    ].copy()

    x["CHR"] = (
        x["CHR"]
        .astype(int)
    )

    x["POS"] = (
        x["POS"]
        .astype(int)
    )

    # One coordinate per gene
    x = (

        x.sort_values(
            [
                "CHR",
                "POS"
            ]
        )

        .drop_duplicates(
            "GENE",
            keep="first"
        )

    )

    return x[

        [
            "GENE",
            "CHR",
            "POS"
        ]

    ]

# Prepare one phenotype

def prepare_pheno(
    path,
    gene_coords,
    mode
):

    df = read_enriched(path)

    # Original phenotype code

    if "PHENO" in df.columns:

        vals = (

            df["PHENO"]
            .dropna()
            .astype(str)
            .unique()

        )

        if len(vals) > 0:

            pheno_code = vals[0]

        else:

            pheno_code = phenotype_from_file(path)

    else:

        pheno_code = phenotype_from_file(path)

    # Actual readable phenotype label
    pheno_label = phenotype_label(
        pheno_code
    )

    # Numeric columns

    df["LOG10P"] = pd.to_numeric(

        df["LOG10P"],

        errors="coerce"

    )

    if "BETA" in df.columns:

        df["BETA"] = pd.to_numeric(
            df["BETA"],
            errors="coerce"
        )

    if "SE" in df.columns:

        df["SE"] = pd.to_numeric(
            df["SE"],
            errors="coerce"
        )

    if "N" in df.columns:

        df["N"] = pd.to_numeric(
            df["N"],
            errors="coerce"
        )

    aaf_numeric = pd.to_numeric(

        df["AAF_BIN"],

        errors="coerce"

    )

    # Fixed predefined analysis
    # ADD
    # Protein_altering_splice
    # AAF <= 0.01

    keep = (

        (
            df["TEST"]
            .astype(str)
            ==
            TEST
        )

        &

        (
            df["MASK"]
            .astype(str)
            ==
            MASK
        )

        &

        np.isclose(

            aaf_numeric,

            AAF_BIN,

            equal_nan=False

        )

        &

        df["GENE"].notna()

        &

        df["LOG10P"].notna()

    )

    x = df.loc[
        keep
    ].copy()

    if len(x) == 0:

        print(

            "WARNING:",

            mode,

            pheno_code,

            pheno_label,

            "no matching rows"

        )

        return None

    # Duplicate gene QC

    n_input_rows = len(x)

    n_unique_before = (
        x["GENE"]
        .nunique()
    )

    n_duplicate_rows = (
        n_input_rows
        -
        n_unique_before
    )

    # Fixed TEST x MASK x AAF should normally be
    # one row per gene.
    # If duplicate exists, keep strongest.
    x = (

        x.sort_values(

            "LOG10P",

            ascending=False

        )

        .drop_duplicates(

            "GENE",

            keep="first"

        )

    )

    # Remove original PHENO column to prevent duplicate
    # insertion downstream.
    x = x.drop(

        columns=[
            "PHENO"
        ],

        errors="ignore"

    )

    # Add genomic coordinates

    x = x.merge(

        gene_coords,

        on="GENE",

        how="inner"

    )

    x = x[

        x["CHR"].between(
            1,
            22
        )

    ].copy()

    # Cumulative genomic coordinate

    x["BP_CUM"] = [

        CHR_OFFSET[int(chrom)]
        +
        float(pos)

        for chrom, pos
        in zip(
            x["CHR"],
            x["POS"]
        )

    ]

    x = (

        x.sort_values(
            [
                "CHR",
                "POS"
            ]
        )

        .reset_index(
            drop=True
        )

    )

    n_genes = len(x)

    if n_genes == 0:

        print(

            "WARNING:",

            mode,

            pheno_code,

            "no genes after coordinate merge"

        )

        return None

    # Bonferroni threshold
    # One predefined test per gene

    bonf_p = (
        ALPHA
        /
        n_genes
    )

    bonf_logp = (
        -math.log10(
            bonf_p
        )
    )

    x["PASS_BONF"] = (

        x["LOG10P"]
        >=
        bonf_logp

    )

    # Top gene

    top = (

        x.sort_values(

            "LOG10P",

            ascending=False

        )

        .iloc[0]

    )

    summary = {

        "MODE":
            mode,

        "PHENO_CODE":
            pheno_code,

        "PHENO_LABEL":
            pheno_label,

        "TEST":
            TEST,

        "MASK":
            MASK,

        "AAF_BIN":
            AAF_BIN,

        "N_INPUT_ROWS":
            n_input_rows,

        "N_DUPLICATE_GENE_ROWS":
            n_duplicate_rows,

        "N_GENES_PLOTTED":
            n_genes,

        "BONFERRONI_P":
            bonf_p,

        "BONFERRONI_LOG10P":
            bonf_logp,

        "N_SIGNIFICANT_GENES":
            int(
                x["PASS_BONF"].sum()
            ),

        "TOP_GENE":
            top["GENE"],

        "TOP_CHR":
            int(
                top["CHR"]
            ),

        "TOP_POS":
            int(
                top["POS"]
            ),

        "TOP_LOG10P":
            float(
                top["LOG10P"]
            )

    }

    return (

        pheno_code,

        pheno_label,

        x,

        summary

    )

# Manhattan plot

def plot_manhattan(

    mode,

    pheno_code,

    pheno_label,

    df,

    summary,

    outdir

):

    fig, ax = plt.subplots(

        figsize=(
            16,
            6.5
        )

    )

    # Alternating chromosome colors

    chromosome_colors = [

        "#2878B5",

        "#A7A7A7"

    ]

    for chrom in range(
        1,
        23
    ):

        g = df[
            df["CHR"]
            ==
            chrom
        ]

        if len(g) == 0:
            continue

        ax.scatter(

            g["BP_CUM"],

            g["LOG10P"],

            s=11,

            alpha=0.75,

            linewidths=0,

            color=
                chromosome_colors[
                    (chrom - 1) % 2
                ],

            rasterized=True

        )

    # Bonferroni line

    threshold = summary[
        "BONFERRONI_LOG10P"
    ]

    ax.axhline(

        threshold,

        linestyle="--",

        linewidth=1.2,

        color="black",

        label=(

            "Bonferroni "

            f"P={summary['BONFERRONI_P']:.2e}"

        )

    )

    # Significant genes

    sig = (

        df[
            df["PASS_BONF"]
        ]

        .sort_values(

            "LOG10P",

            ascending=False

        )

        .copy()

    )

    if len(sig) > 0:

        ax.scatter(

            sig["BP_CUM"],

            sig["LOG10P"],

            s=30,

            color="crimson",

            linewidths=0,

            zorder=4

        )

        labels = sig.head(
            MAX_LABELS
        )

    else:

        labels = (

            df.sort_values(

                "LOG10P",

                ascending=False

            )

            .head(
                TOP_LABEL_IF_NONE
            )

        )

    # Gene labels

    for i, row in enumerate(
        labels.itertuples()
    ):

        vertical_offset = (
            7
            +
            (i % 3) * 6
        )

        ax.annotate(

            str(
                row.GENE
            ),

            xy=(

                row.BP_CUM,

                row.LOG10P

            ),

            xytext=(

                2,

                vertical_offset

            ),

            textcoords=
                "offset points",

            fontsize=8,

            rotation=35,

            ha="left",

            va="bottom"

        )

    # Chromosome axis

    ax.set_xticks(

        [
            CHR_CENTER[c]
            for c in range(
                1,
                23
            )
        ]

    )

    ax.set_xticklabels(

        [
            str(c)
            for c in range(
                1,
                23
            )
        ]

    )

    ax.set_xlim(
        0,
        GENOME_LENGTH
    )

    ax.set_xlabel(
        "Chromosome"
    )

    ax.set_ylabel(
        r"$-\log_{10}(P)$"
    )

    # Plot title uses readable phenotype

    if pheno_code != pheno_label:

        title_pheno = (
            f"{pheno_label} "
            f"({pheno_code})"
        )

    else:

        title_pheno = pheno_label

    ax.set_title(

        f"{mode}: {title_pheno}\n"
        f"{TEST}, {MASK}, AAF ≤ {AAF_BIN}"

    )

    ax.legend(

        frameon=False,

        loc="upper right"

    )

    ax.spines[
        "top"
    ].set_visible(
        False
    )

    ax.spines[
        "right"
    ].set_visible(
        False
    )

    ax.grid(

        axis="y",

        alpha=0.15

    )

    fig.tight_layout()

    # File name
    # Cdisease retains both code + actual label
    # to avoid duplicate filenames.

    if pheno_code != pheno_label:

        plot_name = (

            f"{pheno_code}_"
            f"{pheno_label}"

        )

    else:

        plot_name = pheno_code

    base = os.path.join(

        outdir,

        safe_name(
            plot_name
        )

    )

    save_figure(

        fig,

        base

    )

# MAIN

all_summary = []

all_top_hits = []

all_plot_input = []

for mode, cfg in MODE_CONFIG.items():

    print()
    print(
        "=" * 70
    )

    print(
        "MODE:",
        mode
    )

    print(
        "=" * 70
    )

    enriched_dir = cfg[
        "ENRICHED_DIR"
    ]

    gene_summary_path = cfg[
        "GENE_SUMMARY"
    ]

    gene_coords = read_gene_coordinates(
        gene_summary_path
    )

    print(

        "Gene coordinates:",

        len(
            gene_coords
        )

    )

    files = sorted(

        glob.glob(

            os.path.join(

                enriched_dir,

                "*.enriched_v2.tsv.gz"

            )

        )

    )

    if not files:

        raise RuntimeError(

            f"No enriched results found in {enriched_dir}"

        )

    print(

        "Phenotypes:",

        len(files)

    )

    mode_outdir = os.path.join(

        OUTDIR,

        mode

    )

    os.makedirs(

        mode_outdir,

        exist_ok=True

    )

    # Phenotype loop

    for index, path in enumerate(
        files,
        start=1
    ):

        result = prepare_pheno(

            path,

            gene_coords,

            mode

        )

        if result is None:
            continue

        (
            pheno_code,
            pheno_label,
            df,
            summary
        ) = result

        print(

            f"[{index}/{len(files)}]",

            f"{pheno_code} -> {pheno_label}",

            "genes=",
            len(df),

            "sig=",
            summary[
                "N_SIGNIFICANT_GENES"
            ],

            "top=",
            summary[
                "TOP_GENE"
            ],

            "logP=",
            round(
                summary[
                    "TOP_LOG10P"
                ],
                3
            )

        )

        # Plot

        plot_manhattan(

            mode,

            pheno_code,

            pheno_label,

            df,

            summary,

            mode_outdir

        )

        # Combined plotting input

        out = df.copy()

        out = out.drop(

            columns=[
                "MODE",
                "PHENO",
                "PHENO_CODE",
                "PHENO_LABEL"
            ],

            errors="ignore"

        )

        out.insert(

            0,

            "PHENO_LABEL",

            pheno_label

        )

        out.insert(

            0,

            "PHENO_CODE",

            pheno_code

        )

        out.insert(

            0,

            "MODE",

            mode

        )

        all_plot_input.append(
            out
        )

        # Summary

        all_summary.append(
            summary
        )

        # Significant/top-hit table

        sig = df[
            df["PASS_BONF"]
        ].copy()

        if len(sig) > 0:

            sig[
                "STATUS"
            ] = (
                "BONFERRONI_SIGNIFICANT"
            )

        else:

            sig = (

                df.sort_values(

                    "LOG10P",

                    ascending=False

                )

                .head(10)

                .copy()

            )

            sig[
                "STATUS"
            ] = (
                "TOP_NON_SIGNIFICANT"
            )

        sig = sig.drop(

            columns=[
                "MODE",
                "PHENO",
                "PHENO_CODE",
                "PHENO_LABEL"
            ],

            errors="ignore"

        )

        sig.insert(

            0,

            "PHENO_LABEL",

            pheno_label

        )

        sig.insert(

            0,

            "PHENO_CODE",

            pheno_code

        )

        sig.insert(

            0,

            "MODE",

            mode

        )

        all_top_hits.append(
            sig
        )

# Write summary

summary_df = pd.DataFrame(
    all_summary
)

summary_df.to_csv(

    os.path.join(

        OUTDIR,

        "manhattan_summary.tsv"

    ),

    sep="\t",

    index=False

)

# Write top hits

if all_top_hits:

    top_hits_df = pd.concat(

        all_top_hits,

        ignore_index=True

    )

    top_hits_df.to_csv(

        os.path.join(

            OUTDIR,

            "manhattan_top_hits.tsv"

        ),

        sep="\t",

        index=False

    )

# Complete plotting input

if all_plot_input:

    plot_input_df = pd.concat(

        all_plot_input,

        ignore_index=True

    )

    plot_input_df.to_csv(

        os.path.join(

            OUTDIR,

            "manhattan_plot_input.tsv.gz"

        ),

        sep="\t",

        index=False,

        compression="gzip"

    )

# Cross-phenotype significant gene summary

if all_top_hits:

    significant_only = top_hits_df[

        top_hits_df[
            "STATUS"
        ]
        ==
        "BONFERRONI_SIGNIFICANT"

    ].copy()

    if len(significant_only) > 0:

        # One gene can be significant for multiple phenotypes

        gene_summary = (

            significant_only.groupby(
                [
                    "MODE",
                    "GENE"
                ]
            )

            .agg(

                N_PHENOTYPES=(
                    "PHENO_CODE",
                    "nunique"
                ),

                MAX_LOG10P=(
                    "LOG10P",
                    "max"
                )

            )

            .reset_index()

        )

        # List phenotype codes

        phenotype_codes = (

            significant_only.groupby(
                [
                    "MODE",
                    "GENE"
                ]
            )[
                "PHENO_CODE"
            ]

            .apply(
                lambda x:
                    ";".join(
                        sorted(
                            set(
                                x.astype(str)
                            )
                        )
                    )
            )

            .reset_index(
                name=
                "PHENOTYPE_CODES"
            )

        )

        # List phenotype readable names

        phenotype_labels = (

            significant_only.groupby(
                [
                    "MODE",
                    "GENE"
                ]
            )[
                "PHENO_LABEL"
            ]

            .apply(
                lambda x:
                    ";".join(
                        sorted(
                            set(
                                x.astype(str)
                            )
                        )
                    )
            )

            .reset_index(
                name=
                "PHENOTYPE_LABELS"
            )

        )

        gene_summary = (

            gene_summary

            .merge(

                phenotype_codes,

                on=[
                    "MODE",
                    "GENE"
                ],

                how="left"

            )

            .merge(

                phenotype_labels,

                on=[
                    "MODE",
                    "GENE"
                ],

                how="left"

            )

        )

        gene_summary = (

            gene_summary.sort_values(

                [
                    "MODE",
                    "N_PHENOTYPES",
                    "MAX_LOG10P"
                ],

                ascending=[
                    True,
                    False,
                    False
                ]

            )

        )

        gene_summary.to_csv(

            os.path.join(

                OUTDIR,

                "manhattan_significant_unique_genes.tsv"

            ),

            sep="\t",

            index=False

        )

# Phenotype mapping table

mapping_rows = []

for code, label in PHENO_LABELS.items():

    mapping_rows.append({

        "PHENO_CODE":
            code,

        "PHENO_LABEL":
            label

    })

pd.DataFrame(
    mapping_rows
).to_csv(

    os.path.join(

        OUTDIR,

        "phenotype_name_mapping.tsv"

    ),

    sep="\t",

    index=False

)

# DONE

print()
print(
    "=" * 70
)

print(
    "GENE MANHATTAN FINISHED"
)

print(
    "=" * 70
)

print(
    "Output directory:",
    OUTDIR
)

print()
print(
    "Main outputs:"
)

print(
    "  manhattan_summary.tsv"
)

print(
    "  manhattan_top_hits.tsv"
)

print(
    "  manhattan_plot_input.tsv.gz"
)

print(
    "  manhattan_significant_unique_genes.tsv"
)

print(
    "  phenotype_name_mapping.tsv"
)
