#!/usr/bin/env python3
# Correct gene tests and select associations

import os
import re
import glob
import gzip
import math
from collections import defaultdict

import numpy as np
import pandas as pd

# SETTINGS

WORK = "./rare_analysis"

MODE_CONFIG = {
    "BT": {
        "MERGED_DIR": f"{WORK}/regenie_step2_BT_strict_clean_merged",
        "OUTDIR": f"{WORK}/regenie_step2_BT_stats_v2_strict_clean",
        "PREFIX": "rare_BT_"
    },

    "QT": {
        "MERGED_DIR": f"{WORK}/regenie_step2_QT_strict_clean_merged",
        "OUTDIR": f"{WORK}/regenie_step2_QT_stats_v2_strict_clean",
        "PREFIX": "rare_QT_"
    }
}

GENE_DIR = f"{WORK}/batch_variant_QC_strict/batch_clean"

SETLIST = f"{GENE_DIR}/regenie.setlist.txt"
ANNOTATION = f"{GENE_DIR}/regenie.annotation.txt"
MASK_DEF = f"{GENE_DIR}/regenie.masks.txt"

ALPHA = 0.05

# Allele-frequency bins used for gene tests.
# Longest matching suffix will be used.
AAF_BINS = [
    "singleton",
    "0.0001",
    "0.001",
    "0.01",
    "all"
]

# Utilities

def open_text(path):

    if path.endswith(".gz"):
        return gzip.open(path, "rt")

    return open(path, "rt")

def find_header_line(path):

    with open_text(path) as f:

        for i, line in enumerate(f):

            s = line.strip()

            if not s:
                continue

            first = s.split()[0]

            if first in ("CHROM", "#CHROM"):
                return i

    raise RuntimeError(
        f"Could not locate REGENIE header: {path}"
    )

def read_regenie(path):

    skip = find_header_line(path)

    df = pd.read_csv(
        path,
        sep=r"\s+",
        skiprows=skip,
        compression="infer",
        dtype=str,
        low_memory=False
    )

    if "#CHROM" in df.columns:
        df = df.rename(columns={"#CHROM": "CHROM"})

    return df

def bh_fdr(p):

    p = np.asarray(p, dtype=float)

    q = np.full(len(p), np.nan)

    valid = np.isfinite(p)

    pv = p[valid]

    if len(pv) == 0:
        return q

    order = np.argsort(pv)

    ranked = pv[order]

    m = len(ranked)

    qq = ranked * m / np.arange(1, m + 1)

    qq = np.minimum.accumulate(
        qq[::-1]
    )[::-1]

    qq = np.minimum(
        qq,
        1.0
    )

    out = np.empty(m)

    out[order] = qq

    q[valid] = out

    return q

def logp_to_p(logp):

    x = np.asarray(
        logp,
        dtype=float
    )

    out = np.full(
        len(x),
        np.nan
    )

    ok = np.isfinite(x)

    out[ok] = np.power(
        10.0,
        -np.clip(
            x[ok],
            0,
            300
        )
    )

    return out

def p_string_from_log10(x):

    if pd.isna(x):
        return "NA"

    x = float(x)

    if x <= 0:
        return "1"

    if x < 300:
        return f"{10 ** (-x):.6g}"

    exp = int(math.floor(x))

    mantissa = 10 ** (
        exp - x
    )

    return f"{mantissa:.5f}e-{exp}"

# Correct MASK / AAF parser

def parse_mask_aaf(value):

    if pd.isna(value):
        return ("NA", "NA")

    s = str(value)

    # IMPORTANT:
    # Example:
    # LoF.0.01
    # must become:
    # MASK = LoF
    # AAF  = 0.01
    # We therefore match known AAF suffixes,
    # rather than splitting by ".".

    for aaf in sorted(
        AAF_BINS,
        key=len,
        reverse=True
    ):

        suffix = "." + aaf

        if s.endswith(suffix):

            mask = s[
                : -len(suffix)
            ]

            return (
                mask,
                aaf
            )

    # If no known suffix found
    return (
        s,
        "NA"
    )

def classify_test(test):

    x = str(test).upper()

    if x == "ADD":
        return "BURDEN"

    if (
        "SKAT" in x
        or "ACAT" in x
    ):
        return "OMNIBUS"

    return "OTHER"

def phenotype_from_filename(
    path,
    prefix
):

    x = os.path.basename(path)

    x = re.sub(
        r"\.regenie(\.gz)?$",
        "",
        x
    )

    if x.startswith(prefix):
        x = x[len(prefix):]

    return x

# Read gene set information

print("Reading set list...")

set_info = {}

set_order = []

with open_text(SETLIST) as f:

    for line in f:

        if not line.strip():
            continue

        x = line.rstrip().split()

        gene = x[0]

        chrom = (
            x[1]
            if len(x) > 1
            else "NA"
        )

        pos = (
            x[2]
            if len(x) > 2
            else "NA"
        )

        variants = []

        if len(x) > 3:

            variants = [
                y
                for y in x[3].split(",")
                if y
            ]

        set_info[gene] = {
            "SET_CHROM": chrom,
            "SET_POS": pos,
            "N_SET_VARIANTS": len(
                variants
            )
        }

        set_order.append(
            gene
        )

set_names = set(
    set_info.keys()
)

N_GENES = len(
    set_names
)

GENE_REFERENCE_P = (
    ALPHA / N_GENES
)

GENE_REFERENCE_LOG10 = (
    -math.log10(
        GENE_REFERENCE_P
    )
)

print(
    "Genes:",
    N_GENES
)

print(
    "Gene reference threshold:",
    GENE_REFERENCE_P
)

# Annotation summary

print("Reading annotation...")

anno_counts = defaultdict(
    lambda: defaultdict(int)
)

categories = set()

with open_text(ANNOTATION) as f:

    for line in f:

        if not line.strip():
            continue

        x = line.rstrip().split()

        if len(x) < 3:
            continue

        variant = x[0]

        gene = x[1]

        category = x[2]

        anno_counts[gene]["TOTAL"] += 1

        anno_counts[gene][category] += 1

        categories.add(
            category
        )

categories = sorted(
    categories
)

annotation_rows = []

for gene in set_order:

    row = {
        "GENE": gene,
        **set_info[gene],
        "N_ANNOT_ROWS":
            anno_counts[gene]["TOTAL"]
    }

    for c in categories:

        row[
            "N_" + c
        ] = anno_counts[gene][c]

    annotation_rows.append(
        row
    )

annotation_summary = pd.DataFrame(
    annotation_rows
)

# Gene mapping

def map_gene_from_id(
    variant_id
):

    if pd.isna(variant_id):
        return None

    s = str(
        variant_id
    )

    if s in set_names:
        return s

    pieces = s.split(".")

    # longest-prefix search
    for k in range(
        len(pieces),
        0,
        -1
    ):

        candidate = ".".join(
            pieces[:k]
        )

        if candidate in set_names:
            return candidate

    return None

# Process each mode

for MODE, cfg in MODE_CONFIG.items():

    print()
    print("=" * 70)
    print("PROCESSING", MODE)
    print("=" * 70)

    MERGED_DIR = cfg[
        "MERGED_DIR"
    ]

    OUTDIR = cfg[
        "OUTDIR"
    ]

    PREFIX = cfg[
        "PREFIX"
    ]

    os.makedirs(
        OUTDIR,
        exist_ok=True
    )

    ENRICHED_DIR = os.path.join(
        OUTDIR,
        "enriched_results_v2"
    )

    os.makedirs(
        ENRICHED_DIR,
        exist_ok=True
    )

    annotation_summary.to_csv(
        os.path.join(
            OUTDIR,
            "03_gene_variant_summary.tsv"
        ),
        sep="\t",
        index=False
    )

    # Result collectors

    overview_all = []

    threshold_all = []

    test_summary_all = []

    mask_summary_all = []

    gene_best_all = []

    omnibus_best_all = []

    burden_best_all = []

    strict_gene_all = []

    candidate_gene_all = []

    files = sorted(
        glob.glob(
            os.path.join(
                MERGED_DIR,
                "*.regenie"
            )
        )
        +
        glob.glob(
            os.path.join(
                MERGED_DIR,
                "*.regenie.gz"
            )
        )
    )

    if not files:

        raise RuntimeError(
            f"No merged result files in {MERGED_DIR}"
        )

    print(
        "Phenotype files:",
        len(files)
    )

    # Phenotype loop

    for file_index, path in enumerate(
        files,
        start=1
    ):

        PHENO = phenotype_from_filename(
            path,
            PREFIX
        )

        print(
            f"[{file_index}/{len(files)}]",
            PHENO
        )

        df = read_regenie(
            path
        )

        required = [
            "CHROM",
            "GENPOS",
            "ID",
            "TEST",
            "LOG10P"
        ]

        missing = [
            c
            for c in required
            if c not in df.columns
        ]

        if missing:

            raise RuntimeError(
                f"{path}: missing {missing}"
            )

        # Numeric columns

        for c in [
            "GENPOS",
            "A1FREQ",
            "N",
            "BETA",
            "SE",
            "CHISQ",
            "LOG10P"
        ]:

            if c in df.columns:

                df[c] = pd.to_numeric(
                    df[c],
                    errors="coerce"
                )

        df.insert(
            0,
            "PHENO",
            PHENO
        )

        # Gene

        df["GENE"] = (
            df["ID"]
            .map(
                map_gene_from_id
            )
        )

        # Test class

        df["RESULT_CLASS"] = (
            df["TEST"]
            .map(
                classify_test
            )
        )

        # Correct MASK/AAF

        if "ALLELE1" in df.columns:

            tmp = (
                df["ALLELE1"]
                .apply(
                    parse_mask_aaf
                )
            )

            df["MASK"] = [
                x[0]
                for x in tmp
            ]

            df["AAF_BIN"] = [
                x[1]
                for x in tmp
            ]

        else:

            df["MASK"] = "NA"
            df["AAF_BIN"] = "NA"

        # P approximation

        df["P_APPROX"] = logp_to_p(
            df["LOG10P"]
        )

        df["P_SCI"] = [
            p_string_from_log10(x)
            for x in df["LOG10P"]
        ]

        valid = (
            df["LOG10P"]
            .notna()
            &
            df["GENE"]
            .notna()
        )

        N_VALID_ROWS = int(
            valid.sum()
        )

        # Global row Bonferroni

        ROW_BONF_P = (
            ALPHA / N_VALID_ROWS
        )

        ROW_BONF_LOG10 = (
            -math.log10(
                ROW_BONF_P
            )
        )

        df[
            "PASS_GLOBAL_ROW_BONF"
        ] = (
            df["LOG10P"]
            >= ROW_BONF_LOG10
        )

        # Old gene-reference threshold
        # Keep this ONLY as exploratory/reference.

        df[
            "PASS_GENE_REFERENCE_RAW_ROW"
        ] = (
            df["LOG10P"]
            >= GENE_REFERENCE_LOG10
        )

        # Effect estimates

        if (
            "BETA" in df.columns
            and
            "SE" in df.columns
        ):

            if MODE == "BT":

                df["OR"] = np.exp(
                    np.clip(
                        df["BETA"],
                        -700,
                        700
                    )
                )

                df["OR_CI95_LOW"] = np.exp(
                    np.clip(
                        df["BETA"]
                        - 1.96 * df["SE"],
                        -700,
                        700
                    )
                )

                df["OR_CI95_HIGH"] = np.exp(
                    np.clip(
                        df["BETA"]
                        + 1.96 * df["SE"],
                        -700,
                        700
                    )
                )

            else:

                df["BETA_CI95_LOW"] = (
                    df["BETA"]
                    - 1.96 * df["SE"]
                )

                df["BETA_CI95_HIGH"] = (
                    df["BETA"]
                    + 1.96 * df["SE"]
                )

        # One corrected result per gene

        gv = df.loc[
            valid
        ].copy()

        grp = gv.groupby(
            "GENE"
        )

        idx = (
            grp["LOG10P"]
            .idxmax()
        )

        gene_best = df.loc[
            idx
        ].copy()

        n_gene_rows = (
            grp.size()
        )

        gene_best[
            "N_TEST_ROWS_GENE"
        ] = (
            gene_best["GENE"]
            .map(
                n_gene_rows
            )
        )

        # Within-gene Bonferroni:
        # p_gene = min(p_row) * N_tests_gene
        # in log10 space:
        # -log10(p_gene)
        # = maxLOG10P - log10(N_tests_gene)

        gene_best[
            "GENE_BONF_LOG10P"
        ] = np.maximum(
            gene_best["LOG10P"]
            -
            np.log10(
                gene_best[
                    "N_TEST_ROWS_GENE"
                ]
            ),
            0
        )

        gene_best[
            "GENE_BONF_P_APPROX"
        ] = logp_to_p(
            gene_best[
                "GENE_BONF_LOG10P"
            ]
        )

        gene_best[
            "GENE_BONF_P_SCI"
        ] = [
            p_string_from_log10(x)
            for x in gene_best[
                "GENE_BONF_LOG10P"
            ]
        ]

        # Hierarchical Bonferroni:
        # within gene:
        #   correction for multiple rows
        # then across distinct genes in the filtered set list
        #   0.05 / Ngenes

        gene_best[
            "PASS_HIERARCHICAL_BONF"
        ] = (
            gene_best[
                "GENE_BONF_LOG10P"
            ]
            >=
            GENE_REFERENCE_LOG10
        )

        gene_best[
            "Q_GENE_BONF_BH"
        ] = bh_fdr(
            gene_best[
                "GENE_BONF_P_APPROX"
            ]
        )

        gene_best[
            "PASS_GENE_BONF_FDR05"
        ] = (
            gene_best[
                "Q_GENE_BONF_BH"
            ]
            <= 0.05
        )

        gene_best_all.append(
            gene_best
        )

        strict_gene_all.append(
            gene_best[
                gene_best[
                    "PASS_HIERARCHICAL_BONF"
                ]
            ].copy()
        )

        # Exploratory candidate genes:
        # any raw result P < 0.05/Ngenes

        candidate_genes = set(
            df.loc[
                df[
                    "PASS_GENE_REFERENCE_RAW_ROW"
                ],
                "GENE"
            ]
            .dropna()
            .unique()
        )

        candidate_gene_all.append(
            gene_best[
                gene_best[
                    "GENE"
                ].isin(
                    candidate_genes
                )
            ].copy()
        )

        # Omnibus: one row per gene

        omni = gv[
            gv[
                "RESULT_CLASS"
            ]
            ==
            "OMNIBUS"
        ].copy()

        if len(omni):

            og = omni.groupby(
                "GENE"
            )

            oi = (
                og["LOG10P"]
                .idxmax()
            )

            ob = df.loc[
                oi
            ].copy()

            nrows = og.size()

            ob[
                "N_OMNIBUS_ROWS_GENE"
            ] = (
                ob["GENE"]
                .map(nrows)
            )

            ob[
                "OMNIBUS_GENE_BONF_LOG10P"
            ] = np.maximum(
                ob["LOG10P"]
                -
                np.log10(
                    ob[
                        "N_OMNIBUS_ROWS_GENE"
                    ]
                ),
                0
            )

            omnibus_best_all.append(
                ob
            )

        # Burden: one row per gene

        burden = gv[
            gv[
                "RESULT_CLASS"
            ]
            ==
            "BURDEN"
        ].copy()

        if len(burden):

            bg = burden.groupby(
                "GENE"
            )

            bi = (
                bg["LOG10P"]
                .idxmax()
            )

            bb = df.loc[
                bi
            ].copy()

            nrows = bg.size()

            bb[
                "N_BURDEN_ROWS_GENE"
            ] = (
                bb["GENE"]
                .map(nrows)
            )

            bb[
                "BURDEN_GENE_BONF_LOG10P"
            ] = np.maximum(
                bb["LOG10P"]
                -
                np.log10(
                    bb[
                        "N_BURDEN_ROWS_GENE"
                    ]
                ),
                0
            )

            burden_best_all.append(
                bb
            )

        # Test-type summary

        for test, g in gv.groupby(
            "TEST"
        ):

            tested_genes = int(
                g["GENE"]
                .nunique()
            )

            strict_rows = g[
                g[
                    "PASS_GLOBAL_ROW_BONF"
                ]
            ]

            candidate_rows = g[
                g[
                    "PASS_GENE_REFERENCE_RAW_ROW"
                ]
            ]

            strict_genes = int(
                strict_rows[
                    "GENE"
                ].nunique()
            )

            candidate_genes_n = int(
                candidate_rows[
                    "GENE"
                ].nunique()
            )

            test_summary_all.append({

                "PHENO": PHENO,

                "TEST": test,

                "N_ROWS_TESTED":
                    len(g),

                "N_UNIQUE_GENES_TESTED":
                    tested_genes,

                "N_ROWS_GLOBAL_BONF":
                    len(strict_rows),

                "N_UNIQUE_GENES_GLOBAL_BONF":
                    strict_genes,

                "PCT_GENES_GLOBAL_BONF":
                    (
                        100
                        * strict_genes
                        / tested_genes
                        if tested_genes
                        else np.nan
                    ),

                "N_ROWS_GENE_REFERENCE":
                    len(candidate_rows),

                "N_UNIQUE_GENES_GENE_REFERENCE":
                    candidate_genes_n,

                "PCT_GENES_GENE_REFERENCE":
                    (
                        100
                        * candidate_genes_n
                        / tested_genes
                        if tested_genes
                        else np.nan
                    )

            })

        # MASK × AAF summary

        for (
            mask,
            aaf
        ), g in gv.groupby(
            [
                "MASK",
                "AAF_BIN"
            ],
            dropna=False
        ):

            strict_rows = g[
                g[
                    "PASS_GLOBAL_ROW_BONF"
                ]
            ]

            cand_rows = g[
                g[
                    "PASS_GENE_REFERENCE_RAW_ROW"
                ]
            ]

            mask_summary_all.append({

                "PHENO":
                    PHENO,

                "MASK":
                    mask,

                "AAF_BIN":
                    aaf,

                "N_ROWS_TESTED":
                    len(g),

                "N_UNIQUE_GENES_TESTED":
                    g[
                        "GENE"
                    ].nunique(),

                "N_ROWS_GLOBAL_BONF":
                    len(
                        strict_rows
                    ),

                "N_UNIQUE_GENES_GLOBAL_BONF":
                    strict_rows[
                        "GENE"
                    ].nunique(),

                "N_ROWS_GENE_REFERENCE":
                    len(
                        cand_rows
                    ),

                "N_UNIQUE_GENES_GENE_REFERENCE":
                    cand_rows[
                        "GENE"
                    ].nunique()

            })

        # Overview

        best_gene_idx = (
            gene_best[
                "GENE_BONF_LOG10P"
            ].idxmax()
        )

        best_gene_row = (
            gene_best.loc[
                best_gene_idx
            ]
        )

        overview_all.append({

            "PHENO":
                PHENO,

            "MODE":
                MODE,

            "N_RESULT_ROWS":
                len(df),

            "N_VALID_ROWS":
                N_VALID_ROWS,

            "N_UNIQUE_GENES_TESTED":
                gene_best[
                    "GENE"
                ].nunique(),

            "BEST_GENE":
                best_gene_row[
                    "GENE"
                ],

            "BEST_TEST":
                best_gene_row[
                    "TEST"
                ],

            "BEST_MASK":
                best_gene_row[
                    "MASK"
                ],

            "BEST_AAF_BIN":
                best_gene_row[
                    "AAF_BIN"
                ],

            "BEST_RAW_LOG10P":
                best_gene_row[
                    "LOG10P"
                ],

            "BEST_GENE_BONF_LOG10P":
                best_gene_row[
                    "GENE_BONF_LOG10P"
                ],

            "BEST_GENE_BONF_P":
                best_gene_row[
                    "GENE_BONF_P_SCI"
                ],

            "N_GENES_HIERARCHICAL_BONF":
                int(
                    gene_best[
                        "PASS_HIERARCHICAL_BONF"
                    ].sum()
                ),

            "N_GENES_GENE_BONF_FDR05":
                int(
                    gene_best[
                        "PASS_GENE_BONF_FDR05"
                    ].sum()
                ),

            "N_UNIQUE_GENES_ANY_RAW_ROW_GENE_REFERENCE":
                len(
                    candidate_genes
                )

        })

        threshold_all.append({

            "PHENO":
                PHENO,

            "N_GENES":
                N_GENES,

            "GENE_REFERENCE_P":
                GENE_REFERENCE_P,

            "GENE_REFERENCE_LOG10P":
                GENE_REFERENCE_LOG10,

            "N_VALID_RESULT_ROWS":
                N_VALID_ROWS,

            "GLOBAL_ROW_BONF_P":
                ROW_BONF_P,

            "GLOBAL_ROW_BONF_LOG10P":
                ROW_BONF_LOG10

        })

        # Save corrected row-level result

        df.to_csv(
            os.path.join(
                ENRICHED_DIR,
                f"{PHENO}.enriched_v2.tsv.gz"
            ),
            sep="\t",
            index=False,
            compression="gzip"
        )

    # Combine

    def combine(items):

        good = [
            x
            for x in items
            if len(x)
        ]

        if not good:
            return pd.DataFrame()

        return pd.concat(
            good,
            ignore_index=True
        )

    pd.DataFrame(
        overview_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "00_analysis_overview.tsv"
        ),
        sep="\t",
        index=False
    )

    pd.DataFrame(
        threshold_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "01_significance_thresholds.tsv"
        ),
        sep="\t",
        index=False
    )

    pd.DataFrame(
        test_summary_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "02_test_type_summary.tsv"
        ),
        sep="\t",
        index=False
    )

    pd.DataFrame(
        mask_summary_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "04_mask_aaf_summary.tsv"
        ),
        sep="\t",
        index=False
    )

    combine(
        gene_best_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "05_gene_best_corrected.tsv"
        ),
        sep="\t",
        index=False
    )

    combine(
        omnibus_best_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "06_omnibus_best_per_gene.tsv"
        ),
        sep="\t",
        index=False
    )

    combine(
        burden_best_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "07_burden_best_per_gene.tsv"
        ),
        sep="\t",
        index=False
    )

    combine(
        strict_gene_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "08_significant_genes_hierarchical_bonf.tsv"
        ),
        sep="\t",
        index=False
    )

    combine(
        candidate_gene_all
    ).to_csv(
        os.path.join(
            OUTDIR,
            "09_candidate_genes_gene_reference.tsv"
        ),
        sep="\t",
        index=False
    )

    print()
    print(
        MODE,
        "finished:",
        OUTDIR
    )

print()
print("=" * 70)
print("ALL DONE")
print("=" * 70)
