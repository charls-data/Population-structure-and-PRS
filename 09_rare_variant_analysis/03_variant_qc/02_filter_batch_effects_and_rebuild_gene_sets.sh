#!/usr/bin/env bash
# Filter batch effects and rebuild gene sets

set -eu

# USER SETTINGS

WORK=./rare_analysis

# Existing GIAB-strict burden dataset

STRICT_DIR=${WORK}/giab_highconf_burden/strict

INPUT_PGEN=${STRICT_DIR}/rare_burden_strict

ANNOTATION=${STRICT_DIR}/regenie.annotation.txt
SETLIST=${STRICT_DIR}/regenie.setlist.txt
MASKS=${STRICT_DIR}/regenie.masks.txt

# Batch1 PLINK FAM
# column 1 = FID
# column 2 = IID
# We use column 2 (IID) to identify batch1.
# Then we recover CURRENT FID/IID from strict PSAM.

BATCH1_FAM=${WORK}/input/batch1.psam

# Output

OUTROOT=${WORK}/batch_variant_QC_strict

mkdir -p "${OUTROOT}"

# QC thresholds
# HIGH:
#   automatically excluded from batch-cleaned dataset
# MEDIUM:
#   reported for review, NOT excluded

MIN_TOTAL_AC=10

HIGH_MAJOR_ALT_FRAC=0.95
HIGH_AF_RATIO=5
HIGH_P=3e-8

MEDIUM_MAJOR_ALT_FRAC=0.90
MEDIUM_AF_RATIO=3
MEDIUM_P=1e-5

# Basic input checks

for f in \
    "${INPUT_PGEN}.pgen" \
    "${INPUT_PGEN}.pvar" \
    "${INPUT_PGEN}.psam" \
    "${ANNOTATION}" \
    "${SETLIST}" \
    "${MASKS}" \
    "${BATCH1_FAM}"
do

    if [ ! -s "${f}" ]; then
        echo "ERROR: missing input:"
        echo "${f}"
        exit 1
    fi

done

if ! command -v plink2 >/dev/null 2>&1; then
    echo "ERROR: plink2 not found in PATH"
    exit 1
fi

# STEP 1
# Match batch1.fam IID against current strict PSAM.
# IMPORTANT:
# Output keep files use CURRENT PSAM FID + IID.
# This avoids the previous problem where a one-column IID file
# failed to match the --double-id PGEN.

echo
echo "============================================================"
echo "STEP 1: build two-column batch keep files"
echo "============================================================"

python - \
    "${INPUT_PGEN}.psam" \
    "${BATCH1_FAM}" \
    "${OUTROOT}/batch1.keep" \
    "${OUTROOT}/batch2.keep" \
    "${OUTROOT}/batch1_not_in_pgen.txt" \
    "${OUTROOT}/sample_batch_summary.tsv" <<'PY'

import sys

(
    psam_path,
    fam_path,
    batch1_out,
    batch2_out,
    notfound_out,
    summary_out
) = sys.argv[1:]

# Read batch1 IID from FAM column 2

batch1_requested = set()

with open(fam_path) as f:

    for line in f:

        if not line.strip():
            continue

        p = line.split()

        if len(p) < 2:
            continue

        iid = p[1]

        batch1_requested.add(iid)

print(
    "Unique IIDs in batch1.fam:",
    len(batch1_requested)
)

# Read CURRENT FID/IID from PSAM

psam_rows = []

header = None
fid_idx = None
iid_idx = None

with open(psam_path) as f:

    for line in f:

        if not line.strip():
            continue

        # Skip metadata header if present
        if line.startswith("##"):
            continue

        p = line.rstrip("\n").split()

        # Header
        if line.startswith("#"):

            header = [
                x.lstrip("#")
                for x in p
            ]

            if "IID" not in header:

                continue

            iid_idx = header.index("IID")

            if "FID" in header:
                fid_idx = header.index("FID")
            else:
                fid_idx = None

            continue

        if iid_idx is None:

            raise RuntimeError(
                "Could not identify IID column in PSAM header."
            )

        if len(p) <= iid_idx:
            continue

        iid = p[iid_idx]

        if fid_idx is not None:

            if len(p) <= fid_idx:
                continue

            fid = p[fid_idx]

        else:

            # If FID absent from PSAM,
            # PLINK assumes FID=0.
            fid = "0"

        psam_rows.append(
            (fid, iid)
        )

if len(psam_rows) == 0:

    raise RuntimeError(
        "No samples parsed from PSAM."
    )

# Check IID uniqueness

psam_iids = [
    iid
    for fid, iid in psam_rows
]

if len(psam_iids) != len(set(psam_iids)):

    raise RuntimeError(
        "Duplicate IID detected in PSAM. "
        "IID-only matching to batch1.fam is unsafe."
    )

psam_set = set(psam_iids)

# Define batches

batch1 = [

    (fid, iid)

    for fid, iid in psam_rows

    if iid in batch1_requested

]

batch2 = [

    (fid, iid)

    for fid, iid in psam_rows

    if iid not in batch1_requested

]

not_found = sorted(

    batch1_requested
    -
    psam_set

)

# Sanity checks

if len(batch1) < 100:

    raise RuntimeError(
        f"Only {len(batch1)} batch1 samples matched. "
        "Likely sample-ID mismatch."
    )

if len(batch2) < 100:

    raise RuntimeError(
        f"Only {len(batch2)} batch2 samples remain."
    )

# Write keep files
# Explicit headers make PLINK interpretation unambiguous.

with open(batch1_out, "w") as out:

    if fid_idx is not None:

        out.write(
            "#FID\tIID\n"
        )

        for fid, iid in batch1:

            out.write(
                f"{fid}\t{iid}\n"
            )

    else:

        out.write(
            "#IID\n"
        )

        for fid, iid in batch1:

            out.write(
                f"{iid}\n"
            )

with open(batch2_out, "w") as out:

    if fid_idx is not None:

        out.write(
            "#FID\tIID\n"
        )

        for fid, iid in batch2:

            out.write(
                f"{fid}\t{iid}\n"
            )

    else:

        out.write(
            "#IID\n"
        )

        for fid, iid in batch2:

            out.write(
                f"{iid}\n"
            )

# IDs requested in FAM but absent from current PGEN

with open(notfound_out, "w") as out:

    for iid in not_found:

        out.write(
            iid + "\n"
        )

# Summary

match_rate = (

    len(batch1)
    /
    len(batch1_requested)

    if len(batch1_requested) > 0

    else 0

)

with open(summary_out, "w") as out:

    out.write(
        "ITEM\tN\n"
    )

    out.write(
        f"PSAM_TOTAL\t{len(psam_rows)}\n"
    )

    out.write(
        f"BATCH1_FAM_UNIQUE_IID\t{len(batch1_requested)}\n"
    )

    out.write(
        f"BATCH1_MATCHED\t{len(batch1)}\n"
    )

    out.write(
        f"BATCH2_COMPLEMENT\t{len(batch2)}\n"
    )

    out.write(
        f"BATCH1_FAM_NOT_IN_PGEN\t{len(not_found)}\n"
    )

    out.write(
        f"BATCH1_MATCH_RATE\t{match_rate:.6f}\n"
    )

print()
print(
    "PGEN samples       :",
    len(psam_rows)
)

print(
    "Batch1 FAM IIDs    :",
    len(batch1_requested)
)

print(
    "Batch1 matched     :",
    len(batch1)
)

print(
    "Batch2 complement  :",
    len(batch2)
)

print(
    "Batch1 not in PGEN :",
    len(not_found)
)

print(
    "Batch1 match rate  :",
    f"{match_rate * 100:.2f}%"
)

print()
print("First batch1 keep records:")

for fid, iid in batch1[:5]:

    print(
        fid,
        iid
    )

# Warn but do not stop if some QC'ed samples are absent
if match_rate < 0.80:

    raise RuntimeError(
        "Batch1 match rate <80%. "
        "Please verify sample IDs before continuing."
    )

PY

echo
echo "batch1.keep:"
head "${OUTROOT}/batch1.keep"

echo
echo "batch2.keep:"
head "${OUTROOT}/batch2.keep"

# STEP 2
# Genotype counts separately in two sequencing batches

echo
echo "============================================================"
echo "STEP 2A: genotype counts - batch1"
echo "============================================================"

plink2 \
    --pfile "${INPUT_PGEN}" \
    --keep "${OUTROOT}/batch1.keep" \
    --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,missing,nobs \
    --threads 16 \
    --memory 60000 \
    --out "${OUTROOT}/batch1"

echo
echo "============================================================"
echo "STEP 2B: genotype counts - batch2"
echo "============================================================"

plink2 \
    --pfile "${INPUT_PGEN}" \
    --keep "${OUTROOT}/batch2.keep" \
    --geno-counts cols=chrom,pos,ref,alt1,homref,refalt1,homalt1,missing,nobs \
    --threads 16 \
    --memory 60000 \
    --out "${OUTROOT}/batch2"

# STEP 3
# Variant-level batch QC
# Carrier = HET + HOM_ALT
# ALT AC = HET + 2*HOM_ALT
# Fisher exact:
# carrier      non-carrier
# Batch1
# Batch2
# Missing genotypes are excluded from this table.

echo
echo "============================================================"
echo "STEP 3: variant-level batch QC"
echo "============================================================"

python - \
    "${OUTROOT}/batch1.gcount" \
    "${OUTROOT}/batch2.gcount" \
    "${SETLIST}" \
    "${OUTROOT}" \
    "${MIN_TOTAL_AC}" \
    "${HIGH_MAJOR_ALT_FRAC}" \
    "${HIGH_AF_RATIO}" \
    "${HIGH_P}" \
    "${MEDIUM_MAJOR_ALT_FRAC}" \
    "${MEDIUM_AF_RATIO}" \
    "${MEDIUM_P}" <<'PY'

import sys
import os

import numpy as np
import pandas as pd

from scipy.stats import fisher_exact

(
    gcount1_path,
    gcount2_path,
    setlist_path,
    outdir,
    min_total_ac,
    high_major_frac,
    high_af_ratio,
    high_p,
    medium_major_frac,
    medium_af_ratio,
    medium_p

) = sys.argv[1:]

min_total_ac = int(
    min_total_ac
)

high_major_frac = float(
    high_major_frac
)

high_af_ratio = float(
    high_af_ratio
)

high_p = float(
    high_p
)

medium_major_frac = float(
    medium_major_frac
)

medium_af_ratio = float(
    medium_af_ratio
)

medium_p = float(
    medium_p
)

# Read PLINK2 .gcount

def read_gcount(path, suffix):

    df = pd.read_csv(
        path,
        sep="\t",
        low_memory=False
    )

    df.columns = [
        str(c).lstrip("#")
        for c in df.columns
    ]

    required = [

        "ID",
        "HOM_REF_CT",
        "HET_REF_ALT1_CT",
        "HOM_ALT1_CT",
        "MISSING_CT",
        "OBS_CT"

    ]

    missing = [
        c
        for c in required
        if c not in df.columns
    ]

    if missing:

        raise RuntimeError(

            f"{path}: missing expected columns: {missing}\n"
            f"Available columns:\n{list(df.columns)}"

        )

    optional_meta = [

        "CHROM",
        "POS",
        "REF",
        "ALT1"

    ]

    keep = (
        optional_meta
        +
        required
    )

    keep = [
        c
        for c in keep
        if c in df.columns
    ]

    df = df[
        keep
    ].copy()

    rename = {}

    for c in [

        "HOM_REF_CT",
        "HET_REF_ALT1_CT",
        "HOM_ALT1_CT",
        "MISSING_CT",
        "OBS_CT"

    ]:

        rename[c] = (
            f"{c}_{suffix}"
        )

    df = df.rename(
        columns=rename
    )

    return df

b1 = read_gcount(
    gcount1_path,
    "B1"
)

b2 = read_gcount(
    gcount2_path,
    "B2"
)

# Remove duplicated metadata from batch2 and merge by ID

b2 = b2.drop(

    columns=[
        "CHROM",
        "POS",
        "REF",
        "ALT1"
    ],

    errors="ignore"

)

df = b1.merge(

    b2,

    on="ID",

    how="inner",

    validate="one_to_one"

)

print()
print(
    "Variants matched between batches:",
    len(df)
)

# Numeric conversion

numeric_cols = [

    "HOM_REF_CT_B1",
    "HET_REF_ALT1_CT_B1",
    "HOM_ALT1_CT_B1",
    "MISSING_CT_B1",
    "OBS_CT_B1",

    "HOM_REF_CT_B2",
    "HET_REF_ALT1_CT_B2",
    "HOM_ALT1_CT_B2",
    "MISSING_CT_B2",
    "OBS_CT_B2"

]

for c in numeric_cols:

    df[c] = pd.to_numeric(
        df[c],
        errors="coerce"
    ).fillna(0)

# Carrier counts

df["CARRIER_B1"] = (

    df["HET_REF_ALT1_CT_B1"]
    +
    df["HOM_ALT1_CT_B1"]

)

df["CARRIER_B2"] = (

    df["HET_REF_ALT1_CT_B2"]
    +
    df["HOM_ALT1_CT_B2"]

)

# Non-carrier = homozygous reference
df["NONCARRIER_B1"] = (
    df["HOM_REF_CT_B1"]
)

df["NONCARRIER_B2"] = (
    df["HOM_REF_CT_B2"]
)

# ALT allele counts

df["ALT_AC_B1"] = (

    df["HET_REF_ALT1_CT_B1"]
    +
    2 * df["HOM_ALT1_CT_B1"]

)

df["ALT_AC_B2"] = (

    df["HET_REF_ALT1_CT_B2"]
    +
    2 * df["HOM_ALT1_CT_B2"]

)

df["TOTAL_AC"] = (

    df["ALT_AC_B1"]
    +
    df["ALT_AC_B2"]

)

# Batch-specific allele frequency
# Dataset contains chromosomes 1-22, so autosomal diploid
# denominator = 2 * OBS_CT

df["AF_B1"] = np.where(

    df["OBS_CT_B1"] > 0,

    df["ALT_AC_B1"]
    /
    (2.0 * df["OBS_CT_B1"]),

    np.nan

)

df["AF_B2"] = np.where(

    df["OBS_CT_B2"] > 0,

    df["ALT_AC_B2"]
    /
    (2.0 * df["OBS_CT_B2"]),

    np.nan

)

# Missingness

den1 = (
    df["OBS_CT_B1"]
    +
    df["MISSING_CT_B1"]
)

den2 = (
    df["OBS_CT_B2"]
    +
    df["MISSING_CT_B2"]
)

df["MISS_RATE_B1"] = np.where(

    den1 > 0,

    df["MISSING_CT_B1"] / den1,

    np.nan

)

df["MISS_RATE_B2"] = np.where(

    den2 > 0,

    df["MISSING_CT_B2"] / den2,

    np.nan

)

df["ABS_MISS_RATE_DIFF"] = (

    df["MISS_RATE_B1"]
    -
    df["MISS_RATE_B2"]

).abs()

# Fraction of all ALT alleles concentrated in one batch

max_ac = df[
    [
        "ALT_AC_B1",
        "ALT_AC_B2"
    ]
].max(
    axis=1
)

df["MAJOR_BATCH_ALT_FRAC"] = np.where(

    df["TOTAL_AC"] > 0,

    max_ac
    /
    df["TOTAL_AC"],

    np.nan

)

df["ALT_DOMINANT_BATCH"] = np.where(

    df["ALT_AC_B1"]
    >
    df["ALT_AC_B2"],

    "BATCH1",

    np.where(

        df["ALT_AC_B2"]
        >
        df["ALT_AC_B1"],

        "BATCH2",

        "TIE"

    )

)

# Symmetric AF ratio
# max(AF1, AF2) / min(AF1, AF2)
# One batch AF=0 and the other >0 => infinity

af1 = df["AF_B1"].to_numpy()

af2 = df["AF_B2"].to_numpy()

ratio = np.full(
    len(df),
    np.nan,
    dtype=float
)

both_valid = (
    np.isfinite(af1)
    &
    np.isfinite(af2)
)

both_zero = (

    both_valid
    &
    (af1 == 0)
    &
    (af2 == 0)

)

one_zero = (

    both_valid
    &
    (
        ((af1 == 0) & (af2 > 0))
        |
        ((af2 == 0) & (af1 > 0))
    )

)

both_positive = (

    both_valid
    &
    (af1 > 0)
    &
    (af2 > 0)

)

ratio[both_zero] = 1.0

ratio[one_zero] = np.inf

ratio[both_positive] = (

    np.maximum(
        af1[both_positive],
        af2[both_positive]
    )

    /

    np.minimum(
        af1[both_positive],
        af2[both_positive]
    )

)

df["AF_RATIO"] = ratio

# Candidate prefilter before Fisher test
# This only saves computation.
# HIGH and MEDIUM calls still require Fisher P threshold.

candidate = (

    (df["TOTAL_AC"] >= min_total_ac)

    &

    (
        df["MAJOR_BATCH_ALT_FRAC"]
        >=
        medium_major_frac
    )

    &

    (
        df["AF_RATIO"]
        >=
        medium_af_ratio
    )

)

candidate_idx = np.flatnonzero(
    candidate.to_numpy()
)

df["CARRIER_FISHER_P"] = np.nan

print()
print(
    "Total variants:",
    len(df)
)

print(
    "Variants entering Fisher test:",
    len(candidate_idx)
)

# Fisher exact test

p_col_idx = df.columns.get_loc(
    "CARRIER_FISHER_P"
)

for j, idx in enumerate(
    candidate_idx,
    start=1
):

    r = df.iloc[idx]

    table = [

        [
            int(r["CARRIER_B1"]),
            int(r["NONCARRIER_B1"])
        ],

        [
            int(r["CARRIER_B2"]),
            int(r["NONCARRIER_B2"])
        ]

    ]

    try:

        odds_ratio, p = fisher_exact(
            table,
            alternative="two-sided"
        )

    except Exception:

        p = np.nan

    df.iat[
        idx,
        p_col_idx
    ] = p

    if j % 10000 == 0:

        print(
            "Fisher tested:",
            j,
            "/",
            len(candidate_idx)
        )

# HIGH-confidence batch artifact
# These variants WILL be excluded from batch-cleaned PGEN.

df["HIGH_BATCH_SUSPECT"] = (

    (df["TOTAL_AC"] >= min_total_ac)

    &

    (
        df["MAJOR_BATCH_ALT_FRAC"]
        >=
        high_major_frac
    )

    &

    (
        df["AF_RATIO"]
        >=
        high_af_ratio
    )

    &

    (
        df["CARRIER_FISHER_P"]
        <
        high_p
    )

)

# MEDIUM-confidence batch suspect
# Report only.
# Not removed.

df["MEDIUM_BATCH_SUSPECT"] = (

    (df["TOTAL_AC"] >= min_total_ac)

    &

    (
        df["MAJOR_BATCH_ALT_FRAC"]
        >=
        medium_major_frac
    )

    &

    (
        df["AF_RATIO"]
        >=
        medium_af_ratio
    )

    &

    (
        df["CARRIER_FISHER_P"]
        <
        medium_p
    )

    &

    (~df["HIGH_BATCH_SUSPECT"])

)

# Save complete variant-level QC

df.to_csv(

    os.path.join(
        outdir,
        "variant_batch_QC.tsv.gz"
    ),

    sep="\t",

    index=False,

    compression="gzip"

)

# HIGH suspect table + ID list

high = (

    df[
        df["HIGH_BATCH_SUSPECT"]
    ]

    .sort_values(

        [
            "CARRIER_FISHER_P",
            "TOTAL_AC"
        ],

        ascending=[
            True,
            False
        ]

    )

)

high.to_csv(

    os.path.join(
        outdir,
        "high_batch_suspect_variants.tsv"
    ),

    sep="\t",

    index=False

)

high[
    ["ID"]
].to_csv(

    os.path.join(
        outdir,
        "high_batch_suspect.ids"
    ),

    sep="\t",

    index=False,

    header=False

)

# MEDIUM suspect table

medium = (

    df[
        df["MEDIUM_BATCH_SUSPECT"]
    ]

    .sort_values(

        [
            "CARRIER_FISHER_P",
            "TOTAL_AC"
        ],

        ascending=[
            True,
            False
        ]

    )

)

medium.to_csv(

    os.path.join(
        outdir,
        "medium_batch_suspect_variants.tsv"
    ),

    sep="\t",

    index=False

)

medium[
    ["ID"]
].to_csv(

    os.path.join(
        outdir,
        "medium_batch_suspect.ids"
    ),

    sep="\t",

    index=False,

    header=False

)

# Gene-level summary

high_ids = set(
    high["ID"].astype(str)
)

medium_ids = set(
    medium["ID"].astype(str)
)

variant_p = dict(

    zip(

        df.loc[
            df["CARRIER_FISHER_P"].notna(),
            "ID"
        ].astype(str),

        df.loc[
            df["CARRIER_FISHER_P"].notna(),
            "CARRIER_FISHER_P"
        ]

    )

)

gene_rows = []

with open(setlist_path) as f:

    for line in f:

        if not line.strip():
            continue

        p = line.rstrip("\n").split(
            None,
            3
        )

        if len(p) < 4:
            continue

        gene = p[0]

        variants = [

            x
            for x in p[3].split(",")
            if x

        ]

        n_total = len(
            variants
        )

        high_v = [

            x
            for x in variants
            if x in high_ids

        ]

        medium_v = [

            x
            for x in variants
            if x in medium_ids

        ]

        pvals = [

            variant_p[x]

            for x in variants

            if (
                x in variant_p
                and
                np.isfinite(
                    variant_p[x]
                )
            )

        ]

        gene_rows.append({

            "GENE":
                gene,

            "N_VARIANTS_STRICT":
                n_total,

            "N_HIGH_BATCH_SUSPECT":
                len(high_v),

            "FRACTION_HIGH":
                (
                    len(high_v) / n_total
                    if n_total > 0
                    else 0
                ),

            "N_MEDIUM_BATCH_SUSPECT":
                len(medium_v),

            "FRACTION_MEDIUM":
                (
                    len(medium_v) / n_total
                    if n_total > 0
                    else 0
                ),

            "MIN_CARRIER_FISHER_P":
                (
                    min(pvals)
                    if pvals
                    else np.nan
                ),

            "HIGH_VARIANT_IDS":
                ";".join(
                    high_v
                ),

            "MEDIUM_VARIANT_IDS":
                ";".join(
                    medium_v
                )

        })

gene_df = pd.DataFrame(
    gene_rows
)

gene_df = gene_df.sort_values(

    [
        "N_HIGH_BATCH_SUSPECT",
        "FRACTION_HIGH",
        "N_MEDIUM_BATCH_SUSPECT"
    ],

    ascending=[
        False,
        False,
        False
    ]

)

gene_df.to_csv(

    os.path.join(
        outdir,
        "gene_batch_QC_summary.tsv"
    ),

    sep="\t",

    index=False

)

# Overall summary

with open(

    os.path.join(
        outdir,
        "batch_QC_summary.txt"
    ),

    "w"

) as out:

    out.write(
        f"TOTAL_VARIANTS\t{len(df)}\n"
    )

    out.write(
        f"MIN_TOTAL_AC\t{min_total_ac}\n"
    )

    out.write(
        f"HIGH_P_THRESHOLD\t{high_p}\n"
    )

    out.write(
        f"HIGH_MAJOR_ALT_FRAC\t{high_major_frac}\n"
    )

    out.write(
        f"HIGH_AF_RATIO\t{high_af_ratio}\n"
    )

    out.write(
        f"FISHER_CANDIDATES\t{len(candidate_idx)}\n"
    )

    out.write(
        f"HIGH_BATCH_SUSPECT\t{len(high)}\n"
    )

    out.write(
        f"MEDIUM_BATCH_SUSPECT\t{len(medium)}\n"
    )

    out.write(
        f"HIGH_PERCENT\t{len(high)/len(df)*100:.6f}\n"
    )

    out.write(
        f"MEDIUM_PERCENT\t{len(medium)/len(df)*100:.6f}\n"
    )

print()
print(
    "HIGH batch-suspect variants:",
    len(high)
)

print(
    "MEDIUM batch-suspect variants:",
    len(medium)
)

print(
    "HIGH fraction:",
    f"{len(high)/len(df)*100:.6f}%"
)

PY

# STEP 4
# Create batch-cleaned PGEN
# Only HIGH_BATCH_SUSPECT variants are removed.

echo
echo "============================================================"
echo "STEP 4: create batch-cleaned PGEN"
echo "============================================================"

CLEAN_DIR=${OUTROOT}/batch_clean

mkdir -p "${CLEAN_DIR}"

CLEAN_PGEN=${CLEAN_DIR}/rare_burden_strict_batchclean

if [ -s "${OUTROOT}/high_batch_suspect.ids" ]; then

    plink2 \
        --pfile "${INPUT_PGEN}" \
        --exclude "${OUTROOT}/high_batch_suspect.ids" \
        --make-pgen \
        --sort-vars \
        --threads 16 \
        --memory 60000 \
        --out "${CLEAN_PGEN}"

else

    echo
    echo "No HIGH batch-suspect variants detected."
    echo "Creating unchanged strict PGEN copy."

    plink2 \
        --pfile "${INPUT_PGEN}" \
        --make-pgen \
        --sort-vars \
        --threads 16 \
        --memory 60000 \
        --out "${CLEAN_PGEN}"

fi

# STEP 5
# Synchronize REGENIE annotation + set-list to cleaned PGEN

echo
echo "============================================================"
echo "STEP 5: rebuild REGENIE burden files"
echo "============================================================"

python - \
    "${CLEAN_PGEN}.pvar" \
    "${ANNOTATION}" \
    "${SETLIST}" \
    "${CLEAN_DIR}/regenie.annotation.txt" \
    "${CLEAN_DIR}/regenie.setlist.txt" <<'PY'

import sys

(
    pvar_path,
    annotation_path,
    setlist_path,
    out_annotation,
    out_setlist
) = sys.argv[1:]

# Read retained IDs

keep = set()

with open(pvar_path) as f:

    for line in f:

        if line.startswith("#"):
            continue

        p = line.split()

        if len(p) >= 3:

            keep.add(
                p[2]
            )

print(
    "Clean PGEN variants:",
    len(keep)
)

# Filter annotation

annotation_ids = set()

with \
    open(annotation_path) as fin, \
    open(out_annotation, "w") as fout:

    for line in fin:

        if not line.strip():
            continue

        p = line.split()

        if not p:
            continue

        vid = p[0]

        if vid in keep:

            fout.write(
                line
            )

            annotation_ids.add(
                vid
            )

# Filter set-list

genes_before = 0
genes_after = 0

with \
    open(setlist_path) as fin, \
    open(out_setlist, "w") as fout:

    for line in fin:

        if not line.strip():
            continue

        p = line.rstrip("\n").split(
            None,
            3
        )

        if len(p) < 4:
            continue

        gene = p[0]
        chrom = p[1]
        pos = p[2]

        variants = [

            x
            for x in p[3].split(",")
            if x

        ]

        genes_before += 1

        retained = [

            x
            for x in variants
            if x in keep

        ]

        if not retained:
            continue

        genes_after += 1

        fout.write(

            "\t".join(
                [
                    gene,
                    chrom,
                    pos,
                    ",".join(
                        retained
                    )
                ]
            )

            +
            "\n"

        )

print(
    "Annotation variants:",
    len(annotation_ids)
)

print(
    "Genes before:",
    genes_before
)

print(
    "Genes after :",
    genes_after
)

PY

# Masks do not change
cp \
    "${MASKS}" \
    "${CLEAN_DIR}/regenie.masks.txt"

# STEP 6
# Final exact consistency QC

echo
echo "============================================================"
echo "STEP 6: final consistency QC"
echo "============================================================"

python - \
    "${CLEAN_PGEN}.pvar" \
    "${CLEAN_DIR}/regenie.annotation.txt" \
    "${CLEAN_DIR}/regenie.setlist.txt" <<'PY'

import sys

pvar_path = sys.argv[1]
annotation_path = sys.argv[2]
setlist_path = sys.argv[3]

# PVAR IDs

pvar_ids = set()

with open(pvar_path) as f:

    for line in f:

        if line.startswith("#"):
            continue

        p = line.split()

        if len(p) >= 3:

            pvar_ids.add(
                p[2]
            )

# Annotation IDs

anno_ids = set()

with open(annotation_path) as f:

    for line in f:

        p = line.split()

        if p:

            anno_ids.add(
                p[0]
            )

# Set-list IDs

set_ids = set()

n_sets = 0

with open(setlist_path) as f:

    for line in f:

        p = line.rstrip("\n").split(
            None,
            3
        )

        if len(p) < 4:
            continue

        n_sets += 1

        for vid in p[3].split(","):

            if vid:

                set_ids.add(
                    vid
                )

print()
print(
    "PGEN variants        :",
    len(pvar_ids)
)

print(
    "Annotation variants  :",
    len(anno_ids)
)

print(
    "Set-list variants    :",
    len(set_ids)
)

print(
    "Genes / sets         :",
    n_sets
)

print()
print(
    "PGEN - annotation    :",
    len(
        pvar_ids - anno_ids
    )
)

print(
    "Annotation - PGEN    :",
    len(
        anno_ids - pvar_ids
    )
)

print(
    "Setlist - PGEN       :",
    len(
        set_ids - pvar_ids
    )
)

print(
    "Setlist - annotation :",
    len(
        set_ids - anno_ids
    )
)

if pvar_ids != anno_ids:

    raise SystemExit(
        "ERROR: PGEN and annotation variant IDs differ."
    )

if not set_ids.issubset(
    pvar_ids
):

    raise SystemExit(
        "ERROR: set-list contains variants absent from PGEN."
    )

if not set_ids.issubset(
    anno_ids
):

    raise SystemExit(
        "ERROR: set-list contains variants absent from annotation."
    )

print()
print(
    "FINAL CONSISTENCY CHECK PASSED"
)

PY

# DONE

echo
echo "============================================================"
echo "BATCH VARIANT QC FINISHED"
echo "============================================================"

echo
echo "Sample matching:"
echo "${OUTROOT}/sample_batch_summary.tsv"
echo "${OUTROOT}/batch1_not_in_pgen.txt"

echo
echo "Variant QC:"
echo "${OUTROOT}/batch_QC_summary.txt"
echo "${OUTROOT}/variant_batch_QC.tsv.gz"
echo "${OUTROOT}/high_batch_suspect_variants.tsv"
echo "${OUTROOT}/medium_batch_suspect_variants.tsv"
echo "${OUTROOT}/gene_batch_QC_summary.tsv"

echo
echo "Batch-cleaned REGENIE dataset:"
echo "${CLEAN_PGEN}"
echo "${CLEAN_DIR}/regenie.annotation.txt"
echo "${CLEAN_DIR}/regenie.setlist.txt"
echo "${CLEAN_DIR}/regenie.masks.txt"
