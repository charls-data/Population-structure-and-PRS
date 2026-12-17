#!/usr/bin/env bash
# Apply GIAB high confidence regions

set -eu

# INPUT PATHS

WORK=./rare_analysis

# Existing whole-genome rare burden PGEN
INPUT_PGEN=${WORK}/step2_genotype/rare_burden_all

# Existing REGENIE burden definition files
GENE_DIR=${WORK}/regenie_gene_files

ANNOTATION=${GENE_DIR}/regenie.annotation.txt
SETLIST=${GENE_DIR}/regenie.setlist.txt
MASKS=${GENE_DIR}/regenie.masks.txt

# HIGH-CONFIDENCE / EASY REGION BED FILES
# MODIFY THESE TWO PATHS

# Recommended primary analysis
STRICT_BED=${WORK}/GRCh38_notinalldifficultregions.bed

# Optional sensitivity analysis.
# If you do not upload this file, leave it empty:
MODERATE_BED=${WORK}/GRCh38_notinalllowmapandsegdupregions.bed

# STRICT_BED=/Files/ReferenceData/HG001_GRCh38_1_22_v4.2.1_benchmark.bed
# But I recommend GIAB notinalldifficultregions above for the main analysis.

# OUTPUT

OUTROOT=${WORK}/giab_highconf_burden

mkdir -p "${OUTROOT}"

# Basic checks

for f in \
    "${INPUT_PGEN}.pgen" \
    "${INPUT_PGEN}.pvar" \
    "${INPUT_PGEN}.psam" \
    "${ANNOTATION}" \
    "${SETLIST}" \
    "${MASKS}"
do

    if [ ! -s "${f}" ]; then
        echo "ERROR: missing input: ${f}"
        exit 1
    fi

done

if [ ! -s "${STRICT_BED}" ]; then

    echo "ERROR: STRICT_BED not found:"
    echo "${STRICT_BED}"
    exit 1

fi

if ! command -v plink2 >/dev/null 2>&1; then

    echo "ERROR: plink2 not found in PATH"
    exit 1

fi

# Function: process one BED

process_one_mode () {

    MODE=$1
    BED=$2

    echo
    echo "============================================================"
    echo "MODE: ${MODE}"
    echo "BED : ${BED}"
    echo "============================================================"

    MODEDIR=${OUTROOT}/${MODE}

    mkdir -p "${MODEDIR}"

    KEEPIDS=${MODEDIR}/retained_variant.ids

    OUTPGEN=${MODEDIR}/rare_burden_${MODE}

    OUT_ANNO=${MODEDIR}/regenie.annotation.txt

    OUT_SETLIST=${MODEDIR}/regenie.setlist.txt

    OUT_MASK=${MODEDIR}/regenie.masks.txt

    RETENTION_REPORT=${MODEDIR}/gene_variant_retention.tsv

    SUSPECT_REPORT=${MODEDIR}/suspect_gene_retention.tsv

    # STEP 1
    # Determine which variants fall COMPLETELY inside BED.
    # BED: 0-based half-open
    # VCF/PVAR POS: 1-based
    # For indels, require the complete REF span to fall
    # inside the retained interval.

    echo
    echo "STEP 1: intersect PVAR with retained genomic regions"

    python - \
        "${INPUT_PGEN}.pvar" \
        "${BED}" \
        "${KEEPIDS}" <<'PY'

import sys
import gzip
import bisect

pvar_path = sys.argv[1]
bed_path = sys.argv[2]
out_path = sys.argv[3]

def open_text(path):

    if path.endswith(".gz"):
        return gzip.open(path, "rt")

    return open(path, "rt")

def norm_chr(x):

    x = str(x).strip()

    if x.lower().startswith("chr"):
        x = x[3:]

    try:
        c = int(x)

    except Exception:
        return None

    if 1 <= c <= 22:
        return str(c)

    return None

# Read BED

intervals = {}

with open_text(bed_path) as f:

    for line in f:

        if not line.strip():
            continue

        if line.startswith("#"):
            continue

        p = line.split()

        if len(p) < 3:
            continue

        chrom = norm_chr(p[0])

        if chrom is None:
            continue

        try:

            start = int(p[1])
            end = int(p[2])

        except Exception:
            continue

        if end <= start:
            continue

        intervals.setdefault(
            chrom,
            []
        ).append(
            (start, end)
        )

# Merge BED intervals defensively

merged = {}

for chrom, arr in intervals.items():

    arr.sort()

    result = []

    for start, end in arr:

        if (
            not result
            or
            start > result[-1][1]
        ):

            result.append(
                [start, end]
            )

        else:

            if end > result[-1][1]:

                result[-1][1] = end

    merged[chrom] = [
        (x[0], x[1])
        for x in result
    ]

starts = {

    chrom: [
        x[0]
        for x in arr
    ]

    for chrom, arr
    in merged.items()

}

def fully_contained(
    chrom,
    start,
    end
):

    if chrom not in merged:
        return False

    arr = merged[chrom]
    ss = starts[chrom]

    i = bisect.bisect_right(
        ss,
        start
    ) - 1

    if i < 0:
        return False

    region_start, region_end = arr[i]

    return (
        region_start <= start
        and
        end <= region_end
    )

# Read PVAR

total = 0
kept = 0

with \
    open(pvar_path) as fin, \
    open(out_path, "w") as fout:

    for line in fin:

        if line.startswith("#"):
            continue

        p = line.rstrip().split()

        if len(p) < 5:
            continue

        chrom = norm_chr(
            p[0]
        )

        if chrom is None:
            continue

        try:
            pos = int(p[1])

        except Exception:
            continue

        vid = p[2]
        ref = p[3]

        # VCF/PVAR POS is 1-based.
        # BED start = POS - 1.
        # Entire REF span is:
        # [POS-1, POS-1+len(REF))
        bed_start = pos - 1

        bed_end = (
            bed_start
            +
            max(
                len(ref),
                1
            )
        )

        total += 1

        if fully_contained(
            chrom,
            bed_start,
            bed_end
        ):

            fout.write(
                vid + "\n"
            )

            kept += 1

print()
print("TOTAL VARIANTS :", total)
print("RETAINED       :", kept)

if total > 0:

    print(
        "RETAINED (%)   :",
        f"{100 * kept / total:.2f}"
    )

PY

    # STEP 2
    # Create filtered PGEN

    echo
    echo "STEP 2: create filtered PGEN"

    plink2 \
        --pfile "${INPUT_PGEN}" \
        --extract "${KEEPIDS}" \
        --make-pgen \
        --sort-vars \
        --threads 16 \
        --memory 60000 \
        --out "${OUTPGEN}"

    # STEP 3
    # Synchronize annotation and set-list

    echo
    echo "STEP 3: rebuild annotation + set-list"

    python - \
        "${KEEPIDS}" \
        "${ANNOTATION}" \
        "${SETLIST}" \
        "${OUT_ANNO}" \
        "${OUT_SETLIST}" \
        "${RETENTION_REPORT}" \
        "${SUSPECT_REPORT}" <<'PY'

import sys
import re

(
    keep_path,
    annotation_path,
    setlist_path,
    out_annotation,
    out_setlist,
    retention_report,
    suspect_report
) = sys.argv[1:]

# Keep IDs

keep = set()

with open(keep_path) as f:

    for line in f:

        x = line.strip()

        if x:
            keep.add(x)

print(
    "Retained IDs:",
    len(keep)
)

# Filter annotation

annotation_variants = set()

n_annotation_lines = 0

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

            fout.write(line)

            annotation_variants.add(
                vid
            )

            n_annotation_lines += 1

# Filter set-list

original_counts = {}
retained_counts = {}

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

        original_counts[gene] = len(
            variants
        )

        retained = [

            x
            for x in variants
            if x in keep

        ]

        retained_counts[gene] = len(
            retained
        )

        # Drop genes with no retained variant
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

# Full gene retention report

with open(
    retention_report,
    "w"
) as out:

    out.write(

        "GENE\t"
        "N_ORIGINAL_VARIANTS\t"
        "N_RETAINED_VARIANTS\t"
        "N_REMOVED_VARIANTS\t"
        "FRACTION_RETAINED\n"

    )

    for gene in sorted(
        original_counts
    ):

        n0 = original_counts[
            gene
        ]

        n1 = retained_counts.get(
            gene,
            0
        )

        removed = n0 - n1

        fraction = (

            n1 / n0
            if n0 > 0
            else 0

        )

        out.write(

            f"{gene}\t"
            f"{n0}\t"
            f"{n1}\t"
            f"{removed}\t"
            f"{fraction:.6f}\n"

        )

# Suspicious gene-family report

suspect_pattern = re.compile(

    r"^(?:"
    r"MUC3A$|"
    r"MUC4$|"
    r"MUC12$|"
    r"AHNAK2$|"
    r"NBPF|"
    r"GOLGA|"
    r"PRAMEF|"
    r"TBC1D3"
    r")"

)

with open(
    suspect_report,
    "w"
) as out:

    out.write(

        "GENE\t"
        "N_ORIGINAL_VARIANTS\t"
        "N_RETAINED_VARIANTS\t"
        "N_REMOVED_VARIANTS\t"
        "FRACTION_RETAINED\n"

    )

    for gene in sorted(
        original_counts
    ):

        if not suspect_pattern.search(
            gene
        ):
            continue

        n0 = original_counts[
            gene
        ]

        n1 = retained_counts.get(
            gene,
            0
        )

        removed = n0 - n1

        fraction = (

            n1 / n0
            if n0 > 0
            else 0

        )

        out.write(

            f"{gene}\t"
            f"{n0}\t"
            f"{n1}\t"
            f"{removed}\t"
            f"{fraction:.6f}\n"

        )

print()
print(
    "Annotation lines      :",
    n_annotation_lines
)

print(
    "Annotation variants   :",
    len(
        annotation_variants
    )
)

print(
    "Genes before filtering:",
    genes_before
)

print(
    "Genes after filtering :",
    genes_after
)

PY

    # Masks remain unchanged.
    cp \
        "${MASKS}" \
        "${OUT_MASK}"

    # STEP 4
    # Exact consistency check

    echo
    echo "STEP 4: consistency QC"

    python - \
        "${OUTPGEN}.pvar" \
        "${OUT_ANNO}" \
        "${OUT_SETLIST}" <<'PY'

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
    "PGEN variants       :",
    len(pvar_ids)
)

print(
    "Annotation variants :",
    len(anno_ids)
)

print(
    "Set-list variants   :",
    len(set_ids)
)

print(
    "Genes / sets        :",
    n_sets
)

print()
print(
    "PGEN - annotation   :",
    len(
        pvar_ids - anno_ids
    )
)

print(
    "Annotation - PGEN   :",
    len(
        anno_ids - pvar_ids
    )
)

print(
    "Setlist - PGEN      :",
    len(
        set_ids - pvar_ids
    )
)

print(
    "Setlist - annotation:",
    len(
        set_ids - anno_ids
    )
)

if pvar_ids != anno_ids:

    raise SystemExit(
        "ERROR: PGEN and annotation IDs differ"
    )

if not set_ids.issubset(
    pvar_ids
):

    raise SystemExit(
        "ERROR: set-list contains variants absent from PGEN"
    )

if not set_ids.issubset(
    anno_ids
):

    raise SystemExit(
        "ERROR: set-list contains variants absent from annotation"
    )

print()
print(
    "CONSISTENCY CHECK PASSED"
)

PY

    echo
    echo "${MODE} finished."

}

# Run STRICT

process_one_mode \
    strict \
    "${STRICT_BED}"

# Run MODERATE if supplied

if [ -n "${MODERATE_BED}" ]; then

    if [ ! -s "${MODERATE_BED}" ]; then

        echo
        echo "ERROR: MODERATE_BED specified but file not found:"
        echo "${MODERATE_BED}"
        exit 1

    fi

    process_one_mode \
        moderate \
        "${MODERATE_BED}"

fi

# DONE

echo
echo "============================================================"
echo "HIGH-CONFIDENCE BURDEN FILTERING FINISHED"
echo "============================================================"

echo
echo "Strict output:"
echo "${OUTROOT}/strict/"

if [ -n "${MODERATE_BED}" ]; then

    echo
    echo "Moderate output:"
    echo "${OUTROOT}/moderate/"

fi
