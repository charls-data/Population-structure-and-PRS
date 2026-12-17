# Compute cross trait gene overlap and modules

# CHARLS-WGS cross-trait gene-overlap analysis
# Prepare gene sets with isolated-candidate filtering.
# Design
# Gene assignment uses all qualifying traits
# without requiring recurrence across two or more traits.
#   annotated VCF (candidate variants already retained)
# > P < 1e-6
# > one PRIMARY protein-coding SnpEff annotation per variant
# > gene must be anchored by >=1 gene-body/core annotation in that trait
# > complete credible gene set per trait
# > standard pairwise Jaccard on COMPLETE credible gene sets
# > display a cell only when at least one SHARED gene reaches P < 5e-8
# in either member of that trait pair
# The Jaccard VALUE is therefore not recalculated on an artificially restricted
# pair-specific gene universe. The GWS threshold only masks whether a cell is
# displayed.
# Right-side Gene Share / P / FDR:
#   existing final supported lead table
# > P < 5e-8
# > primary clumped lead
# > nonisolated
# > lead-associated genes
# > Gene Share + hypergeometric P + BH FDR
# No raw *.glm.linear / *.glm.logistic.hybrid and no new PLINK clumping are
# required for this script.
# Required local files
# 1. All annotated *.anno.vcf or *.anno.vcf.gz files
# 2. trait_map_curated.tsv (recommended)
# 3. gwas_catalog_trait_specific_novelty_results/
# 02_primary_supported_lead_associations.tsv
# R dependency: data.table only

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.")
  }
  library(data.table)
})

message("=== CHARLS cross-trait STEP1 V8 FINAL CLEAN ===")

# 1. USER CONFIGURATION

# Folder(s) containing annotated GWAS VCFs.
ANNO_VCF_DIRS <- c(
  "."
)

TRAIT_MAP_FILE <- "trait_map_curated.tsv"

FINAL_LEAD_TABLE <- file.path(
  "gwas_catalog_trait_specific_novelty_results",
  "02_primary_supported_lead_associations.tsv"
)

OUTDIR <- "cross_trait_gene_overlap_v8_final_clean_step1"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Association thresholds
P_CANDIDATE <- 1e-6
P_GWS <- 5e-8

# Regional-support / isolated-candidate filter
# A candidate variant is retained only when, within +/- SUPPORT_WINDOW_KB,
# there is at least MIN_OTHER_SUPPORT_POSITIONS OTHER DISTINCT genomic
# position(s) in the SAME phenotype with P < SUPPORT_P.
# Different ALT records at exactly the same coordinate do NOT count as
# independent support for each other.
FILTER_ISOLATED_CANDIDATES <- TRUE

SUPPORT_P <- 1e-6
SUPPORT_WINDOW_KB <- 50L
MIN_OTHER_SUPPORT_POSITIONS <- 1L

# SnpEff annotation rules
# CORE_EFFECTS anchor a gene inside a phenotype.
# UP/DOWN annotations can contribute to that gene only AFTER the same gene has
# at least one CORE_EFFECT annotation in that phenotype.
# Composite annotations such as "splice_region_variant&intron_variant" are
# accepted when ANY component matches the relevant set.
CORE_EFFECTS <- c(
  "missense_variant",
  "synonymous_variant",
  "stop_gained",
  "stop_lost",
  "start_lost",
  "frameshift_variant",
  "inframe_insertion",
  "inframe_deletion",
  "splice_region_variant",
  "splice_donor_variant",
  "splice_acceptor_variant",
  "intron_variant",
  "3_prime_UTR_variant",
  "5_prime_UTR_variant"
)

FLANK_EFFECTS <- c(
  "upstream_gene_variant",
  "downstream_gene_variant"
)

VALID_EFFECTS <- c(
  CORE_EFFECTS,
  FLANK_EFFECTS
)

# PHENOTYPE POLICY
# The project contains three analysis classes:
#   1. continuous
#   2. phenotype_binary
#   3. disease_binary
# v7 policy:
# continuous and phenotype_binary traits are retained by default;
# disease_binary traits are retained only when they have a real GWAS result
# according to DISEASE_KEEP_RULE;
# known duplicate / derived phenotypes are removed first;
# phenotype presence is NEVER decided by Jaccard overlap.
# This prevents ALT/AST/GGT or other non-disease phenotypes from disappearing
# merely because they have weak/no cross-trait sharing.

KEEP_ALL_CONTINUOUS_AND_BINARY <- TRUE

# Disease retention rule:
#   "has_candidate" : keep disease if, AFTER isolated-candidate filtering,
# at least MIN_DISEASE_CANDIDATE_VARIANTS supported variants
# with P<P_CANDIDATE remain.
#   "has_gws"       : keep disease only if it has at least
# MIN_DISEASE_GWS_GENES credible genes with min P<P_GWS.
# Final Figure 4c policy: disease phenotypes are retained only when they have
# at least one genome-wide significant credible gene.
DISEASE_KEEP_RULE <- "has_gws"

MIN_DISEASE_CANDIDATE_VARIANTS <- 1L
MIN_DISEASE_GWS_GENES <- 1L

# If an unexpected filename cannot be classified into the three known classes,
# retain it when it has at least one candidate result rather than silently drop it.
KEEP_UNKNOWN_IF_CANDIDATE <- TRUE

# Known duplicate / derived phenotypes.
# Keep this list explicit and editable.  Liquid_ab is intentionally NOT
# excluded in v7; it is a phenotype_binary trait and will therefore be retained.
# Cdisease_1/2/3 duplicate the primary hypertension/dyslipidemia/diabetes
# phenotypes. Threshold-derived binary versions of continuous biomarkers are
# also excluded to avoid artificial cross-trait overlap.
DUPLICATE_OR_DERIVED_EXCLUDED_CODES <- c(
  # Self-reported disease duplicates of primary phenotypes.
  "Cdisease_1",
  "Cdisease_2",
  "Cdisease_3",

  # Derived / redundant phenotypes.
  "Anemia",
  "bl_ibil",          # IBIL is derived from bilirubin components.

  "BUN_h",
  "CHO_h",
  "CYSc_h",
  "HDL_l",
  "LDL_h",
  "TG_h",
  "UA_h",
  "VD_l",

  "Diagnosed_hyp_conditional",
  "Kidney_GFR_EPI",
  "Metabolic_disease",
  "Pre_diabetes",

  # Dyslipidemia is questionnaire/self-report; Liquid_ab is the objective
  # blood-test phenotype representing dyslipidemia and is retained instead.
  "Dyslipidemia"
)

# Figure-4c-specific phenotype exclusions.
# These are disease-like questionnaire/binary traits with no useful signal in the
# current cross-trait figure. Disease_binary phenotypes are additionally governed
# by DISEASE_KEEP_RULE = "has_gws".
USER_EXCLUDED_CODES <- c(
  "Liver",                # duplicates "Liver diseases"; neither is informative here
  "Cataract",
  "Glaucoma",
  "Diagnosed_Prostate"
)

EXCLUDED_CODES <- unique(
  c(
    DUPLICATE_OR_DERIVED_EXCLUDED_CODES,
    USER_EXCLUDED_CODES
  )
)

# Pre-specified modules for the right-side network.
MODULES <- list(
  "Lipid Metabolism" = c(
    "Cholesterol",
    "LDL-C",
    "Liquid_ab",
    "HDL-C",
    "Triglycerides"
  ),
  "Cardiorenal–Erythroid Axis" = c(
    "Creatinine",
    "Cystatin C",
    "Hemoglobin",
    "Uric Acid",
    "BUN",
    "Hypertension"
  ),
  "Glycemic Regulation" = c(
    "Glucose",
    "HbA1c",
    "Diabetes"
  )
)

# 2. BASIC HELPERS

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("[ ]+", " ", x)
  trimws(x)
}

norm_code <- function(x) {
  tolower(gsub("[[:space:]]+", "", clean_text(x)))
}

normalise_chr <- function(x) {
  x <- clean_text(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  x[x == "23"] <- "X"
  x[x == "24"] <- "Y"
  x[x %in% c("M", "25")] <- "MT"
  toupper(x)
}

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)

  z <- toupper(clean_text(x))
  out <- rep(NA, length(z))

  out[z %in% c("TRUE", "T", "1", "YES", "Y")] <- TRUE
  out[z %in% c("FALSE", "F", "0", "NO", "N")] <- FALSE
  out
}

read_table_auto <- function(path, ...) {
  if (!file.exists(path)) {
    stop("Missing file: ", path)
  }

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    return(
      fread(
        cmd = paste("gzip -dc", shQuote(path)),
        ...
      )
    )
  }

  fread(path, ...)
}

first_existing_column <- function(nm, candidates, required = TRUE) {
  idx <- match(toupper(candidates), toupper(nm))
  idx <- idx[!is.na(idx)]

  if (length(idx)) {
    return(nm[idx[1]])
  }

  if (required) {
    stop(
      "Cannot find required column. Tried: ",
      paste(candidates, collapse = ", ")
    )
  }

  NA_character_
}

info_get <- function(info, field) {
  pattern <- paste0("(^|;)", field, "=([^;]+)")
  m <- regexec(pattern, info, perl = TRUE)
  hits <- regmatches(info, m)

  vapply(
    hits,
    function(z) {
      if (length(z) >= 3L) z[3L] else NA_character_
    },
    character(1)
  )
}

effect_components <- function(effect) {
  effect <- clean_text(effect)

  if (!nzchar(effect)) {
    return(character())
  }

  unique(
    unlist(
      strsplit(effect, "&", fixed = TRUE),
      use.names = FALSE
    )
  )
}

effect_matches <- function(effect, allowed) {
  any(effect_components(effect) %in% allowed)
}

split_gene_symbols <- function(x) {
  x <- clean_text(x)
  x <- x[nzchar(x)]

  if (!length(x)) {
    return(character())
  }

  genes <- unlist(
    strsplit(x, ";", fixed = TRUE),
    use.names = FALSE
  )

  genes <- trimws(genes)

  genes <- genes[
    nzchar(genes) &
      !toupper(genes) %in% c(
        "NA",
        "N/A",
        "INTERGENIC",
        "NO MAPPED GENE"
      )
  ]

  unique(genes)
}

# 2b. REGIONAL-SUPPORT / ISOLATED-CANDIDATE HELPER

add_regional_support <- function(d) {
  if (!nrow(d)) {
    d[
      ,
      `:=`(
        N_OTHER_SUPPORT_POSITIONS = integer(),
        HAS_REGIONAL_SUPPORT = logical(),
        IS_ISOLATED_CANDIDATE = logical()
      )
    ]
    return(d)
  }

  if (
    !is.numeric(SUPPORT_WINDOW_KB) ||
      length(SUPPORT_WINDOW_KB) != 1L ||
      is.na(SUPPORT_WINDOW_KB) ||
      SUPPORT_WINDOW_KB < 0
  ) {
    stop("SUPPORT_WINDOW_KB must be a single non-negative number.")
  }

  if (
    !is.numeric(MIN_OTHER_SUPPORT_POSITIONS) ||
      length(MIN_OTHER_SUPPORT_POSITIONS) != 1L ||
      is.na(MIN_OTHER_SUPPORT_POSITIONS) ||
      MIN_OTHER_SUPPORT_POSITIONS < 0
  ) {
    stop("MIN_OTHER_SUPPORT_POSITIONS must be a non-negative integer.")
  }

  d[
    ,
    N_OTHER_SUPPORT_POSITIONS := 0L
  ]

  window_bp <- as.integer(
    SUPPORT_WINDOW_KB * 1000L
  )

  for (chr_now in unique(d$CHROM)) {
    idx_chr <- which(
      d$CHROM == chr_now &
        !is.na(d$POS)
    )

    if (!length(idx_chr)) {
      next
    }

    # Support universe is defined by SUPPORT_P.
    support_positions <- sort(
      unique(
        d$POS[
          idx_chr[
            !is.na(d$PVAL[idx_chr]) &
              d$PVAL[idx_chr] < SUPPORT_P
          ]
        ]
      )
    )

    if (!length(support_positions)) {
      next
    }

    candidate_positions <- d$POS[idx_chr]

    # Count DISTINCT support positions in the inclusive +/- window.
    # Because coordinates are integers, (p-window-1) is used for the lower
    # boundary in findInterval(). Subtract one when the candidate position
    # itself belongs to the support universe.
    n_within <- findInterval(
      candidate_positions + window_bp,
      support_positions
    ) -
      findInterval(
        candidate_positions - window_bp - 1L,
        support_positions
      )

    self_is_support <- candidate_positions %in% support_positions

    n_other <- n_within - as.integer(
      self_is_support
    )

    n_other[
      n_other < 0L
    ] <- 0L

    d$N_OTHER_SUPPORT_POSITIONS[
      idx_chr
    ] <- as.integer(
      n_other
    )
  }

  d[
    ,
    HAS_REGIONAL_SUPPORT :=
      N_OTHER_SUPPORT_POSITIONS >= MIN_OTHER_SUPPORT_POSITIONS
  ]

  d[
    ,
    IS_ISOLATED_CANDIDATE :=
      !HAS_REGIONAL_SUPPORT
  ]

  d[]
}

# 3. PHENOTYPE LABEL STANDARDIZATION

DISEASE_MAP <- c(
  "Cdisease_1"  = "Hypertension",
  "Cdisease_2"  = "Dyslipidemia",
  "Cdisease_3"  = "Diabetes",
  "Cdisease_4"  = "Cancer",
  "Cdisease_5"  = "Lung diseases",
  "Cdisease_6"  = "Liver diseases",
  "Cdisease_7"  = "Heart diseases",
  "Cdisease_8"  = "Stroke",
  "Cdisease_9"  = "Kidney diseases",
  "Cdisease_10" = "Digestive disease",
  "Cdisease_11" = "Emotional problems",
  "Cdisease_12" = "Memory-related disease",
  "Cdisease_13" = "Atrophy",
  "Cdisease_14" = "Parkinson disease",
  "Cdisease_15" = "Arthritis/rheumatism",
  "Cdisease_16" = "Asthma"
)

pretty_trait_label_one <- function(s) {
  s <- clean_text(s)
  sl <- tolower(s)

  if (grepl("alanine aminotransferase|(^|[^a-z])alt([^a-z]|$)", sl)) return("ALT")
  if (grepl("aspartate aminotransferase|(^|[^a-z])ast([^a-z]|$)", sl)) return("AST")
  if (grepl("gamma[- ]?glutamyl|(^|[^a-z])ggt([^a-z]|$)", sl)) return("GGT")

  if (grepl("total bilirubin|(^|[^a-z])tbil([^a-z]|$)", sl)) return("TBIL")
  if (grepl("indirect bilirubin|(^|[^a-z])ibil([^a-z]|$)", sl)) return("IBIL")
  if (grepl("direct bilirubin|(^|[^a-z])dbil([^a-z]|$)", sl)) return("DBIL")
  if (grepl("lactate dehydrogenase|(^|[^a-z])ldh([^a-z]|$)", sl)) return("LDH")

  if (grepl("serum creatinine|^creatinine$", sl)) return("Creatinine")
  if (grepl("cystatin[ -]?c", sl)) return("Cystatin C")
  if (grepl("serum urate|uric acid|urate/uric", sl)) return("Uric Acid")
  if (grepl("blood urea nitrogen|(^|[^a-z])bun([^a-z]|$)", sl)) return("BUN")

  if (grepl("hba1c|hbalc|glycated hemoglobin|glycated haemoglobin", sl)) return("HbA1c")
  if (grepl("hemoglobin|haemoglobin", sl)) return("Hemoglobin")
  if (grepl("hematocrit|haematocrit|(^|[^a-z])hct([^a-z]|$)", sl)) return("HCT")
  if (grepl("mean corpuscular volume|(^|[^a-z])mcv([^a-z]|$)", sl)) return("MCV")
  if (grepl("white blood cell|(^|[^a-z])wbc([^a-z]|$)", sl)) return("WBC")
  if (grepl("platelet", sl)) return("Platelet")

  if (grepl("creatine kinase|(^|[^a-z])ck([^a-z]|$)", sl)) return("CK")

  if (grepl("ldl cholesterol|low density lipoprotein|low-density lipoprotein", sl)) return("LDL-C")
  if (grepl("hdl cholesterol|high density lipoprotein|high-density lipoprotein", sl)) return("HDL-C")
  if (grepl("total cholesterol|^cholesterol$", sl)) return("Cholesterol")
  if (grepl("triglyceride", sl)) return("Triglycerides")
  if (grepl("dyslipidem", sl)) return("Dyslipidemia")

  if (grepl("blood glucose|fasting glucose|^glucose$", sl)) return("Glucose")
  if (grepl("type 2 diabetes|^diabetes$", sl)) return("Diabetes")
  if (grepl("hypertension", sl)) return("Hypertension")

  if (grepl("c-reactive protein|high crp|(^|[^a-z])crp([^a-z]|$)", sl)) return("High CRP")
  if (grepl("vitamin d", sl)) return("Vitamin D")
  if (grepl("menopause", sl)) return("Menopause")

  if (grepl("lung disease", sl)) return("Lung diseases")
  if (grepl("parkinson", sl)) return("Parkinson disease")

  s
}

pretty_trait_label <- function(x) {
  vapply(
    x,
    pretty_trait_label_one,
    character(1)
  )
}

fallback_label_from_code <- function(code) {
  if (code %in% names(DISEASE_MAP)) {
    return(unname(DISEASE_MAP[code]))
  }

  z <- tolower(code)

  lookup <- c(
    "bl_alt" = "ALT",
    "bl_ast" = "AST",
    "bl_ggt" = "GGT",
    "bl_tbil" = "TBIL",
    "bl_dbil" = "DBIL",
    "bl_ibil" = "IBIL",
    "bl_ldh" = "LDH",
    "bl_bun" = "BUN",
    "bl_crea" = "Creatinine",
    "bl_ua" = "Uric Acid",
    "bl_cysc" = "Cystatin C",
    "bl_ldl" = "LDL-C",
    "bl_hdl" = "HDL-C",
    "bl_tg" = "Triglycerides",
    "bl_cho" = "Cholesterol",
    "bl_wbc" = "WBC",
    "bl_mcv" = "MCV",
    "bl_plt" = "Platelet",
    "bl_hct" = "HCT",
    "bl_hgb" = "Hemoglobin",
    "bl_glu" = "Glucose",
    "bl_hbalc" = "HbA1c",
    "bl_hba1c" = "HbA1c",
    "bl_ck" = "CK",
    "bl_vd" = "Vitamin D",
    "hypertension" = "Hypertension",
    "diabetes" = "Diabetes",
    "dyslipidemia" = "Dyslipidemia",
    "crp_h" = "High CRP",
    "menopause" = "Menopause"
  )

  if (z %in% names(lookup)) {
    return(unname(lookup[z]))
  }

  code
}

# 4. DISCOVER ANNOTATED VCF FILES

parse_vcf_meta <- function(path) {
  b <- basename(path)

  code <- b
  atype <- "unknown"

  if (grepl("^gwas_cont_filt_withpca\\.", b)) {
    code <- sub("^gwas_cont_filt_withpca\\.", "", b)
    code <- sub("\\.glm\\.anno\\.vcf(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "continuous"

  } else if (grepl("^gwas_pheno_bi_withpca\\.", b)) {
    code <- sub("^gwas_pheno_bi_withpca\\.", "", b)
    code <- sub("\\.glm\\.logistic\\.anno\\.vcf(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "phenotype_binary"

  } else if (grepl("^gwas_disease_bi_withpca\\.", b)) {
    code <- sub("^gwas_disease_bi_withpca\\.", "", b)
    code <- sub("\\.glm\\.logistic\\.anno\\.vcf(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "disease_binary"

  } else {
    code <- sub("\\.anno\\.vcf(?:\\.gz)?$", "", b, perl = TRUE)

    if (grepl("^Cdisease_[0-9]+$", code)) {
      atype <- "disease_binary"
    }
  }

  data.table(
    file_path = path,
    file_name = b,
    PHENOTYPE_CODE = code,
    ANALYSIS_TYPE = atype
  )
}

vcf_files <- character()

for (d in ANNO_VCF_DIRS) {
  if (!dir.exists(d)) {
    stop("Annotation VCF directory does not exist: ", d)
  }

  vcf_files <- c(
    vcf_files,
    list.files(
      d,
      pattern = "\\.anno\\.vcf(\\.gz)?$",
      full.names = TRUE,
      recursive = FALSE
    )
  )
}

vcf_files <- sort(unique(vcf_files))

if (!length(vcf_files)) {
  stop("No *.anno.vcf or *.anno.vcf.gz files were found.")
}

vcf_meta <- rbindlist(
  lapply(vcf_files, parse_vcf_meta),
  fill = TRUE
)

vcf_meta[, CODE_KEY := norm_code(PHENOTYPE_CODE)]

# 5. ADD CURATED PHENOTYPE NAMES

if (file.exists(TRAIT_MAP_FILE)) {
  trait_map <- fread(
    TRAIT_MAP_FILE,
    sep = "\t",
    quote = "",
    na.strings = c("", "NA"),
    check.names = FALSE,
    showProgress = FALSE
  )

  code_col <- first_existing_column(
    names(trait_map),
    c("phenotype_code", "PHENOTYPE_CODE", "code")
  )

  name_col <- first_existing_column(
    names(trait_map),
    c("display_name", "PHENOTYPE", "phenotype", "trait")
  )

  tm <- unique(
    trait_map[
      ,
      .(
        CODE_KEY = norm_code(get(code_col)),
        MAP_DISPLAY_NAME = clean_text(get(name_col))
      )
    ],
    by = "CODE_KEY"
  )

  vcf_meta <- merge(
    vcf_meta,
    tm,
    by = "CODE_KEY",
    all.x = TRUE,
    sort = FALSE
  )
} else {
  vcf_meta[, MAP_DISPLAY_NAME := NA_character_]

  warning(
    "trait_map_curated.tsv was not found. ",
    "Fallback labels from file codes will be used."
  )
}

vcf_meta[
  is.na(MAP_DISPLAY_NAME) | !nzchar(MAP_DISPLAY_NAME),
  MAP_DISPLAY_NAME := vapply(
    PHENOTYPE_CODE,
    fallback_label_from_code,
    character(1)
  )
]

vcf_meta[
  ,
  PLOT_LABEL := pretty_trait_label(MAP_DISPLAY_NAME)
]

vcf_meta[
  ,
  EXCLUDED_BY_CODE := PHENOTYPE_CODE %chin% EXCLUDED_CODES
]

# Source preference when two files collapse to the same standardized label.
vcf_meta[
  ,
  SOURCE_PRIORITY := fcase(
    ANALYSIS_TYPE == "continuous", 1L,
    ANALYSIS_TYPE == "phenotype_binary", 2L,
    ANALYSIS_TYPE == "disease_binary", 3L,
    default = 4L
  )
]

# Remove known duplicate/derived codes first.
candidate_meta <- vcf_meta[
  EXCLUDED_BY_CODE == FALSE
]

# Resolve any remaining duplicate labels deterministically.
setorder(
  candidate_meta,
  PLOT_LABEL,
  SOURCE_PRIORITY,
  PHENOTYPE_CODE
)

duplicate_label_diagnostics <- candidate_meta[
  ,
  .(
    N_FILES = .N,
    FILES = paste(file_name, collapse = ";"),
    CODES = paste(PHENOTYPE_CODE, collapse = ";"),
    TYPES = paste(ANALYSIS_TYPE, collapse = ";")
  ),
  by = PLOT_LABEL
][
  N_FILES > 1L
]

candidate_meta[
  ,
  KEEP_AFTER_LABEL_DEDUP := seq_len(.N) == 1L,
  by = PLOT_LABEL
]

analysis_meta <- candidate_meta[
  KEEP_AFTER_LABEL_DEDUP == TRUE
]

fwrite(
  vcf_meta,
  file.path(
    OUTDIR,
    "00_all_vcf_mapping.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  duplicate_label_diagnostics,
  file.path(
    OUTDIR,
    "00_duplicate_label_diagnostics.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 6. PRIMARY SnpEff ANNOTATION PER VARIANT
# We deliberately assign ONE gene per variant to avoid GENE_ALL inflation.
# Selection:
# consider all ANN entries;
# retain protein_coding entries only;
# retain CORE or flank effects only;
# prefer a CORE/gene-body annotation over upstream/downstream;
# use original ANN order as tie-breaker.
# This keeps the old script's single-gene-per-variant idea but is slightly more
# robust than blindly using ANN entry #1 when that first entry is noncoding.

parse_primary_ann_one <- function(ann_raw) {
  empty <- c(
    Gene = NA_character_,
    Effect = NA_character_,
    BioType = NA_character_,
    IsCore = NA_character_,
    AnnOrder = NA_character_
  )

  if (is.na(ann_raw) || !nzchar(ann_raw)) {
    return(empty)
  }

  entries <- strsplit(
    ann_raw,
    ",",
    fixed = TRUE
  )[[1]]

  if (!length(entries)) {
    return(empty)
  }

  candidates <- vector(
    "list",
    length(entries)
  )

  n_keep <- 0L

  for (k in seq_along(entries)) {
    parts <- strsplit(
      entries[k],
      "|",
      fixed = TRUE
    )[[1]]

    if (length(parts) < 8L) {
      next
    }

    effect <- clean_text(parts[2])
    gene <- clean_text(parts[4])
    biotype <- clean_text(parts[8])

    is_core <- effect_matches(
      effect,
      CORE_EFFECTS
    )

    is_flank <- effect_matches(
      effect,
      FLANK_EFFECTS
    )

    if (
      biotype == "protein_coding" &&
        nzchar(gene) &&
        (is_core || is_flank)
    ) {
      n_keep <- n_keep + 1L

      candidates[[n_keep]] <- data.table(
        Gene = gene,
        Effect = effect,
        BioType = biotype,
        IsCore = is_core,
        AnnOrder = k
      )
    }
  }

  if (n_keep == 0L) {
    return(empty)
  }

  cand <- rbindlist(
    candidates[seq_len(n_keep)],
    fill = TRUE
  )

  # CORE first; ANN order second.
  setorder(
    cand,
    -IsCore,
    AnnOrder
  )

  best <- cand[1]

  c(
    Gene = best$Gene,
    Effect = best$Effect,
    BioType = best$BioType,
    IsCore = ifelse(best$IsCore, "TRUE", "FALSE"),
    AnnOrder = as.character(best$AnnOrder)
  )
}

# 7. READ ONE ANNOTATED VCF

read_one_vcf <- function(meta_row) {
  path <- meta_row$file_path
  code <- meta_row$PHENOTYPE_CODE
  label <- meta_row$PLOT_LABEL
  analysis_type <- meta_row$ANALYSIS_TYPE

  message(
    "Reading ",
    basename(path),
    " -> ",
    label
  )

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    d <- fread(
      cmd = paste(
        "gzip -dc",
        shQuote(path)
      ),
      skip = "#CHROM",
      sep = "\t",
      header = TRUE,
      quote = "",
      fill = TRUE,
      colClasses = "character",
      check.names = FALSE,
      showProgress = FALSE
    )
  } else {
    d <- fread(
      path,
      skip = "#CHROM",
      sep = "\t",
      header = TRUE,
      quote = "",
      fill = TRUE,
      colClasses = "character",
      check.names = FALSE,
      showProgress = FALSE
    )
  }

  if (!nrow(d)) {
    return(
      list(
        variants = data.table(),
        isolated_summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_RAW_CANDIDATES = 0L,
          N_SUPPORTED_CANDIDATES = 0L,
          N_ISOLATED_CANDIDATES = 0L,
          ISOLATED_FRACTION = NA_real_
        ),
        summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_VCF_ROWS = 0L,
          N_RAW_CANDIDATE_VARIANTS = 0L,
          N_SUPPORTED_CANDIDATE_VARIANTS = 0L,
          N_ISOLATED_CANDIDATE_VARIANTS = 0L,
          ISOLATED_FRACTION = NA_real_,
          N_CANDIDATE_VARIANTS = 0L,
          N_PRIMARY_ANNOTATED_VARIANTS = 0L,
          N_CREDIBLE_VARIANTS = 0L
        )
      )
    )
  }

  setnames(
    d,
    sub("^#", "", names(d))
  )

  required <- c(
    "CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "INFO"
  )

  missing <- setdiff(
    required,
    names(d)
  )

  if (length(missing)) {
    stop(
      "VCF missing required columns: ",
      paste(missing, collapse = ", "),
      "\nFile: ",
      path
    )
  }

  n_vcf_rows <- nrow(d)

  d[
    ,
    `:=`(
      CHROM = normalise_chr(CHROM),
      POS = suppressWarnings(as.integer(POS)),
      ID = clean_text(ID),
      REF = toupper(clean_text(REF)),
      ALT = toupper(clean_text(ALT))
    )
  ]

  d[
    !nzchar(ID) | ID == ".",
    ID := paste(
      CHROM,
      POS,
      REF,
      ALT,
      sep = "_"
    )
  ]

  d[
    ,
    PVAL := suppressWarnings(
      as.numeric(
        info_get(
          INFO,
          "PVAL"
        )
      )
    )
  ]

  # Candidate layer before regional-support filtering.
  d <- d[
    !is.na(PVAL) &
      PVAL > 0 &
      PVAL < P_CANDIDATE
  ]

  n_candidate_raw <- nrow(d)

  if (!nrow(d)) {
    return(
      list(
        variants = data.table(),
        isolated_summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_RAW_CANDIDATES = 0L,
          N_SUPPORTED_CANDIDATES = 0L,
          N_ISOLATED_CANDIDATES = 0L,
          ISOLATED_FRACTION = NA_real_
        ),
        summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_VCF_ROWS = n_vcf_rows,
          N_RAW_CANDIDATE_VARIANTS = 0L,
          N_SUPPORTED_CANDIDATE_VARIANTS = 0L,
          N_ISOLATED_CANDIDATE_VARIANTS = 0L,
          ISOLATED_FRACTION = NA_real_,
          N_CANDIDATE_VARIANTS = 0L,
          N_PRIMARY_ANNOTATED_VARIANTS = 0L,
          N_CREDIBLE_VARIANTS = 0L
        )
      )
    )
  }

  # Evaluate local regional support using DISTINCT genomic positions.
  d <- add_regional_support(
    d
  )

  n_supported <- sum(
    d$HAS_REGIONAL_SUPPORT %in% TRUE
  )

  n_isolated <- sum(
    d$IS_ISOLATED_CANDIDATE %in% TRUE
  )

  isolated_fraction <- if (
    n_candidate_raw > 0L
  ) {
    n_isolated /
      n_candidate_raw
  } else {
    NA_real_
  }

  isolated_summary <- data.table(
    PHENOTYPE_CODE = code,
    PLOT_LABEL = label,
    ANALYSIS_TYPE = analysis_type,
    N_RAW_CANDIDATES = n_candidate_raw,
    N_SUPPORTED_CANDIDATES = n_supported,
    N_ISOLATED_CANDIDATES = n_isolated,
    ISOLATED_FRACTION = isolated_fraction
  )

  # IMPORTANT:
  # only regionally supported candidates proceed to annotation / gene mapping.
  if (FILTER_ISOLATED_CANDIDATES) {
    d <- d[
      HAS_REGIONAL_SUPPORT == TRUE
    ]
  }

  n_candidate_supported_for_analysis <- nrow(d)

  if (!nrow(d)) {
    return(
      list(
        variants = data.table(),
        isolated_summary = isolated_summary,
        summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_VCF_ROWS = n_vcf_rows,
          N_RAW_CANDIDATE_VARIANTS = n_candidate_raw,
          N_SUPPORTED_CANDIDATE_VARIANTS = n_supported,
          N_ISOLATED_CANDIDATE_VARIANTS = n_isolated,
          ISOLATED_FRACTION = isolated_fraction,
          N_CANDIDATE_VARIANTS = n_candidate_supported_for_analysis,
          N_PRIMARY_ANNOTATED_VARIANTS = 0L,
          N_CREDIBLE_VARIANTS = 0L
        )
      )
    )
  }

  d[
    ,
    ANN_RAW := info_get(
      INFO,
      "ANN"
    )
  ]

  parsed <- t(
    vapply(
      d$ANN_RAW,
      parse_primary_ann_one,
      FUN.VALUE = c(
        Gene = "",
        Effect = "",
        BioType = "",
        IsCore = "",
        AnnOrder = ""
      )
    )
  )

  parsed <- as.data.table(
    parsed
  )

  d[
    ,
    `:=`(
      Gene = clean_text(parsed$Gene),
      Effect = clean_text(parsed$Effect),
      BioType = clean_text(parsed$BioType),
      IsCore = parsed$IsCore == "TRUE",
      AnnOrder = suppressWarnings(
        as.integer(
          parsed$AnnOrder
        )
      )
    )
  ]

  n_primary_annotated <- sum(
    nzchar(d$Gene)
  )

  # Remove variants without a usable primary protein-coding annotation.
  d <- d[
    nzchar(Gene) &
      BioType == "protein_coding"
  ]

  if (!nrow(d)) {
    return(
      list(
        variants = data.table(),
        isolated_summary = isolated_summary,
        summary = data.table(
          PHENOTYPE_CODE = code,
          PLOT_LABEL = label,
          ANALYSIS_TYPE = analysis_type,
          N_VCF_ROWS = n_vcf_rows,
          N_RAW_CANDIDATE_VARIANTS = n_candidate_raw,
          N_SUPPORTED_CANDIDATE_VARIANTS = n_supported,
          N_ISOLATED_CANDIDATE_VARIANTS = n_isolated,
          ISOLATED_FRACTION = isolated_fraction,
          N_CANDIDATE_VARIANTS = n_candidate_supported_for_analysis,
          N_PRIMARY_ANNOTATED_VARIANTS = n_primary_annotated,
          N_CREDIBLE_VARIANTS = 0L
        )
      )
    )
  }

  # Gene-body anchor rule:
  # a gene enters the credible set only if at least one CORE annotation exists
  # for that gene in this phenotype.
  anchored_genes <- unique(
    d[
      IsCore == TRUE,
      Gene
    ]
  )

  d[
    ,
    GENE_ANCHORED := Gene %chin% anchored_genes
  ]

  d <- d[
    GENE_ANCHORED == TRUE
  ]

  d[
    ,
    `:=`(
      PHENOTYPE_CODE = code,
      PLOT_LABEL = label,
      ANALYSIS_TYPE = analysis_type
    )
  ]

  d <- d[
    ,
    .(
      PHENOTYPE_CODE,
      PLOT_LABEL,
      ANALYSIS_TYPE,
      CHROM,
      POS,
      ID,
      REF,
      ALT,
      PVAL,
      Gene,
      Effect,
      BioType,
      IsCore,
      AnnOrder
    )
  ]

  list(
    variants = d,
    isolated_summary = isolated_summary,
    summary = data.table(
      PHENOTYPE_CODE = code,
      PLOT_LABEL = label,
      ANALYSIS_TYPE = analysis_type,
      N_VCF_ROWS = n_vcf_rows,
      N_RAW_CANDIDATE_VARIANTS = n_candidate_raw,
      N_SUPPORTED_CANDIDATE_VARIANTS = n_supported,
      N_ISOLATED_CANDIDATE_VARIANTS = n_isolated,
      ISOLATED_FRACTION = isolated_fraction,
      N_CANDIDATE_VARIANTS = n_candidate_supported_for_analysis,
      N_PRIMARY_ANNOTATED_VARIANTS = n_primary_annotated,
      N_CREDIBLE_VARIANTS = nrow(d)
    )
  )
}

# 8. READ ALL PHENOTYPES

variant_list <- list()
isolated_summary_list <- list()
summary_list <- list()

for (i in seq_len(nrow(analysis_meta))) {
  x <- read_one_vcf(
    analysis_meta[i]
  )

  variant_list[[i]] <- x$variants
  isolated_summary_list[[i]] <- x$isolated_summary
  summary_list[[i]] <- x$summary

  invisible(gc())
}

credible_variants <- rbindlist(
  variant_list,
  fill = TRUE,
  use.names = TRUE
)

isolated_candidate_summary <- rbindlist(
  isolated_summary_list,
  fill = TRUE,
  use.names = TRUE
)

vcf_summary <- rbindlist(
  summary_list,
  fill = TRUE,
  use.names = TRUE
)

fwrite(
  isolated_candidate_summary,
  file.path(
    OUTDIR,
    "01b_isolated_candidate_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  credible_variants,
  file.path(
    OUTDIR,
    "01_credible_primary_annotation_variants.tsv.gz"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 9. TRAIT x GENE MINIMUM-P TABLE

if (nrow(credible_variants)) {
  gene_minp <- credible_variants[
    ,
    .(
      GENE_MIN_P = min(
        PVAL,
        na.rm = TRUE
      ),
      CORE_MIN_P = {
        z <- PVAL[
          IsCore == TRUE
        ]

        if (length(z)) {
          min(z, na.rm = TRUE)
        } else {
          NA_real_
        }
      },
      N_VARIANTS = uniqueN(ID),
      N_CORE_VARIANTS = uniqueN(
        ID[
          IsCore == TRUE
        ]
      )
    ),
    by = .(
      PHENOTYPE_CODE,
      PLOT_LABEL,
      ANALYSIS_TYPE,
      Gene
    )
  ]

  gene_minp[
    ,
    GWS_GENE := GENE_MIN_P < P_GWS
  ]
} else {
  gene_minp <- data.table(
    PHENOTYPE_CODE = character(),
    PLOT_LABEL = character(),
    ANALYSIS_TYPE = character(),
    Gene = character(),
    GENE_MIN_P = numeric(),
    CORE_MIN_P = numeric(),
    N_VARIANTS = integer(),
    N_CORE_VARIANTS = integer(),
    GWS_GENE = logical()
  )
}

fwrite(
  gene_minp,
  file.path(
    OUTDIR,
    "02_trait_gene_minP.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 10. TRAIT DISPLAY SET BASED ON THE THREE ANALYSIS CLASSES
# IMPORTANT:
# continuous and phenotype_binary traits are not removed because of weak
# Jaccard or lack of GWS genes;
# disease_binary traits are filtered only by DISEASE_KEEP_RULE;
# known duplicates/derived traits were already removed above.

gene_counts <- gene_minp[
  ,
  .(
    N_CREDIBLE_GENES = uniqueN(Gene),
    N_GWS_CREDIBLE_GENES = uniqueN(
      Gene[
        GWS_GENE == TRUE
      ]
    )
  ),
  by = .(
    PHENOTYPE_CODE,
    PLOT_LABEL
  )
]

trait_summary <- merge(
  analysis_meta[
    ,
    .(
      PHENOTYPE_CODE,
      PLOT_LABEL,
      ANALYSIS_TYPE,
      file_name,
      file_path
    )
  ],
  vcf_summary,
  by = c(
    "PHENOTYPE_CODE",
    "PLOT_LABEL",
    "ANALYSIS_TYPE"
  ),
  all.x = TRUE,
  sort = FALSE
)

trait_summary <- merge(
  trait_summary,
  gene_counts,
  by = c(
    "PHENOTYPE_CODE",
    "PLOT_LABEL"
  ),
  all.x = TRUE,
  sort = FALSE
)

for (col in c(
  "N_VCF_ROWS",
  "N_RAW_CANDIDATE_VARIANTS",
  "N_SUPPORTED_CANDIDATE_VARIANTS",
  "N_ISOLATED_CANDIDATE_VARIANTS",
  "N_CANDIDATE_VARIANTS",
  "N_PRIMARY_ANNOTATED_VARIANTS",
  "N_CREDIBLE_VARIANTS",
  "N_CREDIBLE_GENES",
  "N_GWS_CREDIBLE_GENES"
)) {
  set(
    trait_summary,
    which(is.na(trait_summary[[col]])),
    col,
    0L
  )
}

trait_summary[
  is.na(ISOLATED_FRACTION) &
    N_RAW_CANDIDATE_VARIANTS > 0L,
  ISOLATED_FRACTION :=
    N_ISOLATED_CANDIDATE_VARIANTS /
      N_RAW_CANDIDATE_VARIANTS
]

trait_summary[
  ,
  TRAIT_CLASS := fcase(
    ANALYSIS_TYPE == "continuous",
    "continuous",

    ANALYSIS_TYPE == "phenotype_binary",
    "binary",

    ANALYSIS_TYPE == "disease_binary",
    "disease",

    default = "unknown"
  )
]

if (!DISEASE_KEEP_RULE %in% c(
  "has_candidate",
  "has_gws"
)) {
  stop(
    "DISEASE_KEEP_RULE must be 'has_candidate' or 'has_gws'."
  )
}

if (DISEASE_KEEP_RULE == "has_candidate") {

  trait_summary[
    ,
    DISEASE_HAS_RESULT :=
      N_SUPPORTED_CANDIDATE_VARIANTS >= MIN_DISEASE_CANDIDATE_VARIANTS
  ]

} else if (DISEASE_KEEP_RULE == "has_gws") {

  trait_summary[
    ,
    DISEASE_HAS_RESULT :=
      N_GWS_CREDIBLE_GENES >= MIN_DISEASE_GWS_GENES
  ]

}

trait_summary[
  ,
  KEEP_IN_MAIN_FIGURE := fcase(
    TRAIT_CLASS %in% c(
      "continuous",
      "binary"
    ) & KEEP_ALL_CONTINUOUS_AND_BINARY,
    TRUE,

    TRAIT_CLASS == "disease",
    DISEASE_HAS_RESULT,

    TRAIT_CLASS == "unknown" &
      KEEP_UNKNOWN_IF_CANDIDATE &
      N_SUPPORTED_CANDIDATE_VARIANTS > 0L,
    TRUE,

    default = FALSE
  )
]

display_traits <- unique(
  trait_summary[
    KEEP_IN_MAIN_FIGURE == TRUE,
    PLOT_LABEL
  ]
)

fwrite(
  trait_summary,
  file.path(
    OUTDIR,
    "03_trait_summary_and_display_rule.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# Separate audit files make it easy to check why any phenotype is present/absent.
fwrite(
  trait_summary[
    TRAIT_CLASS == "disease"
  ],
  file.path(
    OUTDIR,
    "03b_disease_retention_diagnostics.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  trait_summary[
    KEEP_IN_MAIN_FIGURE == FALSE
  ],
  file.path(
    OUTDIR,
    "03c_traits_not_kept.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 11. COMPLETE CREDIBLE GENE SETS FOR JACCARD

gene_sets <- setNames(
  vector(
    "list",
    length(display_traits)
  ),
  display_traits
)

gene_p_vectors <- setNames(
  vector(
    "list",
    length(display_traits)
  ),
  display_traits
)

for (trait in display_traits) {
  d <- gene_minp[
    PLOT_LABEL == trait
  ]

  if (!nrow(d)) {
    gene_sets[[trait]] <- character()
    gene_p_vectors[[trait]] <- numeric()
  } else {
    d <- d[
      order(
        Gene
      )
    ]

    gene_sets[[trait]] <- d$Gene

    p <- d$GENE_MIN_P
    names(p) <- d$Gene
    gene_p_vectors[[trait]] <- p
  }
}

# 12. PAIRWISE JACCARD
# RAW:
#   normal Jaccard on complete credible P<1e-6 gene sets.
# DISPLAY:
#   keep the RAW Jaccard value only if at least one SHARED gene reaches
#   P<5e-8 in either phenotype.
# This avoids the old circular recurrent-gene prefilter and avoids v5's
# pair-specific denominator.

n_traits <- length(
  display_traits
)

jaccard_raw <- matrix(
  0,
  nrow = n_traits,
  ncol = n_traits,
  dimnames = list(
    display_traits,
    display_traits
  )
)

jaccard_display <- matrix(
  0,
  nrow = n_traits,
  ncol = n_traits,
  dimnames = list(
    display_traits,
    display_traits
  )
)

pair_list <- list()
pair_index <- 0L

for (i in seq_along(display_traits)) {
  trait_i <- display_traits[i]
  gi <- unique(
    gene_sets[[trait_i]]
  )
  pi <- gene_p_vectors[[trait_i]]

  for (j in seq_along(display_traits)) {
    trait_j <- display_traits[j]
    gj <- unique(
      gene_sets[[trait_j]]
    )
    pj <- gene_p_vectors[[trait_j]]

    shared <- intersect(
      gi,
      gj
    )

    union_set <- union(
      gi,
      gj
    )

    jac <- if (i == j) {
      if (length(gi)) 1 else 0
    } else if (length(union_set)) {
      length(shared) /
        length(union_set)
    } else {
      0
    }

    # At least one SHARED gene must be GWS in either trait.
    shared_gws <- character()

    if (length(shared)) {
      for (g in shared) {
        p_i <- if (g %in% names(pi)) pi[g] else NA_real_
        p_j <- if (g %in% names(pj)) pj[g] else NA_real_

        if (
          (!is.na(p_i) && p_i < P_GWS) ||
            (!is.na(p_j) && p_j < P_GWS)
        ) {
          shared_gws <- c(
            shared_gws,
            g
          )
        }
      }
    }

    shared_gws <- unique(
      shared_gws
    )

    mask_pass <- if (i == j) {
      length(gi) > 0L
    } else {
      length(shared_gws) > 0L
    }

    jaccard_raw[i, j] <- jac
    jaccard_display[i, j] <- if (
      mask_pass
    ) {
      jac
    } else {
      0
    }

    if (j < i) {
      pair_index <- pair_index + 1L

      shared_detail <- if (
        length(shared)
      ) {
        paste(
          vapply(
            shared,
            function(g) {
              p_i <- if (g %in% names(pi)) pi[g] else NA_real_
              p_j <- if (g %in% names(pj)) pj[g] else NA_real_

              paste0(
                g,
                "[",
                trait_i,
                "=",
                ifelse(
                  is.na(p_i),
                  "NA",
                  format(
                    p_i,
                    scientific = TRUE,
                    digits = 4
                  )
                ),
                ";",
                trait_j,
                "=",
                ifelse(
                  is.na(p_j),
                  "NA",
                  format(
                    p_j,
                    scientific = TRUE,
                    digits = 4
                  )
                ),
                "]"
              )
            },
            character(1)
          ),
          collapse = ";"
        )
      } else {
        ""
      }

      pair_list[[pair_index]] <- data.table(
        Trait1 = trait_i,
        Trait2 = trait_j,
        N_gene_trait1 = length(gi),
        N_gene_trait2 = length(gj),
        N_shared = length(shared),
        N_shared_GWS_anchored = length(
          shared_gws
        ),
        Jaccard_raw = jac,
        GWS_anchor_pass = mask_pass,
        Jaccard_display = if (
          mask_pass
        ) {
          jac
        } else {
          0
        },
        Shared_genes = paste(
          shared,
          collapse = ";"
        ),
        GWS_anchored_shared_genes = paste(
          shared_gws,
          collapse = ";"
        ),
        Shared_gene_P_detail = shared_detail
      )
    }
  }
}

jaccard_pairs <- if (
  length(pair_list)
) {
  rbindlist(
    pair_list,
    fill = TRUE
  )
} else {
  data.table()
}

write_matrix_tsv <- function(mat, path) {
  fwrite(
    data.table(
      Trait = rownames(mat),
      as.data.table(mat)
    ),
    path,
    sep = "\t",
    quote = FALSE,
    na = ""
  )
}

write_matrix_tsv(
  jaccard_raw,
  file.path(
    OUTDIR,
    "04_jaccard_raw_complete_gene_sets.tsv"
  )
)

write_matrix_tsv(
  jaccard_display,
  file.path(
    OUTDIR,
    "05_jaccard_GWS_anchored_display.tsv"
  )
)

fwrite(
  jaccard_pairs,
  file.path(
    OUTDIR,
    "06_jaccard_pair_details.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 13. STRICT FINAL LEAD GENE SETS FOR NETWORK + STRICT COMPARISON MATRIX

if (!file.exists(FINAL_LEAD_TABLE)) {
  stop(
    "Final lead table not found:\n",
    FINAL_LEAD_TABLE,
    "\nCopy this small file from the previous final GWAS pipeline."
  )
}

lead <- fread(
  FINAL_LEAD_TABLE,
  sep = "\t",
  quote = "",
  na.strings = c("", "NA"),
  check.names = FALSE,
  showProgress = FALSE
)

required_lead_cols <- c(
  "PHENOTYPE_CODE",
  "PHENOTYPE",
  "PVAL",
  "GENE_ALL",
  "ID",
  "IS_PRIMARY_LEAD",
  "IS_ISOLATED_SIGNAL"
)

missing_lead_cols <- setdiff(
  required_lead_cols,
  names(lead)
)

if (length(missing_lead_cols)) {
  stop(
    "Final lead table is missing columns: ",
    paste(
      missing_lead_cols,
      collapse = ", "
    )
  )
}

lead[
  ,
  `:=`(
    PVAL = suppressWarnings(
      as.numeric(PVAL)
    ),
    IS_PRIMARY_LEAD = as_logical_safe(
      IS_PRIMARY_LEAD
    ),
    IS_ISOLATED_SIGNAL = as_logical_safe(
      IS_ISOLATED_SIGNAL
    )
  )
]

lead <- lead[
  !(PHENOTYPE_CODE %chin% EXCLUDED_CODES) &
    !is.na(PVAL) &
    PVAL < P_GWS &
    IS_PRIMARY_LEAD %in% TRUE &
    !(IS_ISOLATED_SIGNAL %in% TRUE)
]

lead[
  ,
  PLOT_LABEL := pretty_trait_label(
    PHENOTYPE
  )
]

lead_gene_long <- lead[
  ,
  {
    genes <- split_gene_symbols(
      GENE_ALL
    )

    if (!length(genes)) {
      NULL
    } else {
      .(
        Gene = genes
      )
    }
  },
  by = .(
    PHENOTYPE_CODE,
    PHENOTYPE,
    PLOT_LABEL,
    ID,
    PVAL
  )
]

lead_gene_long <- unique(
  lead_gene_long,
  by = c(
    "PLOT_LABEL",
    "ID",
    "Gene"
  )
)

fwrite(
  lead_gene_long,
  file.path(
    OUTDIR,
    "07_strict_final_lead_gene_long.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

lead_gene_sets <- split(
  lead_gene_long$Gene,
  lead_gene_long$PLOT_LABEL
)

lead_gene_sets <- lapply(
  lead_gene_sets,
  function(x) {
    sort(
      unique(
        clean_text(x)
      )
    )
  }
)

# Strict lead-only matrix, using EXACTLY the same displayed trait list.
strict_lead_jaccard <- matrix(
  0,
  nrow = n_traits,
  ncol = n_traits,
  dimnames = list(
    display_traits,
    display_traits
  )
)

for (i in seq_along(display_traits)) {
  gi <- if (
    display_traits[i] %in% names(
      lead_gene_sets
    )
  ) {
    lead_gene_sets[[
      display_traits[i]
    ]]
  } else {
    character()
  }

  for (j in seq_along(display_traits)) {
    gj <- if (
      display_traits[j] %in% names(
        lead_gene_sets
      )
    ) {
      lead_gene_sets[[
        display_traits[j]
      ]]
    } else {
      character()
    }

    u <- union(
      gi,
      gj
    )

    strict_lead_jaccard[i, j] <- if (
      i == j
    ) {
      if (length(gi)) 1 else 0
    } else if (length(u)) {
      length(
        intersect(
          gi,
          gj
        )
      ) /
        length(u)
    } else {
      0
    }
  }
}

write_matrix_tsv(
  strict_lead_jaccard,
  file.path(
    OUTDIR,
    "08_jaccard_strict_final_lead_genes.tsv"
  )
)

# 14. MODULE Gene Share + HYPERGEOMETRIC P + BH-FDR
# This retains the previous strict lead-based definition.
# Enrichment universe = all unique final lead-associated genes.

all_lead_genes <- sort(
  unique(
    lead_gene_long$Gene
  )
)

N_universe <- length(
  all_lead_genes
)

module_rows <- list()
module_index <- 0L

for (module_name in names(MODULES)) {
  requested <- MODULES[[module_name]]

  present <- intersect(
    requested,
    names(
      lead_gene_sets
    )
  )

  if (length(present) < 2L) {
    warning(
      "Module '",
      module_name,
      "' has fewer than two traits with strict lead genes."
    )
    next
  }

  for (trait in present) {
    trait_genes <- intersect(
      lead_gene_sets[[trait]],
      all_lead_genes
    )

    other_traits <- setdiff(
      present,
      trait
    )

    other_genes <- sort(
      unique(
        unlist(
          lead_gene_sets[
            other_traits
          ],
          use.names = FALSE
        )
      )
    )

    shared <- intersect(
      trait_genes,
      other_genes
    )

    n_trait <- length(
      trait_genes
    )

    n_other <- length(
      other_genes
    )

    n_shared <- length(
      shared
    )

    gene_share <- if (
      n_trait > 0L
    ) {
      n_shared /
        n_trait
    } else {
      NA_real_
    }

    p_value <- if (
      N_universe > 0L &&
        n_trait > 0L &&
        n_other > 0L &&
        n_other <= N_universe
    ) {
      phyper(
        q = n_shared - 1L,
        m = n_other,
        n = N_universe - n_other,
        k = n_trait,
        lower.tail = FALSE
      )
    } else {
      NA_real_
    }

    module_index <- module_index + 1L

    module_rows[[module_index]] <- data.table(
      env = module_name,
      spec = trait,
      N_trait_lead_genes = n_trait,
      N_other_module_lead_genes = n_other,
      N_shared_lead_genes = n_shared,
      Gene_Share = gene_share,
      P_value = p_value,
      Shared_genes = paste(
        shared,
        collapse = ";"
      ),
      Other_module_traits = paste(
        other_traits,
        collapse = ";"
      )
    )
  }
}

module_links <- if (
  length(module_rows)
) {
  rbindlist(
    module_rows,
    fill = TRUE
  )
} else {
  data.table()
}

if (nrow(module_links)) {
  module_links[
    ,
    FDR := p.adjust(
      P_value,
      method = "BH"
    )
  ]

  module_links[
    ,
    FDR_group := fcase(
      !is.na(FDR) & FDR < 0.001,
      "< 0.001",

      !is.na(FDR) & FDR < 0.01,
      "0.001-<0.01",

      !is.na(FDR) & FDR < 0.05,
      "0.01-<0.05",

      default = ">= 0.05"
    )
  ]

  # Compatibility columns for linkET.
  module_links[
    ,
    `:=`(
      r = Gene_Share,
      p = FDR
    )
  ]
}

fwrite(
  module_links,
  file.path(
    OUTDIR,
    "09_module_links_strict_leads.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 15. ANALYSIS PARAMETERS + PORTABLE RDS

parameters <- data.table(
  Parameter = c(
    "Candidate threshold",
    "GWS threshold",
    "Filter isolated candidates",
    "Support P threshold",
    "Support window kb",
    "Minimum other support positions",
    "Disease keep rule",
    "Minimum disease candidate variants",
    "Minimum disease GWS genes",
    "Variant-to-gene mapping",
    "Transcript biotype",
    "Gene anchor rule",
    "Old recurrent-gene prefilter",
    "Raw Jaccard definition",
    "Displayed-cell rule",
    "Continuous/binary display rule",
    "Disease display rule",
    "Strict network source",
    "Gene Share definition",
    "Enrichment P",
    "Multiple testing",
    "Enrichment universe"
  ),
  Value = c(
    format(
      P_CANDIDATE,
      scientific = TRUE
    ),
    format(
      P_GWS,
      scientific = TRUE
    ),
    FILTER_ISOLATED_CANDIDATES,
    format(
      SUPPORT_P,
      scientific = TRUE
    ),
    SUPPORT_WINDOW_KB,
    MIN_OTHER_SUPPORT_POSITIONS,
    DISEASE_KEEP_RULE,
    MIN_DISEASE_CANDIDATE_VARIANTS,
    MIN_DISEASE_GWS_GENES,
    "One primary SnpEff annotation per variant; CORE annotation preferred, ANN order as tie-breaker",
    "protein_coding only",
    "Gene must have >=1 CORE/gene-body annotation within that phenotype; flank annotations alone cannot create a gene",
    "NOT used",
    "Standard |A intersect B| / |A union B| on complete credible gene sets",
    "Show raw Jaccard only when >=1 shared gene has P<5e-8 in either trait",
    ifelse(
      KEEP_ALL_CONTINUOUS_AND_BINARY,
      "retain all nonduplicate continuous and phenotype_binary traits",
      "custom"
    ),
    paste0(
      DISEASE_KEEP_RULE,
      "; minimum supported candidates=",
      MIN_DISEASE_CANDIDATE_VARIANTS,
      "; minimum GWS genes=",
      MIN_DISEASE_GWS_GENES
    ),
    "final supported primary clumped nonisolated P<5e-8 leads",
    "|trait lead genes intersect union(other module lead genes)| / |trait lead genes|",
    "one-sided hypergeometric overlap enrichment",
    "Benjamini-Hochberg FDR across module-trait tests",
    "all unique final lead-associated genes"
  )
)

fwrite(
  parameters,
  file.path(
    OUTDIR,
    "10_analysis_parameters.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

saveRDS(
  list(
    trait_summary = trait_summary,
    isolated_candidate_summary = isolated_candidate_summary,
    display_traits = display_traits,

    credible_variants = credible_variants,
    gene_minp = gene_minp,
    credible_gene_sets = gene_sets,
    gene_p_vectors = gene_p_vectors,

    jaccard_raw = jaccard_raw,
    jaccard_GWS_anchored_display = jaccard_display,
    jaccard_pairs = jaccard_pairs,

    strict_lead_gene_long = lead_gene_long,
    strict_lead_gene_sets = lead_gene_sets,
    jaccard_strict_lead = strict_lead_jaccard,

    module_links = module_links,
    modules = MODULES,
    parameters = parameters
  ),
  file.path(
    OUTDIR,
    "cross_trait_gene_overlap_v8_plot_data.rds"
  )
)

message("\n============================================================")
message("STEP 1 v8 FINAL CLEAN COMPLETED")
message("============================================================")
message("Output directory: ", normalizePath(OUTDIR))
message("VCFs after duplicate-code/label handling: ", nrow(analysis_meta))
message("Traits retained for main figure: ", length(display_traits))
message("  continuous: ", sum(trait_summary$TRAIT_CLASS == "continuous" & trait_summary$KEEP_IN_MAIN_FIGURE))
message("  binary: ", sum(trait_summary$TRAIT_CLASS == "binary" & trait_summary$KEEP_IN_MAIN_FIGURE))
message("  disease: ", sum(trait_summary$TRAIT_CLASS == "disease" & trait_summary$KEEP_IN_MAIN_FIGURE))
message("Raw P<candidate variants: ", sum(isolated_candidate_summary$N_RAW_CANDIDATES, na.rm = TRUE))
message("Regionally supported candidate variants: ", sum(isolated_candidate_summary$N_SUPPORTED_CANDIDATES, na.rm = TRUE))
message("Isolated candidate variants removed: ", sum(isolated_candidate_summary$N_ISOLATED_CANDIDATES, na.rm = TRUE))
message("Credible candidate variants after annotation/anchor filtering: ", nrow(credible_variants))
message("Credible phenotype-gene pairs: ", nrow(gene_minp))
message("Strict final lead-gene rows: ", nrow(lead_gene_long))
message("Module tests: ", nrow(module_links))
message("")
message("Three heatmap matrices were calculated from one run:")
message("  04_jaccard_raw_complete_gene_sets.tsv")
message("  05_jaccard_GWS_anchored_display.tsv   <- recommended main version")
message("  08_jaccard_strict_final_lead_genes.tsv")
message("")
message("Main file for STEP 2:")
message("  cross_trait_gene_overlap_v8_plot_data.rds")
message("============================================================")
