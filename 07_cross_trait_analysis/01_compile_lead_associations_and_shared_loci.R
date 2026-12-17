# Compile lead associations and shared loci

# CHARLS GWAS publication tables
# Workbook labels S3–S6 correspond to Supplementary Tables 7–10.
# Inputs:
#   Step 2:
# gwas_catalog_trait_specific_novelty_results/
# 01_phenotype_summary.tsv
# 02_primary_supported_lead_associations.tsv
#   Step 3:
# gwas_catalog_trait_specific_novelty_results/
# step3_trait_specific_LD_refinement/
# 01_candidate_leads_LD_refined.tsv
# The script can fall back to the corresponding Step 2/Step 3 Excel workbooks
# when the TSV files are unavailable.
# Output:
#   gwas_association_tables.xlsx
# Workbook:
#   Table_S3_TraitSummary
#   Table_S4_LeadSignals
#   Table_S5_SharedLoci
#   Table_S6_SharedGenes
# Current primary phenotype rule:
#   * Retain quantitative biomarkers in continuous form.
#   * Exclude threshold-derived binary versions of the same biomarkers.
#   * Exclude duplicated disease definitions and unresolved composite traits.
#   * Exclude isolated variants before clumping.
# Study counts used for consistency checks
#   47 primary phenotypes
#   187 nonisolated genome-wide significant lead associations
#   24 shared genomic regions
#   33 shared genes
# Differences trigger warnings and leave the observed results unchanged.

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop(
      "Missing R package: data.table\n",
      "Install with: install.packages('data.table')"
    )
  }

  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop(
      "Missing R package: openxlsx\n",
      "Install with: install.packages('openxlsx')"
    )
  }

  library(data.table)
  library(openxlsx)
})

# 1. Configuration

STEP2_DIR <- "gwas_catalog_trait_specific_novelty_results"

STEP3_DIR <- file.path(
  STEP2_DIR,
  "step3_trait_specific_LD_refinement"
)

OUTPUT_FILE <- "gwas_association_tables.xlsx"

P_GWS <- 5e-8
SHARED_LOCUS_GAP_KB <- 500

# These phenotypes are not included in the nonredundant primary set.
# Reasons:
# Cdisease_1/2/3 duplicate the retained Hypertension/Dyslipidemia/Diabetes.
# Threshold-derived binaries duplicate continuous biomarkers.
# Diagnosed_hyp_conditional duplicates hypertension.
# Liquid_ab and Metabolic_disease are unresolved/broad composites.
# Liver has an empty result file; Cdisease_6 is retained.
PRIMARY_EXCLUDED_CODES <- c(
  "Cdisease_1",
  "Cdisease_2",
  "Cdisease_3",
  "Anemia",
  "BUN_h",
  "CHO_h",
  "CYSc_h",
  "Diagnosed_hyp_conditional",
  "HDL_l",
  "Kidney_GFR_EPI",
  "LDL_h",
  "Dyslipidemia",
  "bl_cysc",
  "Liver",
  "Metabolic_disease",
  "Pre_diabetes",
  "TG_h",
  "UA_h",
  "VD_l"
)

EXPECTED_PRIMARY_PHENOTYPES <- 47L
EXPECTED_GWS_LEADS <- 187L
EXPECTED_SHARED_LOCI <- 24L
EXPECTED_SHARED_GENES <- 33L

# 2. Input paths and fallback workbooks

STEP2_SUMMARY_TSV <- c(
  file.path(STEP2_DIR, "01_phenotype_summary.tsv"),
  "01_phenotype_summary.tsv"
)

STEP2_LEADS_TSV <- c(
  file.path(STEP2_DIR, "02_primary_supported_lead_associations.tsv"),
  "02_primary_supported_lead_associations.tsv"
)

STEP3_ALL_REFINED_TSV <- c(
  file.path(STEP3_DIR, "01_candidate_leads_LD_refined.tsv"),
  file.path(STEP3_DIR, "01_candidate_leads_LD_refined.tsv.gz"),
  "01_candidate_leads_LD_refined.tsv",
  "01_candidate_leads_LD_refined.tsv.gz"
)

STEP2_WORKBOOK <- c(
  file.path(
    STEP2_DIR,
    "Supplementary_GWAS_trait_specific_novelty.xlsx"
  ),
  "Supplementary_GWAS_trait_specific_novelty.xlsx"
)

STEP3_WORKBOOK <- c(
  file.path(
    STEP3_DIR,
    "Supplementary_GWAS_trait_specific_LD_refinement.xlsx"
  ),
  "Supplementary_GWAS_trait_specific_LD_refinement.xlsx"
)

# 3. General helpers

first_existing <- function(paths) {
  paths <- unique(paths)
  found <- paths[file.exists(paths)]

  if (length(found)) {
    found[1]
  } else {
    NA_character_
  }
}

read_table_with_fallback <- function(
  tsv_paths,
  xlsx_paths,
  sheet_name,
  description
) {
  tsv_file <- first_existing(tsv_paths)

  if (!is.na(tsv_file)) {
    message("Reading ", description, ": ", tsv_file)

    return(
      fread(
        tsv_file,
        sep = "\t",
        quote = "",
        na.strings = c("", "NA"),
        check.names = FALSE,
        showProgress = TRUE
      )
    )
  }

  xlsx_file <- first_existing(xlsx_paths)

  if (!is.na(xlsx_file)) {
    message(
      "TSV not found; reading ",
      description,
      " from workbook: ",
      xlsx_file,
      " [",
      sheet_name,
      "]"
    )

    return(
      as.data.table(
        openxlsx::read.xlsx(
          xlsx_file,
          sheet = sheet_name,
          detectDates = FALSE,
          check.names = FALSE
        )
      )
    )
  }

  stop(
    "Unable to find ",
    description,
    ".\nExpected one of:\n  ",
    paste(c(tsv_paths, xlsx_paths), collapse = "\n  ")
  )
}

require_columns <- function(data, required, object_name) {
  missing_columns <- setdiff(required, names(data))

  if (length(missing_columns)) {
    stop(
      object_name,
      " is missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

as_flag <- function(x) {
  if (is.logical(x)) return(x)

  value <- tolower(trimws(as.character(x)))

  result <- rep(NA, length(value))
  result[value %in% c("true", "t", "1", "yes", "y")] <- TRUE
  result[value %in% c("false", "f", "0", "no", "n")] <- FALSE

  result
}

to_numeric_columns <- function(data, columns) {
  for (column_name in intersect(columns, names(data))) {
    set(
      data,
      j = column_name,
      value = suppressWarnings(
        as.numeric(data[[column_name]])
      )
    )
  }

  invisible(data)
}

to_logical_columns <- function(data, columns) {
  for (column_name in intersect(columns, names(data))) {
    set(
      data,
      j = column_name,
      value = as_flag(data[[column_name]])
    )
  }

  invisible(data)
}

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[[:cntrl:]]+", " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

normalise_chr <- function(x) {
  x <- clean_text(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  x[x == "23"] <- "X"
  x[x == "24"] <- "Y"
  x[x %in% c("M", "25")] <- "MT"
  toupper(x)
}

chromosome_order <- function(x) {
  x <- normalise_chr(x)

  result <- suppressWarnings(as.integer(x))
  result[x == "X"] <- 23L
  result[x == "Y"] <- 24L
  result[x %in% c("M", "MT")] <- 25L
  result[is.na(result)] <- 99L

  result
}

collapse_nonempty <- function(x, separator = "; ") {
  x <- clean_text(x)
  x <- x[nzchar(x)]

  if (!length(x)) {
    return("")
  }

  paste(unique(x), collapse = separator)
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
  unique(genes[nzchar(genes)])
}

format_sig <- function(x, digits = 4L) {
  if (length(x) == 0L || is.na(x)) return("")

  format(
    signif(x, digits),
    scientific = FALSE,
    trim = TRUE,
    big.mark = ""
  )
}

format_effect_ci <- function(
  measure,
  effect,
  lower,
  upper
) {
  if (is.na(effect)) return("")

  measure <- clean_text(measure)
  if (!nzchar(measure)) measure <- "Effect"

  effect_text <- format_sig(effect)

  if (!is.na(lower) && !is.na(upper)) {
    paste0(
      measure,
      "=",
      effect_text,
      " (",
      format_sig(lower),
      ", ",
      format_sig(upper),
      ")"
    )
  } else {
    paste0(measure, "=", effect_text)
  }
}

humanise_ld_coverage <- function(x) {
  x <- clean_text(x)

  mapping <- c(
    "Sufficient_for_LD_interpretation" =
      "Sufficient for LD interpretation",

    "No_same_trait_Catalog_position_in_LD_window" =
      "No same trait Catalog position in LD window",

    "Unresolved_no_same_trait_Catalog_position_in_PLINK" =
      "Unresolved no same trait Catalog position in PLINK"
  )

  output <- unname(mapping[x])
  missing <- is.na(output) | !nzchar(output)

  output[missing] <- gsub("_", " ", x[missing], fixed = TRUE)
  output
}

append_unique_flag <- function(flags, new_flag) {
  new_flag <- clean_text(new_flag)

  if (!nzchar(new_flag)) {
    return(flags)
  }

  unique(c(flags, new_flag))
}

quality_review_text <- function(
  hwe_flag,
  variant_type,
  chromosome,
  publication_review_flag,
  ld_novelty
) {
  flags <- character()

  if (isTRUE(hwe_flag)) {
    flags <- append_unique_flag(flags, "HWE review")
  }

  if (
    nzchar(clean_text(variant_type)) &&
      clean_text(variant_type) != "SNV"
  ) {
    flags <- append_unique_flag(
      flags,
      "INDEL/complex variant"
    )
  }

  if (normalise_chr(chromosome) == "X") {
    flags <- append_unique_flag(
      flags,
      "X-chromosome QC"
    )
  }

  review_mapping <- c(
    "No_major_step3_flag" = "No major step3 flag",
    "Limited_regional_support" = "Limited regional support",
    "LD_coverage_unresolved" = "LD coverage unresolved",
    "HWE_review" = "HWE review",
    "INDEL_or_complex_variant_review" =
      "INDEL or complex variant review"
  )

  publication_review_flag <- clean_text(
    publication_review_flag
  )

  if (nzchar(publication_review_flag)) {
    mapped_flag <- unname(
      review_mapping[publication_review_flag]
    )

    if (is.na(mapped_flag) || !nzchar(mapped_flag)) {
      mapped_flag <- gsub(
        "_",
        " ",
        publication_review_flag,
        fixed = TRUE
      )
    }

    flags <- append_unique_flag(flags, mapped_flag)
  }

  if (
    clean_text(ld_novelty) ==
      "Unresolved_no_same_trait_Catalog_position_in_PLINK"
  ) {
    flags <- append_unique_flag(
      flags,
      "LD coverage unresolved"
    )
  }

  collapse_nonempty(flags)
}

# 4. Primary phenotype categories

category_for_code <- function(code, analysis_type) {
  code <- clean_text(code)
  analysis_type <- clean_text(analysis_type)

  result <- rep(NA_character_, length(code))

  result[code %in% c(
    "bl_hgb",
    "bl_mcv",
    "bl_plt",
    "bl_wbc",
    "bl_hct"
  )] <- "Blood cells"

  result[code %in% c(
    "bl_ua",
    "bl_bun",
    "bl_crea"
  )] <- "Renal"

  result[code %in% c(
    "bl_hdl",
    "bl_cho",
    "bl_tg",
    "bl_ldl",
    "Liquid_ab"
  )] <- "Lipids"

  result[code %in% c(
    "bl_tbil",
    "bl_ibil",
    "bl_dbil",
    "bl_ldh",
    "bl_ggt",
    "bl_ast",
    "bl_alt"
  )] <- "Liver biomarkers"

  result[code %in% c(
    "bl_hbalc",
    "bl_glu"
  )] <- "Metabolic"

  result[code %in% c(
    "bl_vd",
    "bl_ck"
  )] <- "Other quantitative"

  result[
    is.na(result) &
      analysis_type == "phenotype_binary"
  ] <- "Clinical binary"

  result[
    is.na(result) &
      analysis_type == "disease_binary"
  ] <- "Diseases"

  result[is.na(result)] <- "Other"
  result
}

CATEGORY_LEVELS <- c(
  "Blood cells",
  "Renal",
  "Lipids",
  "Liver biomarkers",
  "Metabolic",
  "Other quantitative",
  "Clinical binary",
  "Diseases",
  "Other"
)

category_rank <- function(x) {
  rank <- match(x, CATEGORY_LEVELS)
  rank[is.na(rank)] <- length(CATEGORY_LEVELS) + 1L
  rank
}

# 5. Read Step 2 and Step 3 data

step2_summary <- read_table_with_fallback(
  STEP2_SUMMARY_TSV,
  STEP2_WORKBOOK,
  "Phenotype_summary",
  "Step 2 phenotype summary"
)

step2_leads <- read_table_with_fallback(
  STEP2_LEADS_TSV,
  STEP2_WORKBOOK,
  "Primary_supported_leads",
  "Step 2 primary supported leads"
)

step3_all <- read_table_with_fallback(
  STEP3_ALL_REFINED_TSV,
  STEP3_WORKBOOK,
  "All_LD_refined",
  "Step 3 all LD-refined candidate leads"
)

require_columns(
  step2_summary,
  c(
    "phenotype_code",
    "phenotype",
    "analysis_type",
    "n_variants_p_lt_1e6",
    "n_variants_p_lt_5e_8",
    "n_isolated_variants_p_lt_5e_8",
    "n_primary_gws_lead_associations",
    "primary_gws_known_same_trait",
    "primary_gws_candidate_novel_exact_trait_total"
  ),
  "Step 2 phenotype summary"
)

require_columns(
  step2_leads,
  c(
    "PHENOTYPE_CODE",
    "PHENOTYPE",
    "ANALYSIS_TYPE",
    "CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "AF",
    "PVAL",
    "EFFECT_MEASURE",
    "EFFECT",
    "EFFECT_L95",
    "EFFECT_U95",
    "HWE_P",
    "HWE_REVIEW_FLAG",
    "VARIANT_TYPE",
    "MOST_SEVERE_CONSEQUENCE",
    "GENE_ALL",
    "N_SUPPORT_50KB",
    "IS_ISOLATED_SIGNAL",
    "IS_PRIMARY_LEAD",
    "NOVEL_FOR_EXACT_TRAIT_WINDOW",
    "STRICT_NEAREST_TRAITS",
    "STRICT_NEAREST_PMIDS",
    "ANY_NEAREST_TRAITS",
    "ANY_NEAREST_PMIDS"
  ),
  "Step 2 primary supported leads"
)

require_columns(
  step3_all,
  c(
    "PHENOTYPE_CODE",
    "ID",
    "STRICT_MAX_R2",
    "STRICT_LD_COVERAGE_STATUS",
    "LD_REFINED_TRAIT_NOVELTY",
    "FINAL_EXACT_TRAIT_NOVEL_CANDIDATE",
    "PUBLICATION_REVIEW_FLAG",
    "PUBLICATION_PRIORITY"
  ),
  "Step 3 all LD-refined candidate leads"
)

to_numeric_columns(
  step2_summary,
  c(
    "n_variants_p_lt_1e6",
    "n_variants_p_lt_5e_8",
    "n_isolated_variants_p_lt_5e_8",
    "n_primary_gws_lead_associations",
    "primary_gws_known_same_trait",
    "primary_gws_candidate_novel_exact_trait_total"
  )
)

to_numeric_columns(
  step2_leads,
  c(
    "POS",
    "AF",
    "PVAL",
    "EFFECT",
    "EFFECT_L95",
    "EFFECT_U95",
    "HWE_P",
    "N_SUPPORT_50KB"
  )
)

to_logical_columns(
  step2_leads,
  c(
    "HWE_REVIEW_FLAG",
    "IS_ISOLATED_SIGNAL",
    "IS_PRIMARY_LEAD",
    "NOVEL_FOR_EXACT_TRAIT_WINDOW"
  )
)

to_numeric_columns(
  step3_all,
  c(
    "STRICT_MAX_R2",
    "PVAL"
  )
)

to_logical_columns(
  step3_all,
  c(
    "FINAL_EXACT_TRAIT_NOVEL_CANDIDATE"
  )
)

# 6. Define the nonredundant primary phenotype set

primary_summary <- copy(
  step2_summary[
    !(phenotype_code %chin% PRIMARY_EXCLUDED_CODES)
  ]
)

primary_summary[
  ,
  Category := category_for_code(
    phenotype_code,
    analysis_type
  )
]

primary_codes <- primary_summary$phenotype_code

if (nrow(primary_summary) != EXPECTED_PRIMARY_PHENOTYPES) {
  warning(
    "Primary phenotype count is ",
    nrow(primary_summary),
    "; the archived reference count is ",
    EXPECTED_PRIMARY_PHENOTYPES,
    ". Check PRIMARY_EXCLUDED_CODES if this change was not intended."
  )
}

# Retain only:
#   * primary phenotypes
#   * genome-wide significant leads
#   * Step 2 primary clumped leads
#   * nonisolated signals
primary_gws <- copy(
  step2_leads[
    PHENOTYPE_CODE %chin% primary_codes &
      !is.na(PVAL) &
      PVAL < P_GWS &
      IS_PRIMARY_LEAD %in% TRUE &
      !(IS_ISOLATED_SIGNAL %in% TRUE)
  ]
)

primary_gws[
  ,
  Category := category_for_code(
    PHENOTYPE_CODE,
    ANALYSIS_TYPE
  )
]

primary_gws[, CHROM := normalise_chr(CHROM)]
primary_gws[, CHR_ORDER := chromosome_order(CHROM)]
primary_gws[, SOURCE_ORDER := seq_len(.N)]

if (nrow(primary_gws) != EXPECTED_GWS_LEADS) {
  warning(
    "Primary GWS lead count is ",
    nrow(primary_gws),
    "; the archived reference count is ",
    EXPECTED_GWS_LEADS,
    "."
  )
}

# 7. Integrate Step 3 LD-refinement fields

step3_annotation <- unique(
  step3_all[
    ,
    .(
      PHENOTYPE_CODE,
      ID,
      STRICT_MAX_R2,
      STRICT_LD_COVERAGE_STATUS,
      LD_REFINED_TRAIT_NOVELTY,
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
      PUBLICATION_REVIEW_FLAG,
      PUBLICATION_PRIORITY
    )
  ],
  by = c("PHENOTYPE_CODE", "ID")
)

primary_gws <- merge(
  primary_gws,
  step3_annotation,
  by = c("PHENOTYPE_CODE", "ID"),
  all.x = TRUE,
  sort = FALSE
)

setorder(primary_gws, SOURCE_ORDER)

primary_gws[
  is.na(FINAL_EXACT_TRAIT_NOVEL_CANDIDATE),
  FINAL_EXACT_TRAIT_NOVEL_CANDIDATE := FALSE
]

primary_gws[
  ,
  NOVELTY_STATUS_PUBLICATION := fcase(
    !(NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE),
    "Previously reported for same phenotype",

    FINAL_EXACT_TRAIT_NOVEL_CANDIDATE %in% TRUE,
    "LD-refined candidate exact-trait extension",

    LD_REFINED_TRAIT_NOVELTY ==
      "Possible_same_trait_LD_r2_0.2_to_0.6",
    "Possible previously reported same-trait locus",

    LD_REFINED_TRAIT_NOVELTY ==
      "Unresolved_no_same_trait_Catalog_position_in_PLINK",
    "Unresolved same-trait LD coverage",

    default = "Step 2 exact-trait candidate extension"
  )
]

primary_gws[
  ,
  LD_COVERAGE_PUBLICATION := fifelse(
    !(NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE),
    "Not required",
    humanise_ld_coverage(STRICT_LD_COVERAGE_STATUS)
  )
]

primary_gws[
  ,
  RELEVANT_PRIOR_TRAITS := fifelse(
    NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE,
    clean_text(ANY_NEAREST_TRAITS),
    clean_text(STRICT_NEAREST_TRAITS)
  )
]

primary_gws[
  ,
  RELEVANT_PRIOR_PMIDS := fifelse(
    NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE,
    clean_text(ANY_NEAREST_PMIDS),
    clean_text(STRICT_NEAREST_PMIDS)
  )
]

# Other primary phenotypes sharing the exact lead ID.
primary_gws[
  ,
  OTHER_PRIMARY_PHENOTYPES := vapply(
    PHENOTYPE_CODE,
    function(current_code) {
      collapse_nonempty(
        unique(
          PHENOTYPE[PHENOTYPE_CODE != current_code]
        )
      )
    },
    character(1)
  ),
  by = ID
]

primary_gws[
  ,
  EFFECT_CI_TEXT := mapply(
    format_effect_ci,
    EFFECT_MEASURE,
    EFFECT,
    EFFECT_L95,
    EFFECT_U95,
    USE.NAMES = FALSE
  )
]

primary_gws[
  ,
  QUALITY_REVIEW_FLAG := mapply(
    quality_review_text,
    HWE_REVIEW_FLAG,
    VARIANT_TYPE,
    CHROM,
    PUBLICATION_REVIEW_FLAG,
    LD_REFINED_TRAIT_NOVELTY,
    USE.NAMES = FALSE
  )
]

primary_gws[
  ,
  PUBLICATION_PRIORITY_DISPLAY := fifelse(
    NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE,
    clean_text(PUBLICATION_PRIORITY),
    ""
  )
]

# 8. Table S3: phenotype-level summary

step3_counts <- primary_gws[
  NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE,
  .(
    Final_LD_refined_GWS_candidates = sum(
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE %in% TRUE
    ),

    Moderate_same_trait_LD = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Possible_same_trait_LD_r2_0.2_to_0.6",
      na.rm = TRUE
    ),

    Unresolved_same_trait_LD = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Unresolved_no_same_trait_Catalog_position_in_PLINK",
      na.rm = TRUE
    )
  ),
  by = PHENOTYPE_CODE
]

top_leads <- primary_gws[
  order(PVAL),
  .SD[1],
  by = PHENOTYPE_CODE
][
  ,
  .(
    PHENOTYPE_CODE,
    Top_lead_variant = ID,
    Top_annotated_genes = clean_text(GENE_ALL),
    Minimum_P = PVAL
  )
]

table_s3_data <- merge(
  primary_summary,
  step3_counts,
  by.x = "phenotype_code",
  by.y = "PHENOTYPE_CODE",
  all.x = TRUE,
  sort = FALSE
)

table_s3_data <- merge(
  table_s3_data,
  top_leads,
  by.x = "phenotype_code",
  by.y = "PHENOTYPE_CODE",
  all.x = TRUE,
  sort = FALSE
)

for (column_name in c(
  "Final_LD_refined_GWS_candidates",
  "Moderate_same_trait_LD",
  "Unresolved_same_trait_LD"
)) {
  table_s3_data[
    is.na(get(column_name)),
    (column_name) := 0
  ]
}

table_s3_data[
  ,
  CATEGORY_ORDER := category_rank(Category)
]

setorder(
  table_s3_data,
  CATEGORY_ORDER,
  -n_primary_gws_lead_associations,
  phenotype
)

table_s3 <- table_s3_data[
  ,
  .(
    Category,
    Phenotype = phenotype,
    Code = phenotype_code,
    `Analysis type` = gsub(
      "_",
      " ",
      analysis_type,
      fixed = TRUE
    ),
    `Candidate variants\nP<1×10⁻⁶` =
      as.integer(n_variants_p_lt_1e6),
    `GWS variants\nP<5×10⁻⁸` =
      as.integer(n_variants_p_lt_5e_8),
    `Isolated GWS\nvariants removed` =
      as.integer(n_isolated_variants_p_lt_5e_8),
    `Independent GWS\nlead associations` =
      as.integer(n_primary_gws_lead_associations),
    `Previously reported\nsame phenotype` =
      as.integer(primary_gws_known_same_trait),
    `Step 2 exact-trait\ncandidate extensions` =
      as.integer(
        primary_gws_candidate_novel_exact_trait_total
      ),
    `Final LD-refined\nGWS candidates` =
      as.integer(Final_LD_refined_GWS_candidates),
    `Moderate same-trait\nLD (0.2–0.6)` =
      as.integer(Moderate_same_trait_LD),
    `Unresolved same-trait\nLD coverage` =
      as.integer(Unresolved_same_trait_LD),
    `Top lead variant` = clean_text(
      Top_lead_variant
    ),
    `Top annotated gene(s)` = clean_text(
      Top_annotated_genes
    ),
    `Minimum P` = Minimum_P
  )
]

# Phenotype order used by the cross-trait tables.
phenotype_order_map <- setNames(
  seq_len(nrow(table_s3)),
  table_s3$Code
)

collapse_phenotypes_in_order <- function(
  codes,
  names_vector
) {
  unique_data <- unique(
    data.table(
      code = clean_text(codes),
      name = clean_text(names_vector)
    )
  )

  unique_data <- unique_data[
    nzchar(code) &
      nzchar(name)
  ]

  if (!nrow(unique_data)) return("")

  unique_data[
    ,
    ORDER := phenotype_order_map[code]
  ]

  unique_data[
    is.na(ORDER),
    ORDER := 99999L
  ]

  setorder(unique_data, ORDER, name)
  paste(unique_data$name, collapse = "; ")
}

collapse_categories_in_order <- function(x) {
  x <- unique(clean_text(x))
  x <- x[nzchar(x)]

  if (!length(x)) return("")

  x[order(category_rank(x))]
}

collapse_category_string <- function(x) {
  paste(
    collapse_categories_in_order(x),
    collapse = "; "
  )
}

# 9. Table S4: all nonisolated primary GWS lead associations

table_s4_data <- copy(primary_gws)

setorder(
  table_s4_data,
  CHR_ORDER,
  POS,
  PHENOTYPE
)

table_s4_data[
  ,
  CATEGORY_ORDER := category_rank(Category)
]

setorder(
  table_s4_data,
  CATEGORY_ORDER,
  PHENOTYPE,
  CHR_ORDER,
  POS
)

table_s4 <- table_s4_data[
  ,
  .(
    Category,
    Phenotype = PHENOTYPE,
    Chr = CHROM,
    Position = as.integer(POS),
    `Lead variant` = ID,
    `REF/ALT` = paste0(REF, "/", ALT),
    EAF = AF,
    `Effect (95% CI)` = EFFECT_CI_TEXT,
    `P value` = PVAL,
    `HWE P` = HWE_P,
    `Variant type` = VARIANT_TYPE,
    Consequence = MOST_SEVERE_CONSEQUENCE,
    `Annotated gene(s)` = clean_text(GENE_ALL),
    `Supporting positions\nwithin ±50 kb` =
      as.integer(N_SUPPORT_50KB),
    `Phenotype-specific\nnovelty status` =
      NOVELTY_STATUS_PUBLICATION,
    `Max r² with same-trait\nCatalog variant` =
      STRICT_MAX_R2,
    `Same-trait LD\ncoverage/status` =
      LD_COVERAGE_PUBLICATION,
    `Relevant prior GWAS trait(s)` =
      RELEVANT_PRIOR_TRAITS,
    `PMID(s)` = RELEVANT_PRIOR_PMIDS,
    `Other primary phenotype(s)\nsharing exact lead` =
      OTHER_PRIMARY_PHENOTYPES,
    `Publication priority` =
      PUBLICATION_PRIORITY_DISPLAY,
    `Quality/review flag` =
      QUALITY_REVIEW_FLAG
  )
]

# 10. Table S5: cross-trait physical regions

shared_input <- copy(primary_gws)

setorder(
  shared_input,
  CHR_ORDER,
  POS
)

shared_input[
  ,
  LOCUS_LOCAL := cumsum(
    c(
      TRUE,
      diff(POS) > SHARED_LOCUS_GAP_KB * 1000
    )
  ),
  by = CHROM
]

shared_loci <- shared_input[
  ,
  {
    representative_index <- which.min(PVAL)

    id_trait_counts <- vapply(
      split(PHENOTYPE_CODE, ID),
      uniqueN,
      integer(1)
    )

    .(
      Start = min(POS, na.rm = TRUE),
      End = max(POS, na.rm = TRUE),
      `Representative lead` = ID[
        representative_index
      ],
      `Annotated gene(s)` = paste(
        sort(
          unique(
            split_gene_symbols(GENE_ALL)
          )
        ),
        collapse = "; "
      ),
      `No. phenotypes` = uniqueN(
        PHENOTYPE_CODE
      ),
      `Associated phenotype(s)` =
        collapse_phenotypes_in_order(
          PHENOTYPE_CODE,
          PHENOTYPE
        ),
      `Category/domain(s)` =
        collapse_category_string(Category),
      `No. lead associations` = .N,
      `Minimum P` = min(PVAL, na.rm = TRUE),
      `Exact lead shared\nacross traits` =
        ifelse(
          any(id_trait_counts >= 2L),
          "Yes",
          "No"
        ),
      `LD-refined exact-trait\ncandidate associations` =
        sum(
          FINAL_EXACT_TRAIT_NOVEL_CANDIDATE %in% TRUE
        ),
      `HWE review flags` =
        sum(HWE_REVIEW_FLAG %in% TRUE)
    )
  },
  by = .(
    Chr = CHROM,
    CHR_ORDER,
    LOCUS_LOCAL
  )
]

shared_loci <- shared_loci[
  `No. phenotypes` >= 2L
]

setorder(
  shared_loci,
  CHR_ORDER,
  Start
)

shared_loci[
  ,
  `Locus ID` := sprintf(
    "L%03d",
    seq_len(.N)
  )
]

shared_loci[
  ,
  `Width (kb)` := round(
    (End - Start) / 1000,
    1
  )
]

# Display shared regions by the degree of sharing, then by genomic position.
setorder(
  shared_loci,
  -`No. phenotypes`,
  -`No. lead associations`,
  CHR_ORDER,
  Start
)

table_s5 <- shared_loci[
  ,
  .(
    `Locus ID`,
    Chr,
    Start = as.integer(Start),
    End = as.integer(End),
    `Width (kb)`,
    `Representative lead`,
    `Annotated gene(s)`,
    `No. phenotypes`,
    `Associated phenotype(s)`,
    `Category/domain(s)`,
    `No. lead associations`,
    `Minimum P`,
    `Exact lead shared\nacross traits`,
    `LD-refined exact-trait\ncandidate associations`,
    `HWE review flags`
  )
]

if (nrow(table_s5) != EXPECTED_SHARED_LOCI) {
  warning(
    "Shared-locus row count is ",
    nrow(table_s5),
    "; the archived reference count is ",
    EXPECTED_SHARED_LOCI,
    "."
  )
}

# 11. Table S6: genes associated with multiple primary phenotypes

gene_input <- primary_gws[
  ,
  {
    genes <- split_gene_symbols(GENE_ALL)

    if (!length(genes)) {
      NULL
    } else {
      .(
        Gene = genes
      )
    }
  },
  by = .(
    LEAD_KEY = paste(
      PHENOTYPE_CODE,
      ID,
      sep = "||"
    ),
    PHENOTYPE_CODE,
    PHENOTYPE,
    Category,
    PVAL,
    FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
    HWE_REVIEW_FLAG
  )
]

gene_input <- unique(
  gene_input,
  by = c("LEAD_KEY", "Gene")
)

shared_genes <- gene_input[
  ,
  .(
    `No. phenotypes` =
      uniqueN(PHENOTYPE_CODE),
    `Associated phenotype(s)` =
      collapse_phenotypes_in_order(
        PHENOTYPE_CODE,
        PHENOTYPE
      ),
    `No. domains` =
      uniqueN(Category),
    `Category/domain(s)` =
      collapse_category_string(Category),
    `No. lead associations` =
      uniqueN(LEAD_KEY),
    `Minimum P` =
      min(PVAL, na.rm = TRUE),
    `LD-refined exact-trait\ncandidate associations` =
      sum(
        FINAL_EXACT_TRAIT_NOVEL_CANDIDATE %in% TRUE
      ),
    `HWE review flags` =
      sum(HWE_REVIEW_FLAG %in% TRUE)
  ),
  by = Gene
]

shared_genes <- shared_genes[
  `No. phenotypes` >= 3L |
    (
      `No. phenotypes` >= 2L &
        `No. domains` >= 2L
    )
]

setorder(
  shared_genes,
  -`No. phenotypes`,
  -`No. domains`,
  `Minimum P`,
  Gene
)

table_s6 <- shared_genes[
  ,
  .(
    Gene,
    `No. phenotypes`,
    `Associated phenotype(s)`,
    `No. domains`,
    `Category/domain(s)`,
    `No. lead associations`,
    `Minimum P`,
    `LD-refined exact-trait\ncandidate associations`,
    `HWE review flags`
  )
]

if (nrow(table_s6) != EXPECTED_SHARED_GENES) {
  warning(
    "Shared-gene row count is ",
    nrow(table_s6),
    "; the archived reference count is ",
    EXPECTED_SHARED_GENES,
    "."
  )
}

# 12. Workbook styling helpers

title_style <- createStyle(
  fontName = "Arial",
  fontSize = 12,
  fontColour = "#FFFFFF",
  fgFill = "#1F4E78",
  textDecoration = "bold",
  halign = "left",
  valign = "center"
)

note_style <- createStyle(
  fontName = "Arial",
  fontSize = 9,
  fontColour = "#1F2937",
  fgFill = "#D9EAF7",
  textDecoration = "italic",
  wrapText = TRUE,
  halign = "left",
  valign = "center"
)

header_style <- createStyle(
  fontName = "Arial",
  fontSize = 9,
  fontColour = "#FFFFFF",
  fgFill = "#5B9BD5",
  textDecoration = "bold",
  wrapText = TRUE,
  halign = "center",
  valign = "center",
  border = "TopBottomLeftRight",
  borderColour = "#D9E2F3",
  borderStyle = "thin"
)

body_style <- createStyle(
  fontName = "Arial",
  fontSize = 9,
  wrapText = TRUE,
  valign = "top"
)

integer_style <- createStyle(
  numFmt = "0",
  halign = "center"
)

decimal_style <- createStyle(
  numFmt = "0.000"
)

r2_style <- createStyle(
  numFmt = "0.000"
)

scientific_style <- createStyle(
  numFmt = "0.00E+00"
)

width_style <- createStyle(
  numFmt = "0.0"
)

add_publication_sheet <- function(
  workbook,
  sheet_name,
  title,
  note,
  data,
  widths,
  freeze_column = 2L
) {
  addWorksheet(
    workbook,
    sheet_name,
    gridLines = FALSE
  )

  number_of_columns <- ncol(data)
  last_column <- openxlsx::int2col(
    number_of_columns
  )

  mergeCells(
    workbook,
    sheet_name,
    cols = seq_len(number_of_columns),
    rows = 1
  )

  mergeCells(
    workbook,
    sheet_name,
    cols = seq_len(number_of_columns),
    rows = 2
  )

  writeData(
    workbook,
    sheet_name,
    title,
    startRow = 1,
    startCol = 1
  )

  writeData(
    workbook,
    sheet_name,
    note,
    startRow = 2,
    startCol = 1
  )

  addStyle(
    workbook,
    sheet_name,
    title_style,
    rows = 1,
    cols = seq_len(number_of_columns),
    gridExpand = TRUE,
    stack = TRUE
  )

  addStyle(
    workbook,
    sheet_name,
    note_style,
    rows = 2,
    cols = seq_len(number_of_columns),
    gridExpand = TRUE,
    stack = TRUE
  )

  writeDataTable(
    workbook,
    sheet_name,
    data,
    startRow = 4,
    startCol = 1,
    tableStyle = "TableStyleMedium2",
    withFilter = TRUE,
    bandedRows = TRUE
  )

  addStyle(
    workbook,
    sheet_name,
    header_style,
    rows = 4,
    cols = seq_len(number_of_columns),
    gridExpand = TRUE,
    stack = TRUE
  )

  if (nrow(data)) {
    addStyle(
      workbook,
      sheet_name,
      body_style,
      rows = 5:(4 + nrow(data)),
      cols = seq_len(number_of_columns),
      gridExpand = TRUE,
      stack = TRUE
    )
  }

  setRowHeights(
    workbook,
    sheet_name,
    rows = 1,
    heights = 24
  )

  setRowHeights(
    workbook,
    sheet_name,
    rows = 2,
    heights = 42
  )

  setRowHeights(
    workbook,
    sheet_name,
    rows = 4,
    heights = 42
  )

  setColWidths(
    workbook,
    sheet_name,
    cols = seq_len(number_of_columns),
    widths = widths
  )

  freezePane(
    workbook,
    sheet_name,
    firstActiveRow = 5,
    firstActiveCol = freeze_column + 1L
  )

  invisible(last_column)
}

apply_number_style <- function(
  workbook,
  sheet_name,
  data,
  column_name,
  style
) {
  column_index <- match(
    column_name,
    names(data)
  )

  if (
    is.na(column_index) ||
      !nrow(data)
  ) {
    return(invisible(NULL))
  }

  addStyle(
    workbook,
    sheet_name,
    style,
    rows = 5:(4 + nrow(data)),
    cols = column_index,
    gridExpand = TRUE,
    stack = TRUE
  )

  invisible(NULL)
}

# 13. Create the four-table publication workbook

workbook <- createWorkbook(
  creator = "CHARLS GWAS publication-table archive script"
)

excluded_note <- paste(
  PRIMARY_EXCLUDED_CODES,
  collapse = ", "
)

title_s3 <- paste(
  "Supplementary Table S3.",
  "Summary of genome-wide association results across",
  "nonredundant primary phenotypes"
)

note_s3 <- paste0(
  "The primary set contains ",
  nrow(table_s3),
  " nonredundant phenotypes. Quantitative biomarkers were retained ",
  "in continuous form; dichotomized versions and alternative definitions ",
  "were treated as secondary and excluded. Excluded codes: ",
  excluded_note,
  ". Isolated variants without another P≤1×10⁻⁶ position within ±50 kb ",
  "were excluded before clumping."
)

add_publication_sheet(
  workbook,
  "Table_S3_TraitSummary",
  title_s3,
  note_s3,
  table_s3,
  widths = c(
    20, 29, 19, 18,
    14, 14, 15, 15,
    15, 16, 15, 15,
    15, 25, 30, 13
  ),
  freeze_column = 2L
)

for (column_name in names(table_s3)[5:13]) {
  apply_number_style(
    workbook,
    "Table_S3_TraitSummary",
    table_s3,
    column_name,
    integer_style
  )
}

apply_number_style(
  workbook,
  "Table_S3_TraitSummary",
  table_s3,
  "Minimum P",
  scientific_style
)

title_s4 <- paste(
  "Supplementary Table S4.",
  "Genome-wide significant lead associations with phenotype-specific",
  "GWAS Catalog and LD annotation"
)

note_s4 <- paste0(
  "Only nonisolated, clumped genome-wide significant lead associations ",
  "from the ",
  nrow(table_s3),
  " primary phenotypes are shown. Step 3 LD fields are integrated for ",
  "Step 2 exact-trait candidate extensions. Candidate extensions indicate ",
  "associations not previously reported for the exact target phenotype; ",
  "they may occur at loci previously implicated in related or other traits."
)

add_publication_sheet(
  workbook,
  "Table_S4_LeadSignals",
  title_s4,
  note_s4,
  table_s4,
  widths = c(
    20, 27, 7, 13, 28, 17,
    10, 28, 13, 13, 16, 22,
    36, 15, 31, 16, 31, 39,
    17, 31, 19, 39
  ),
  freeze_column = 2L
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "Position",
  integer_style
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "EAF",
  decimal_style
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "P value",
  scientific_style
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "HWE P",
  scientific_style
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "Supporting positions\nwithin ±50 kb",
  integer_style
)

apply_number_style(
  workbook,
  "Table_S4_LeadSignals",
  table_s4,
  "Max r² with same-trait\nCatalog variant",
  r2_style
)

priority_column <- match(
  "Publication priority",
  names(table_s4)
)

if (!is.na(priority_column) && nrow(table_s4)) {
  priority_letter <- openxlsx::int2col(
    priority_column
  )

  conditionalFormatting(
    workbook,
    "Table_S4_LeadSignals",
    cols = priority_column,
    rows = 5:(4 + nrow(table_s4)),
    rule = paste0(
      "$",
      priority_letter,
      "5=\"High\""
    ),
    style = createStyle(
      fgFill = "#D9EAD3",
      fontColour = "#274E13",
      textDecoration = "bold"
    ),
    type = "expression"
  )

  conditionalFormatting(
    workbook,
    "Table_S4_LeadSignals",
    cols = priority_column,
    rows = 5:(4 + nrow(table_s4)),
    rule = paste0(
      "ISNUMBER(SEARCH(\"review\",$",
      priority_letter,
      "5))"
    ),
    style = createStyle(
      fgFill = "#FFF2CC",
      fontColour = "#7F6000",
      textDecoration = "bold"
    ),
    type = "expression"
  )
}

title_s5 <- paste(
  "Supplementary Table S5.",
  "Cross-trait genomic regions shared by two or more primary phenotypes"
)

note_s5 <- paste0(
  "Genome-wide significant lead associations were merged across phenotypes ",
  "by single-linkage physical distance of ≤",
  SHARED_LOCUS_GAP_KB,
  " kb on the same chromosome. These are descriptive cross-trait regions ",
  "rather than LD-defined causal loci."
)

add_publication_sheet(
  workbook,
  "Table_S5_SharedLoci",
  title_s5,
  note_s5,
  table_s5,
  widths = c(
    10, 7, 13, 13, 11,
    28, 42, 13, 43, 33,
    14, 13, 14, 16, 12
  ),
  freeze_column = 1L
)

for (column_name in c(
  "Start",
  "End",
  "No. phenotypes",
  "No. lead associations",
  "LD-refined exact-trait\ncandidate associations",
  "HWE review flags"
)) {
  apply_number_style(
    workbook,
    "Table_S5_SharedLoci",
    table_s5,
    column_name,
    integer_style
  )
}

apply_number_style(
  workbook,
  "Table_S5_SharedLoci",
  table_s5,
  "Width (kb)",
  width_style
)

apply_number_style(
  workbook,
  "Table_S5_SharedLoci",
  table_s5,
  "Minimum P",
  scientific_style
)

title_s6 <- paste(
  "Supplementary Table S6.",
  "Genes associated with multiple nonredundant primary phenotypes"
)

note_s6 <- paste0(
  "Genes were derived from variant annotations of nonisolated, clumped ",
  "genome-wide significant lead associations. The table retains genes ",
  "linked to at least three phenotypes, or to two phenotypes from different ",
  "domains. Gene mapping is positional and does not by itself establish ",
  "causality."
)

add_publication_sheet(
  workbook,
  "Table_S6_SharedGenes",
  title_s6,
  note_s6,
  table_s6,
  widths = c(
    25, 13, 47, 12, 33,
    15, 13, 17, 12
  ),
  freeze_column = 1L
)

for (column_name in c(
  "No. phenotypes",
  "No. domains",
  "No. lead associations",
  "LD-refined exact-trait\ncandidate associations",
  "HWE review flags"
)) {
  apply_number_style(
    workbook,
    "Table_S6_SharedGenes",
    table_s6,
    column_name,
    integer_style
  )
}

apply_number_style(
  workbook,
  "Table_S6_SharedGenes",
  table_s6,
  "Minimum P",
  scientific_style
)

# 14. Save workbook and reproducibility manifest

saveWorkbook(
  workbook,
  OUTPUT_FILE,
  overwrite = TRUE
)

manifest <- data.table(
  item = c(
    "Output workbook",
    "Primary phenotypes",
    "Primary nonisolated GWS lead associations",
    "Cross-trait shared physical regions",
    "Shared-gene rows",
    "Step 2 directory",
    "Step 3 directory",
    "Primary excluded codes",
    "GWS threshold",
    "Shared-locus physical gap (kb)"
  ),
  value = c(
    normalizePath(
      OUTPUT_FILE,
      winslash = "/",
      mustWork = FALSE
    ),
    nrow(table_s3),
    nrow(table_s4),
    nrow(table_s5),
    nrow(table_s6),
    STEP2_DIR,
    STEP3_DIR,
    paste(PRIMARY_EXCLUDED_CODES, collapse = ";"),
    P_GWS,
    SHARED_LOCUS_GAP_KB
  )
)

fwrite(
  manifest,
  "CHARLS_GWAS_publication_tables_manifest.tsv",
  sep = "\t",
  quote = FALSE
)

message("\nCompleted.")
message("Workbook: ", normalizePath(OUTPUT_FILE))
message("Table S3 rows: ", nrow(table_s3))
message("Table S4 rows: ", nrow(table_s4))
message("Table S5 rows: ", nrow(table_s5))
message("Table S6 rows: ", nrow(table_s6))
message(
  "Manifest: ",
  normalizePath(
    "CHARLS_GWAS_publication_tables_manifest.tsv"
  )
)
