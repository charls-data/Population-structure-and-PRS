# Refine trait specific loci by LD

# Step 3. LD refinement of phenotype-specific novel GWAS associations
# Input:
#   gwas_catalog_trait_specific_novelty_results/
# 03_candidate_trait_novel_supported_leads.tsv
# 08_trait_map_used.tsv
# Purpose:
#   A Step 2 candidate is novel for the exact target phenotype because no
#   strict same-phenotype Catalog association was found within +/-500 kb.
#   Step 3 asks whether the candidate lead is nevertheless in LD with a
#   previously reported same-phenotype Catalog variant in a wider window.
# Main classification:
#   1. Known_same_trait_LD_r2_ge_0.6
#   2. Possible_same_trait_LD_r2_0.2_to_0.6
#   3. Candidate_novel_exact_trait_but_known_related_trait_LD
#   4. Candidate_novel_exact_trait_at_known_other_trait_locus
#   5. Candidate_novel_exact_trait_Catalog_unreported
#   6. Unresolved_* when required variants are absent from the PLINK dataset
# Notes:
# The script matches GWAS Catalog variants to the study genotype dataset
# by GRCh38 CHR+POS, so rsIDs are not required in the study data.
# It uses unphased r^2, consistent with PLINK2 --glm genotype columns.
# It analyzes Step 2's regionally supported candidate leads only.
# Gene novelty is not redefined here; locus novelty is the primary result.

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Install data.table first: install.packages('data.table')")
  }
  library(data.table)
})

# CONFIG
STEP2_DIR <- "gwas_catalog_trait_specific_novelty_results"

LEAD_FILE <- file.path(
  STEP2_DIR,
  "03_candidate_trait_novel_supported_leads.tsv"
)

TRAIT_MAP_FILE <- file.path(
  STEP2_DIR,
  "08_trait_map_used.tsv"
)

CATALOG_FILE <- "gwas-catalog-download-associations-alt-full.tsv"

OUTDIR <- file.path(
  STEP2_DIR,
  "step3_trait_specific_LD_refinement"
)

PLINK2 <- "plink2"
PLINK_PREFIX <- "common_qc"

# LD search window.
LD_WINDOW_KB <- 2000L

# A wider window can be used for candidate leads in the extended MHC.
MHC_CHR <- "6"
MHC_START <- 25000000L
MHC_END <- 34000000L
MHC_LD_WINDOW_KB <- 5000L

# LD interpretation thresholds.
R2_KNOWN <- 0.60
R2_POSSIBLE <- 0.20

# When same-trait Catalog positions exist in the search window but few can be
# mapped to the QC'ed PLINK dataset, novelty remains unresolved.
MIN_CATALOG_POSITION_COVERAGE <- 0.20
MIN_POSITIONS_FOR_COVERAGE_RULE <- 5L

# Analyze both suggestive and genome-wide significant candidate leads.
P_SUGGESTIVE <- 1e-6
P_GWS <- 5e-8

THREADS <- 8
MEMORY_MB <- 16000

required_files <- c(
  LEAD_FILE,
  TRAIT_MAP_FILE,
  CATALOG_FILE
)

for (file_path in required_files) {
  if (!file.exists(file_path)) {
    stop("Missing required file: ", file_path)
  }
}

if (!nzchar(Sys.which(PLINK2))) {
  stop(
    "PLINK2 executable was not found in PATH: ",
    PLINK2
  )
}

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(OUTDIR, "plink"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(OUTDIR, "logs"),
  recursive = TRUE,
  showWarnings = FALSE
)

# Utility functions

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[[:cntrl:]]+", " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

norm_chr <- function(x) {
  x <- sub("^chr", "", clean(x), ignore.case = TRUE)
  x[x == "23"] <- "X"
  x[x == "24"] <- "Y"
  x[x %in% c("M", "25")] <- "MT"
  toupper(x)
}

norm_code <- function(x) {
  x <- clean(x)
  x <- sub("^\ufeff", "", x)
  tolower(gsub("[[:space:]]+", "", x))
}

regex_hit <- function(x, pattern) {
  pattern <- clean(pattern)[1]

  if (!nzchar(pattern) || pattern %in% c("(?!)", "$a", "^$")) {
    return(rep(FALSE, length(x)))
  }

  grepl(
    pattern,
    x,
    ignore.case = TRUE,
    perl = TRUE
  )
}

collapse_unique <- function(x, max_n = 100L) {
  x <- sort(unique(clean(x)))
  x <- x[nzchar(x)]

  if (!length(x)) return(NA_character_)

  if (length(x) > max_n) {
    x <- c(
      x[seq_len(max_n)],
      paste0("... [", length(x) - max_n, " more]")
    )
  }

  paste(x, collapse = " | ")
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (!length(x)) {
    NA_real_
  } else {
    max(x)
  }
}

safe_min <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (!length(x)) {
    NA_real_
  } else {
    min(x)
  }
}

sanitize_name <- function(x) {
  gsub(
    "[^A-Za-z0-9_.-]",
    "_",
    x
  )
}

plink_input_args <- function(prefix) {
  if (all(file.exists(paste0(
    prefix,
    c(".pgen", ".pvar", ".psam")
  )))) {
    return(c("--pfile", prefix))
  }

  if (all(file.exists(paste0(
    prefix,
    c(".bed", ".bim", ".fam")
  )))) {
    return(c("--bfile", prefix))
  }

  stop(
    "Cannot find a complete PLINK dataset for prefix: ",
    prefix,
    "\nExpected either .pgen/.pvar/.psam or .bed/.bim/.fam."
  )
}

read_variant_map <- function(prefix) {
  pvar_file <- paste0(prefix, ".pvar")
  bim_file <- paste0(prefix, ".bim")

  if (file.exists(pvar_file)) {
    variant_map <- fread(
      pvar_file,
      skip = "#CHROM",
      sep = "\t",
      header = TRUE,
      quote = "",
      colClasses = "character",
      showProgress = TRUE
    )

    setnames(
      variant_map,
      sub("^#", "", names(variant_map))
    )

    required <- c(
      "CHROM",
      "POS",
      "ID",
      "REF",
      "ALT"
    )

    missing <- setdiff(required, names(variant_map))

    if (length(missing)) {
      stop(
        "PVAR lacks required columns: ",
        paste(missing, collapse = ", ")
      )
    }

    variant_map <- variant_map[
      ,
      .(
        CHR = CHROM,
        POS,
        ID,
        REF,
        ALT
      )
    ]

  } else if (file.exists(bim_file)) {
    variant_map <- fread(
      bim_file,
      sep = "\t",
      header = FALSE,
      quote = "",
      colClasses = "character",
      showProgress = TRUE
    )

    if (ncol(variant_map) < 6L) {
      stop("Unexpected BIM format: ", bim_file)
    }

    setnames(
      variant_map,
      names(variant_map)[1:6],
      c(
        "CHR",
        "ID",
        "CM",
        "POS",
        "ALT",
        "REF"
      )
    )

    variant_map <- variant_map[
      ,
      .(
        CHR,
        POS,
        ID,
        REF,
        ALT
      )
    ]

  } else {
    stop(
      "No .pvar or .bim file found for prefix: ",
      prefix
    )
  }

  for (column_name in c(
    "CHR",
    "ID",
    "REF",
    "ALT"
  )) {
    set(
      variant_map,
      j = column_name,
      value = clean(variant_map[[column_name]])
    )
  }

  variant_map[, CHR := norm_chr(CHR)]
  variant_map[, POS := suppressWarnings(as.integer(POS))]

  variant_map <- variant_map[
    nzchar(CHR) &
      !is.na(POS) &
      nzchar(ID)
  ]

  duplicate_ids <- variant_map[
    ,
    .N,
    by = ID
  ][N > 1L]

  if (nrow(duplicate_ids)) {
    stop(
      "PLINK variant IDs are not unique. Examples: ",
      paste(
        head(duplicate_ids$ID, 10),
        collapse = ", "
      )
    )
  }

  variant_map[
    ,
    ALLELE_SET := paste(
      pmin(toupper(REF), toupper(ALT)),
      pmax(toupper(REF), toupper(ALT)),
      sep = "/"
    )
  ]

  setkey(variant_map, CHR, POS)

  variant_map
}

match_leads_to_plink <- function(leads, variant_map) {
  leads <- copy(leads)

  leads[
    ,
    `:=`(
      LEAD_PLINK_ID = NA_character_,
      LEAD_PLINK_MATCH = NA_character_
    )
  ]

  plink_ids <- variant_map$ID

  for (i in seq_len(nrow(leads))) {
    lead_id <- clean(leads$ID[i])

    if (nzchar(lead_id) && lead_id %chin% plink_ids) {
      leads$LEAD_PLINK_ID[i] <- lead_id
      leads$LEAD_PLINK_MATCH[i] <- "Direct_ID"
      next
    }

    chromosome <- norm_chr(leads$CHROM[i])
    position <- suppressWarnings(
      as.integer(leads$POS[i])
    )

    candidates <- variant_map[
      .(chromosome, position),
      nomatch = 0L
    ]

    if (!nrow(candidates)) {
      leads$LEAD_PLINK_MATCH[i] <- "Not_found_at_position"
      next
    }

    lead_allele_set <- paste(
      min(
        toupper(clean(leads$REF[i])),
        toupper(clean(leads$ALT[i]))
      ),
      max(
        toupper(clean(leads$REF[i])),
        toupper(clean(leads$ALT[i]))
      ),
      sep = "/"
    )

    exact_allele <- candidates[
      ALLELE_SET == lead_allele_set
    ]

    if (nrow(exact_allele) == 1L) {
      leads$LEAD_PLINK_ID[i] <- exact_allele$ID[1]
      leads$LEAD_PLINK_MATCH[i] <- "CHR_POS_alleles"

    } else if (nrow(exact_allele) > 1L) {
      leads$LEAD_PLINK_MATCH[i] <- "Ambiguous_multiple_allele_matches"

    } else if (nrow(candidates) == 1L) {
      leads$LEAD_PLINK_ID[i] <- candidates$ID[1]
      leads$LEAD_PLINK_MATCH[i] <- "CHR_POS_only"

    } else {
      leads$LEAD_PLINK_MATCH[i] <- "Ambiguous_multiple_position_matches"
    }
  }

  leads
}

aggregate_catalog_positions <- function(catalog_subset) {
  if (!nrow(catalog_subset)) {
    return(data.table(
      CHR = character(),
      POS = integer(),
      CATALOG_TRAITS = character(),
      CATALOG_MAPPED_TRAITS = character(),
      CATALOG_PMIDS = character(),
      CATALOG_STUDIES = character(),
      CATALOG_VARIANTS = character(),
      CATALOG_GENES = character(),
      CATALOG_MIN_P = numeric()
    ))
  }

  catalog_subset[
    ,
    .(
      CATALOG_TRAITS = collapse_unique(DISEASE_TRAIT),
      CATALOG_MAPPED_TRAITS = collapse_unique(MAPPED_TRAIT),
      CATALOG_PMIDS = collapse_unique(PUBMEDID),
      CATALOG_STUDIES = collapse_unique(STUDY_ACCESSION),
      CATALOG_VARIANTS = collapse_unique(c(
        SNPS,
        CURRENT_RSID
      )),
      CATALOG_GENES = collapse_unique(c(
        REPORTED_GENES,
        MAPPED_GENE
      )),
      CATALOG_MIN_P = safe_min(CATALOG_P)
    ),
    by = .(
      CHR,
      POS
    )
  ]
}

lead_window_kb <- function(chr, pos) {
  if (
    norm_chr(chr) == MHC_CHR &&
      !is.na(pos) &&
      pos >= MHC_START &&
      pos <= MHC_END
  ) {
    MHC_LD_WINDOW_KB
  } else {
    LD_WINDOW_KB
  }
}

build_catalog_pair_candidates <- function(
  lead_subset,
  catalog_positions,
  variant_map,
  scope
) {
  pair_list <- vector(
    "list",
    nrow(lead_subset)
  )

  diagnostic_list <- vector(
    "list",
    nrow(lead_subset)
  )

  for (i in seq_len(nrow(lead_subset))) {
    lead_row_id <- lead_subset$LEAD_ROW_ID[i]
    chromosome <- norm_chr(lead_subset$CHROM[i])
    position <- suppressWarnings(
      as.integer(lead_subset$POS[i])
    )
    window_kb <- lead_window_kb(
      chromosome,
      position
    )
    window_bp <- as.numeric(window_kb) * 1000

    hits <- catalog_positions[
      CHR == chromosome &
        POS >= position - window_bp &
        POS <= position + window_bp
    ]

    total_positions <- uniqueN(
      hits,
      by = c("CHR", "POS")
    )

    if (nrow(hits)) {
      mapped <- merge(
        hits,
        variant_map[
          ,
          .(
            CHR,
            POS,
            CATALOG_PLINK_ID = ID,
            CATALOG_PLINK_REF = REF,
            CATALOG_PLINK_ALT = ALT
          )
        ],
        by = c("CHR", "POS"),
        all = FALSE,
        allow.cartesian = TRUE
      )

      if (nrow(mapped)) {
        mapped[
          ,
          `:=`(
            LEAD_ROW_ID = lead_row_id,
            PHENOTYPE_CODE = lead_subset$PHENOTYPE_CODE[i],
            LEAD_PLINK_ID = lead_subset$LEAD_PLINK_ID[i],
            LEAD_CHR = chromosome,
            LEAD_POS = position,
            CATALOG_SCOPE = scope,
            DISTANCE_BP = abs(POS - position),
            WINDOW_KB_USED = window_kb
          )
        ]

        mapped <- mapped[
          is.na(LEAD_PLINK_ID) |
            CATALOG_PLINK_ID != LEAD_PLINK_ID
        ]

        pair_list[[i]] <- mapped
      }

    } else {
      mapped <- data.table()
    }

    matched_positions <- if (
      exists("mapped") &&
        nrow(mapped)
    ) {
      uniqueN(
        mapped,
        by = c("CHR", "POS")
      )
    } else {
      0L
    }

    diagnostic_list[[i]] <- data.table(
      LEAD_ROW_ID = lead_row_id,
      CATALOG_SCOPE = scope,
      WINDOW_KB_USED = window_kb,
      N_CATALOG_POSITIONS_IN_WINDOW = total_positions,
      N_CATALOG_POSITIONS_IN_PLINK = matched_positions,
      CATALOG_POSITION_COVERAGE = if (
        total_positions > 0L
      ) {
        matched_positions / total_positions
      } else {
        NA_real_
      }
    )
  }

  pairs <- rbindlist(
    pair_list,
    fill = TRUE
  )

  diagnostics <- rbindlist(
    diagnostic_list,
    fill = TRUE
  )

  list(
    pairs = pairs,
    diagnostics = diagnostics
  )
}

read_vcor <- function(output_prefix) {
  plain_file <- paste0(
    output_prefix,
    ".vcor"
  )

  compressed_file <- paste0(
    plain_file,
    ".zst"
  )

  if (file.exists(plain_file)) {
    ld <- fread(
      plain_file,
      sep = "\t",
      quote = "",
      showProgress = TRUE
    )

  } else if (
    file.exists(compressed_file) &&
      nzchar(Sys.which("zstdcat"))
  ) {
    ld <- fread(
      cmd = paste(
        "zstdcat",
        shQuote(compressed_file)
      ),
      sep = "\t",
      quote = "",
      showProgress = TRUE
    )

  } else {
    return(data.table())
  }

  setnames(
    ld,
    sub("^#", "", names(ld))
  )

  required_columns <- c(
    "ID_A",
    "ID_B"
  )

  if (length(setdiff(
    required_columns,
    names(ld)
  ))) {
    stop(
      "Unexpected PLINK .vcor columns in ",
      output_prefix
    )
  }

  r2_columns <- grep(
    "R2$",
    names(ld),
    value = TRUE
  )

  if (!length(r2_columns)) {
    stop(
      "Cannot find an r^2 column in ",
      output_prefix,
      ".vcor"
    )
  }

  r2_column <- r2_columns[1]

  ld[
    ,
    R2 := suppressWarnings(
      as.numeric(get(r2_column))
    )
  ]

  ld[
    ,
    .(
      ID_A = clean(ID_A),
      ID_B = clean(ID_B),
      R2
    )
  ]
}

run_plink_ld <- function(
  phenotype_code,
  phenotype_leads,
  candidate_pairs
) {
  valid_leads <- unique(
    phenotype_leads[
      !is.na(LEAD_PLINK_ID) &
        nzchar(LEAD_PLINK_ID),
      LEAD_PLINK_ID
    ]
  )

  if (
    !nrow(candidate_pairs) ||
      !("CATALOG_PLINK_ID" %in% names(candidate_pairs))
  ) {
    return(data.table())
  }

  valid_catalog_ids <- unique(
    candidate_pairs[
      !is.na(CATALOG_PLINK_ID) &
        nzchar(CATALOG_PLINK_ID),
      CATALOG_PLINK_ID
    ]
  )

  if (
    !length(valid_leads) ||
      !length(valid_catalog_ids)
  ) {
    return(data.table())
  }

  safe_code <- sanitize_name(
    phenotype_code
  )

  lead_file <- file.path(
    OUTDIR,
    "plink",
    paste0(
      safe_code,
      ".lead_ids.txt"
    )
  )

  extract_file <- file.path(
    OUTDIR,
    "plink",
    paste0(
      safe_code,
      ".extract_ids.txt"
    )
  )

  output_prefix <- file.path(
    OUTDIR,
    "plink",
    safe_code
  )

  log_file <- file.path(
    OUTDIR,
    "logs",
    paste0(
      safe_code,
      ".ld.log"
    )
  )

  fwrite(
    data.table(ID = valid_leads),
    lead_file,
    col.names = FALSE
  )

  fwrite(
    data.table(
      ID = unique(c(
        valid_leads,
        valid_catalog_ids
      ))
    ),
    extract_file,
    col.names = FALSE
  )

  max_window_kb <- max(
    vapply(
      seq_len(nrow(phenotype_leads)),
      function(i) {
        lead_window_kb(
          phenotype_leads$CHROM[i],
          phenotype_leads$POS[i]
        )
      },
      integer(1)
    )
  )

  arguments <- c(
    plink_input_args(PLINK_PREFIX),
    "--extract",
    extract_file,
    "--r2-unphased",
    "allow-ambiguous-allele",
    "--ld-snp-list",
    lead_file,
    "--ld-window-kb",
    max_window_kb,
    "--ld-window-r2",
    "0",
    "--threads",
    THREADS,
    "--memory",
    MEMORY_MB,
    "--out",
    output_prefix
  )

  status <- tryCatch(
    system2(
      PLINK2,
      arguments,
      stdout = log_file,
      stderr = log_file
    ),
    error = function(e) 1L
  )

  if (is.na(status) || status != 0L) {
    warning(
      "PLINK2 LD calculation failed for ",
      phenotype_code,
      ". See ",
      log_file
    )

    return(data.table())
  }

  ld <- read_vcor(output_prefix)

  if (!nrow(ld)) {
    return(data.table())
  }

  lead_set <- valid_leads

  ld[
    ,
    `:=`(
      LEAD_PLINK_ID = fifelse(
        ID_A %chin% lead_set,
        ID_A,
        fifelse(
          ID_B %chin% lead_set,
          ID_B,
          NA_character_
        )
      ),

      CATALOG_PLINK_ID = fifelse(
        ID_A %chin% lead_set,
        ID_B,
        fifelse(
          ID_B %chin% lead_set,
          ID_A,
          NA_character_
        )
      )
    )
  ]

  ld[
    !is.na(LEAD_PLINK_ID) &
      !is.na(CATALOG_PLINK_ID),
    .(
      PHENOTYPE_CODE = phenotype_code,
      LEAD_PLINK_ID,
      CATALOG_PLINK_ID,
      R2
    )
  ]
}

best_ld_record <- function(pair_table) {
  observed <- pair_table[
    !is.na(R2)
  ]

  if (!nrow(observed)) {
    return(data.table(
      MAX_R2 = NA_real_,
      BEST_CATALOG_PLINK_ID = NA_character_,
      BEST_CATALOG_CHR = NA_character_,
      BEST_CATALOG_POS = NA_integer_,
      BEST_CATALOG_TRAITS = NA_character_,
      BEST_CATALOG_MAPPED_TRAITS = NA_character_,
      BEST_CATALOG_PMIDS = NA_character_,
      BEST_CATALOG_STUDIES = NA_character_,
      BEST_CATALOG_VARIANTS = NA_character_,
      BEST_CATALOG_GENES = NA_character_,
      BEST_DISTANCE_BP = NA_real_,
      N_LD_PAIRS_OBSERVED = 0L
    ))
  }

  setorder(
    observed,
    -R2,
    DISTANCE_BP
  )

  best <- observed[1]

  data.table(
    MAX_R2 = best$R2,
    BEST_CATALOG_PLINK_ID = best$CATALOG_PLINK_ID,
    BEST_CATALOG_CHR = best$CHR,
    BEST_CATALOG_POS = best$POS,
    BEST_CATALOG_TRAITS = best$CATALOG_TRAITS,
    BEST_CATALOG_MAPPED_TRAITS = best$CATALOG_MAPPED_TRAITS,
    BEST_CATALOG_PMIDS = best$CATALOG_PMIDS,
    BEST_CATALOG_STUDIES = best$CATALOG_STUDIES,
    BEST_CATALOG_VARIANTS = best$CATALOG_VARIANTS,
    BEST_CATALOG_GENES = best$CATALOG_GENES,
    BEST_DISTANCE_BP = best$DISTANCE_BP,
    N_LD_PAIRS_OBSERVED = nrow(observed)
  )
}

# Read Step 2 candidate leads

message("Reading Step 2 candidate exact-trait novel leads...")

leads <- fread(
  LEAD_FILE,
  sep = "\t",
  quote = "",
  na.strings = c("", "NA"),
  check.names = FALSE,
  showProgress = TRUE
)

required_lead_columns <- c(
  "PHENOTYPE_CODE",
  "PHENOTYPE",
  "CHROM",
  "POS",
  "ID",
  "REF",
  "ALT",
  "PVAL",
  "SIGNIFICANCE_CLASS",
  "TRAIT_NOVELTY_CLASS",
  "NOVEL_FOR_EXACT_TRAIT_WINDOW",
  "NOVEL_BEYOND_RELATED_TRAITS_WINDOW",
  "CATALOG_UNREPORTED_WINDOW",
  "ANY_WITHIN_WINDOW",
  "HWE_REVIEW_FLAG",
  "VARIANT_TYPE",
  "N_SUPPORT_50KB"
)

missing_lead_columns <- setdiff(
  required_lead_columns,
  names(leads)
)

if (length(missing_lead_columns)) {
  stop(
    "Candidate lead file lacks columns: ",
    paste(
      missing_lead_columns,
      collapse = ", "
    )
  )
}

leads[, CHROM := norm_chr(CHROM)]
leads[, POS := suppressWarnings(as.integer(POS))]
leads[, PVAL := suppressWarnings(as.numeric(PVAL))]

leads <- leads[
  !is.na(PVAL) &
    PVAL <= P_SUGGESTIVE
]

leads[
  ,
  LEAD_ROW_ID := seq_len(.N)
]

if (!nrow(leads)) {
  stop(
    "No candidate exact-trait novel supported leads were found in ",
    LEAD_FILE
  )
}

# Read trait map

trait_map <- fread(
  TRAIT_MAP_FILE,
  sep = "\t",
  quote = "",
  na.strings = c("", "NA"),
  check.names = FALSE
)

required_map_columns <- c(
  "phenotype_code",
  "strict_trait_regex",
  "related_trait_regex",
  "exclude_trait_regex",
  "strict_mapping_available",
  "related_mapping_available",
  "mapping_available"
)

missing_map_columns <- setdiff(
  required_map_columns,
  names(trait_map)
)

if (length(missing_map_columns)) {
  stop(
    "Trait map lacks columns: ",
    paste(
      missing_map_columns,
      collapse = ", "
    )
  )
}

for (column_name in c(
  "phenotype_code",
  "strict_trait_regex",
  "related_trait_regex",
  "exclude_trait_regex"
)) {
  set(
    trait_map,
    j = column_name,
    value = clean(trait_map[[column_name]])
  )
}

trait_map[
  ,
  code_key := norm_code(phenotype_code)
]

leads[
  ,
  code_key := norm_code(PHENOTYPE_CODE)
]

# Read PLINK variant map

message("Reading PLINK variant map...")

variant_map <- read_variant_map(
  PLINK_PREFIX
)

message(
  "PLINK variants in map: ",
  format(
    nrow(variant_map),
    big.mark = ","
  )
)

leads <- match_leads_to_plink(
  leads,
  variant_map
)

message(
  "Lead variants matched to PLINK: ",
  sum(
    !is.na(leads$LEAD_PLINK_ID) &
      nzchar(leads$LEAD_PLINK_ID)
  ),
  "/",
  nrow(leads)
)

# Read GWAS Catalog once

message("Reading GWAS Catalog once...")

catalog_columns <- c(
  "CHR_ID",
  "CHR_POS",
  "SNPS",
  "SNP_ID_CURRENT",
  "DISEASE/TRAIT",
  "MAPPED_TRAIT",
  "MAPPED_TRAIT_URI",
  "REPORTED GENE(S)",
  "MAPPED_GENE",
  "PUBMEDID",
  "STUDY ACCESSION",
  "P-VALUE"
)

catalog_header <- names(fread(
  CATALOG_FILE,
  nrows = 0,
  sep = "\t",
  quote = "",
  check.names = FALSE
))

missing_catalog_columns <- setdiff(
  catalog_columns,
  catalog_header
)

if (length(missing_catalog_columns)) {
  stop(
    "GWAS Catalog lacks columns: ",
    paste(
      missing_catalog_columns,
      collapse = ", "
    )
  )
}

catalog <- fread(
  CATALOG_FILE,
  select = catalog_columns,
  sep = "\t",
  quote = "",
  na.strings = c("", "NA"),
  colClasses = "character",
  check.names = FALSE,
  showProgress = TRUE
)

setnames(
  catalog,
  catalog_columns,
  c(
    "CHR",
    "POS",
    "SNPS",
    "SNP_ID_CURRENT",
    "DISEASE_TRAIT",
    "MAPPED_TRAIT",
    "MAPPED_TRAIT_URI",
    "REPORTED_GENES",
    "MAPPED_GENE",
    "PUBMEDID",
    "STUDY_ACCESSION",
    "CATALOG_P"
  )
)

for (column_name in names(catalog)) {
  set(
    catalog,
    j = column_name,
    value = clean(catalog[[column_name]])
  )
}

catalog[, CHR := norm_chr(CHR)]
catalog[, POS := suppressWarnings(as.integer(POS))]
catalog[, CATALOG_P := suppressWarnings(as.numeric(CATALOG_P))]

catalog <- catalog[
  nzchar(CHR) &
    !is.na(POS)
]

catalog[
  ,
  CURRENT_RSID := ifelse(
    !nzchar(SNP_ID_CURRENT),
    NA_character_,
    ifelse(
      grepl(
        "^rs",
        SNP_ID_CURRENT,
        ignore.case = TRUE
      ),
      SNP_ID_CURRENT,
      paste0(
        "rs",
        SNP_ID_CURRENT
      )
    )
  )
]

catalog[
  ,
  TRAIT_TEXT := tolower(
    paste(
      DISEASE_TRAIT,
      MAPPED_TRAIT,
      sep = " | "
    )
  )
]

message(
  "GWAS Catalog rows retained: ",
  format(
    nrow(catalog),
    big.mark = ","
  )
)

# Phenotype-specific LD calculations

all_candidate_pairs <- list()
all_diagnostics <- list()
all_ld_results <- list()

candidate_phenotypes <- unique(
  leads$PHENOTYPE_CODE
)

for (phenotype_code in candidate_phenotypes) {
  message(
    "\nProcessing phenotype: ",
    phenotype_code
  )

  lead_subset <- leads[
    PHENOTYPE_CODE == phenotype_code
  ]

  map_row <- trait_map[
    code_key == norm_code(phenotype_code)
  ]

  if (!nrow(map_row)) {
    warning(
      "No trait-map row found for ",
      phenotype_code,
      "; phenotype-specific LD refinement is unresolved."
    )

    next
  }

  map_row <- map_row[1]

  strict_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$strict_trait_regex
  )

  related_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$related_trait_regex
  )

  exclude_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$exclude_trait_regex
  )

  strict_hit <- strict_hit & !exclude_hit

  # Keep related-only records separate from strict same-trait records.
  related_only_hit <- (
    related_hit &
      !strict_hit &
      !exclude_hit
  )

  strict_positions <- aggregate_catalog_positions(
    catalog[strict_hit]
  )

  related_positions <- aggregate_catalog_positions(
    catalog[related_only_hit]
  )

  strict_result <- build_catalog_pair_candidates(
    lead_subset,
    strict_positions,
    variant_map,
    "STRICT_SAME_TRAIT"
  )

  related_result <- build_catalog_pair_candidates(
    lead_subset,
    related_positions,
    variant_map,
    "RELATED_TRAIT_ONLY"
  )

  candidate_pairs <- rbindlist(
    list(
      strict_result$pairs,
      related_result$pairs
    ),
    fill = TRUE
  )

  diagnostics <- rbindlist(
    list(
      strict_result$diagnostics,
      related_result$diagnostics
    ),
    fill = TRUE
  )

  if (nrow(candidate_pairs)) {
    candidate_pairs[
      ,
      PHENOTYPE_CODE := phenotype_code
    ]
  }

  all_candidate_pairs[[phenotype_code]] <- candidate_pairs
  all_diagnostics[[phenotype_code]] <- diagnostics

  ld_result <- run_plink_ld(
    phenotype_code,
    lead_subset,
    candidate_pairs
  )

  all_ld_results[[phenotype_code]] <- ld_result

  rm(
    lead_subset,
    strict_positions,
    related_positions,
    strict_result,
    related_result,
    candidate_pairs,
    diagnostics,
    ld_result
  )

  invisible(gc())
}

candidate_pairs_dt <- rbindlist(
  all_candidate_pairs,
  fill = TRUE
)

diagnostics_dt <- rbindlist(
  all_diagnostics,
  fill = TRUE
)

ld_results_dt <- rbindlist(
  all_ld_results,
  fill = TRUE
)

if (!ncol(candidate_pairs_dt)) {
  candidate_pairs_dt <- data.table(
    PHENOTYPE_CODE = character(),
    LEAD_ROW_ID = integer(),
    LEAD_PLINK_ID = character(),
    CATALOG_PLINK_ID = character(),
    CATALOG_SCOPE = character(),
    CHR = character(),
    POS = integer(),
    DISTANCE_BP = numeric(),
    R2 = numeric()
  )
}

if (!ncol(ld_results_dt)) {
  ld_results_dt <- data.table(
    PHENOTYPE_CODE = character(),
    LEAD_PLINK_ID = character(),
    CATALOG_PLINK_ID = character(),
    R2 = numeric()
  )
}

# Attach LD r^2 to candidate Catalog pairs.
if (nrow(candidate_pairs_dt)) {
  candidate_pairs_dt <- merge(
    candidate_pairs_dt,
    ld_results_dt,
    by = c(
      "PHENOTYPE_CODE",
      "LEAD_PLINK_ID",
      "CATALOG_PLINK_ID"
    ),
    all.x = TRUE,
    sort = FALSE
  )
} else if (!("R2" %in% names(candidate_pairs_dt))) {
  candidate_pairs_dt[, R2 := numeric()]
}

# Summarize strict and related LD for each lead

strict_diagnostics <- diagnostics_dt[
  CATALOG_SCOPE == "STRICT_SAME_TRAIT"
]

related_diagnostics <- diagnostics_dt[
  CATALOG_SCOPE == "RELATED_TRAIT_ONLY"
]

setnames(
  strict_diagnostics,
  c(
    "WINDOW_KB_USED",
    "N_CATALOG_POSITIONS_IN_WINDOW",
    "N_CATALOG_POSITIONS_IN_PLINK",
    "CATALOG_POSITION_COVERAGE"
  ),
  c(
    "STRICT_LD_WINDOW_KB",
    "STRICT_CATALOG_POSITIONS_IN_WINDOW",
    "STRICT_CATALOG_POSITIONS_IN_PLINK",
    "STRICT_CATALOG_POSITION_COVERAGE"
  )
)

setnames(
  related_diagnostics,
  c(
    "WINDOW_KB_USED",
    "N_CATALOG_POSITIONS_IN_WINDOW",
    "N_CATALOG_POSITIONS_IN_PLINK",
    "CATALOG_POSITION_COVERAGE"
  ),
  c(
    "RELATED_LD_WINDOW_KB",
    "RELATED_CATALOG_POSITIONS_IN_WINDOW",
    "RELATED_CATALOG_POSITIONS_IN_PLINK",
    "RELATED_CATALOG_POSITION_COVERAGE"
  )
)

strict_pairs <- candidate_pairs_dt[
  CATALOG_SCOPE == "STRICT_SAME_TRAIT"
]

related_pairs <- candidate_pairs_dt[
  CATALOG_SCOPE == "RELATED_TRAIT_ONLY"
]

strict_summary <- if (nrow(strict_pairs)) {
  strict_pairs[
    ,
    best_ld_record(.SD),
    by = LEAD_ROW_ID
  ]
} else {
  data.table(
    LEAD_ROW_ID = integer()
  )
}

related_summary <- if (nrow(related_pairs)) {
  related_pairs[
    ,
    best_ld_record(.SD),
    by = LEAD_ROW_ID
  ]
} else {
  data.table(
    LEAD_ROW_ID = integer()
  )
}

strict_rename <- setdiff(
  names(strict_summary),
  "LEAD_ROW_ID"
)

related_rename <- setdiff(
  names(related_summary),
  "LEAD_ROW_ID"
)

setnames(
  strict_summary,
  strict_rename,
  paste0(
    "STRICT_",
    strict_rename
  )
)

setnames(
  related_summary,
  related_rename,
  paste0(
    "RELATED_",
    related_rename
  )
)

refined <- merge(
  leads,
  strict_diagnostics,
  by = "LEAD_ROW_ID",
  all.x = TRUE,
  sort = FALSE
)

refined <- merge(
  refined,
  related_diagnostics,
  by = "LEAD_ROW_ID",
  all.x = TRUE,
  sort = FALSE
)

refined <- merge(
  refined,
  strict_summary,
  by = "LEAD_ROW_ID",
  all.x = TRUE,
  sort = FALSE
)

refined <- merge(
  refined,
  related_summary,
  by = "LEAD_ROW_ID",
  all.x = TRUE,
  sort = FALSE
)

for (column_name in c(
  "STRICT_CATALOG_POSITIONS_IN_WINDOW",
  "STRICT_CATALOG_POSITIONS_IN_PLINK",
  "STRICT_N_LD_PAIRS_OBSERVED",
  "RELATED_CATALOG_POSITIONS_IN_WINDOW",
  "RELATED_CATALOG_POSITIONS_IN_PLINK",
  "RELATED_N_LD_PAIRS_OBSERVED"
)) {
  if (!(column_name %in% names(refined))) {
    refined[, (column_name) := 0L]
  }

  refined[
    is.na(get(column_name)),
    (column_name) := 0L
  ]
}

for (column_name in c(
  "STRICT_MAX_R2",
  "RELATED_MAX_R2"
)) {
  if (!(column_name %in% names(refined))) {
    refined[, (column_name) := NA_real_]
  }
}

# Final LD-refined classification

refined[
  ,
  STRICT_LD_COVERAGE_STATUS := fcase(
    is.na(LEAD_PLINK_ID) |
      !nzchar(LEAD_PLINK_ID),
    "Unresolved_lead_not_in_PLINK",

    STRICT_CATALOG_POSITIONS_IN_WINDOW == 0L,
    "No_same_trait_Catalog_position_in_LD_window",

    STRICT_CATALOG_POSITIONS_IN_PLINK == 0L,
    "Unresolved_no_same_trait_Catalog_position_in_PLINK",

    STRICT_N_LD_PAIRS_OBSERVED == 0L,
    "Unresolved_no_observed_same_trait_LD_pair",

    STRICT_CATALOG_POSITIONS_IN_WINDOW >=
      MIN_POSITIONS_FOR_COVERAGE_RULE &
      !is.na(STRICT_CATALOG_POSITION_COVERAGE) &
      STRICT_CATALOG_POSITION_COVERAGE <
      MIN_CATALOG_POSITION_COVERAGE,
    "Unresolved_incomplete_same_trait_Catalog_coverage",

    default = "Sufficient_for_LD_interpretation"
  )
]

refined[
  ,
  LD_REFINED_TRAIT_NOVELTY := fcase(
    STRICT_LD_COVERAGE_STATUS ==
      "Unresolved_lead_not_in_PLINK",
    "Unresolved_lead_not_in_PLINK",

    !is.na(STRICT_MAX_R2) &
      STRICT_MAX_R2 >= R2_KNOWN,
    "Known_same_trait_LD_r2_ge_0.6",

    !is.na(STRICT_MAX_R2) &
      STRICT_MAX_R2 >= R2_POSSIBLE,
    "Possible_same_trait_LD_r2_0.2_to_0.6",

    grepl(
      "^Unresolved_",
      STRICT_LD_COVERAGE_STATUS
    ),
    STRICT_LD_COVERAGE_STATUS,

    !is.na(RELATED_MAX_R2) &
      RELATED_MAX_R2 >= R2_KNOWN,
    "Candidate_novel_exact_trait_but_known_related_trait_LD",

    ANY_WITHIN_WINDOW %in% TRUE,
    "Candidate_novel_exact_trait_at_known_other_trait_locus",

    CATALOG_UNREPORTED_WINDOW %in% TRUE,
    "Candidate_novel_exact_trait_Catalog_unreported",

    default =
      "Candidate_novel_exact_trait_no_same_trait_LD_detected"
  )
]

refined[
  ,
  FINAL_EXACT_TRAIT_NOVEL_CANDIDATE := (
    grepl(
      "^Candidate_novel_exact_trait",
      LD_REFINED_TRAIT_NOVELTY
    )
  )
]

refined[
  ,
  PUBLICATION_REVIEW_FLAG := fcase(
    grepl(
      "^Unresolved_",
      LD_REFINED_TRAIT_NOVELTY
    ),
    "LD_coverage_unresolved",

    HWE_REVIEW_FLAG %in% TRUE,
    "HWE_review",

    VARIANT_TYPE != "SNV",
    "INDEL_or_complex_variant_review",

    !is.na(N_SUPPORT_50KB) &
      as.numeric(N_SUPPORT_50KB) <= 1,
    "Limited_regional_support",

    default = "No_major_step3_flag"
  )
]

refined[
  ,
  PUBLICATION_PRIORITY := fcase(
    PVAL < P_GWS &
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE &
      PUBLICATION_REVIEW_FLAG ==
      "No_major_step3_flag",
    "High",

    PVAL < P_GWS &
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
    "Moderate_review_required",

    FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
    "Suggestive_candidate",

    grepl(
      "^Known_same_trait",
      LD_REFINED_TRAIT_NOVELTY
    ),
    "Previously_reported_same_trait",

    default = "Unresolved_or_possible_known"
  )
]

setorder(
  refined,
  PHENOTYPE_CODE,
  PVAL
)

# Pair details

if (nrow(candidate_pairs_dt)) {
  candidate_pairs_dt <- merge(
    candidate_pairs_dt,
    refined[
      ,
      .(
        LEAD_ROW_ID,
        LEAD_ID = ID,
        LEAD_P = PVAL,
        LEAD_GENE = GENE_ALL,
        LEAD_NOVELTY = LD_REFINED_TRAIT_NOVELTY
      )
    ],
    by = "LEAD_ROW_ID",
    all.x = TRUE,
    sort = FALSE
  )

  setorder(
    candidate_pairs_dt,
    PHENOTYPE_CODE,
    LEAD_P,
    CATALOG_SCOPE,
    -R2
  )
}

# Phenotype summary

phenotype_summary <- refined[
  ,
  .(
    n_step2_candidate_leads = .N,

    n_step2_candidate_gws = sum(
      PVAL < P_GWS,
      na.rm = TRUE
    ),

    n_known_same_trait_ld_r2_ge_0_6 = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Known_same_trait_LD_r2_ge_0.6"
    ),

    n_possible_same_trait_ld_r2_0_2_to_0_6 = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Possible_same_trait_LD_r2_0.2_to_0.6"
    ),

    n_final_exact_trait_novel_candidates = sum(
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
      na.rm = TRUE
    ),

    n_final_exact_trait_novel_gws = sum(
      FINAL_EXACT_TRAIT_NOVEL_CANDIDATE &
        PVAL < P_GWS,
      na.rm = TRUE
    ),

    n_novel_but_related_trait_ld = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Candidate_novel_exact_trait_but_known_related_trait_LD"
    ),

    n_novel_at_known_other_trait_locus = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Candidate_novel_exact_trait_at_known_other_trait_locus"
    ),

    n_catalog_unreported = sum(
      LD_REFINED_TRAIT_NOVELTY ==
        "Candidate_novel_exact_trait_Catalog_unreported"
    ),

    n_unresolved_ld_coverage = sum(
      grepl(
        "^Unresolved_",
        LD_REFINED_TRAIT_NOVELTY
      )
    ),

    n_high_publication_priority = sum(
      PUBLICATION_PRIORITY == "High"
    ),

    n_hwe_review = sum(
      HWE_REVIEW_FLAG %in% TRUE
    ),

    min_p = safe_min(PVAL)
  ),
  by = .(
    PHENOTYPE_CODE,
    PHENOTYPE
  )
]

setorder(
  phenotype_summary,
  -n_final_exact_trait_novel_gws,
  min_p
)

unresolved <- refined[
  grepl(
    "^Unresolved_",
    LD_REFINED_TRAIT_NOVELTY
  )
]

publication_candidates <- refined[
  FINAL_EXACT_TRAIT_NOVEL_CANDIDATE %in% TRUE
]

# Write outputs

fwrite(
  refined,
  file.path(
    OUTDIR,
    "01_candidate_leads_LD_refined.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  publication_candidates,
  file.path(
    OUTDIR,
    "02_final_trait_novel_candidates.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  candidate_pairs_dt,
  file.path(
    OUTDIR,
    "03_LD_pair_details.tsv.gz"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  phenotype_summary,
  file.path(
    OUTDIR,
    "04_phenotype_LD_refined_summary.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  unresolved,
  file.path(
    OUTDIR,
    "05_unresolved_LD_coverage.tsv"
  ),
  sep = "\t",
  na = ""
)

parameters <- data.table(
  parameter = c(
    "Script_version",
    "Step2_candidate_file",
    "Trait_map_file",
    "Catalog_file",
    "PLINK_prefix",
    "LD_window_kb",
    "MHC_LD_window_kb",
    "Known_same_trait_r2_threshold",
    "Possible_same_trait_r2_threshold",
    "Minimum_Catalog_position_coverage",
    "Minimum_positions_for_coverage_rule",
    "P_GWS",
    "P_suggestive",
    "LD_statistic",
    "Catalog_variant_matching",
    "PLINK_command"
  ),

  value = c(
    "2.0",
    LEAD_FILE,
    TRAIT_MAP_FILE,
    CATALOG_FILE,
    PLINK_PREFIX,
    LD_WINDOW_KB,
    MHC_LD_WINDOW_KB,
    R2_KNOWN,
    R2_POSSIBLE,
    MIN_CATALOG_POSITION_COVERAGE,
    MIN_POSITIONS_FOR_COVERAGE_RULE,
    P_GWS,
    P_SUGGESTIVE,
    "PLINK2 unphased r^2",
    "GRCh38 chromosome and position",
    "--r2-unphased allow-ambiguous-allele --ld-snp-list"
  )
)

fwrite(
  parameters,
  file.path(
    OUTDIR,
    "00_step3_parameters.tsv"
  ),
  sep = "\t"
)

# Concise Excel workbook
if (requireNamespace("openxlsx", quietly = TRUE)) {
  workbook <- openxlsx::createWorkbook()

  add_table_sheet <- function(
    sheet_name,
    data
  ) {
    openxlsx::addWorksheet(
      workbook,
      sheet_name
    )

    openxlsx::writeDataTable(
      workbook,
      sheet_name,
      data,
      tableStyle = "TableStyleMedium2"
    )

    openxlsx::freezePane(
      workbook,
      sheet_name,
      firstRow = TRUE
    )
  }

  add_table_sheet(
    "Phenotype_summary",
    phenotype_summary
  )

  add_table_sheet(
    "Final_trait_novel",
    publication_candidates
  )

  add_table_sheet(
    "All_LD_refined",
    refined
  )

  add_table_sheet(
    "Unresolved",
    unresolved
  )

  add_table_sheet(
    "Parameters",
    parameters
  )

  openxlsx::saveWorkbook(
    workbook,
    file.path(
      OUTDIR,
      "Supplementary_GWAS_trait_specific_LD_refinement.xlsx"
    ),
    overwrite = TRUE
  )

} else {
  message(
    "openxlsx is not installed; TSV outputs were created."
  )
}

message(
  "\nStep 3 finished: ",
  normalizePath(OUTDIR)
)

message(
  "All candidate leads: ",
  nrow(refined)
)

message(
  "Final exact-trait novel candidates: ",
  sum(
    refined$FINAL_EXACT_TRAIT_NOVEL_CANDIDATE,
    na.rm = TRUE
  )
)

message(
  "Known same-trait by LD (r2 >= ",
  R2_KNOWN,
  "): ",
  sum(
    refined$LD_REFINED_TRAIT_NOVELTY ==
      "Known_same_trait_LD_r2_ge_0.6"
  )
)

message(
  "Unresolved due to LD coverage: ",
  sum(
    grepl(
      "^Unresolved_",
      refined$LD_REFINED_TRAIT_NOVELTY
    )
  )
)

message(
  "\nUse 02_final_trait_novel_candidates.tsv for the main novelty review. ",
  "A definitive claim still requires regional quality review, especially for ",
  "HWE-flagged variants, complex INDELs, MHC/KIR regions, and low-mappability regions."
)
