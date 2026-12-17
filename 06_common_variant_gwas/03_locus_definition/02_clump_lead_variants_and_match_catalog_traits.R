# Clump lead variants and match catalog traits

# Step 2. Phenotype-specific GWAS Catalog novelty analysis

#   1. Novelty is primarily defined for the EXACT target phenotype:
# previously reported for the same phenotype
# candidate novel for the exact phenotype, but reported for a related trait
# candidate novel for the exact phenotype at a locus reported for another trait
# candidate novel for the exact phenotype and Catalog-unreported
#   2. A separate conservative definition is retained:
# novel beyond both the same and related traits.
#   3. Gene-level exact-trait novelty is added as supplementary information.
#   4. Isolated association signals are flagged using nearby significant support.
# By default, a primary signal must have at least one OTHER distinct position
# with P <= 1e-6 within +/-50 kb. Isolated signals are retained in a review table.
#   5. GWAS Catalog is read from disk only once.
# IMPORTANT:
# The +/-500 kb Catalog comparison is a physical-window screen, not an LD test.
# Use the LD-refinement step before claiming a definitive novel locus.
# Gene novelty is annotation-based and does not establish a causal gene.

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Install data.table first: install.packages('data.table')")
  }
  library(data.table)
})

# CONFIG
CATALOG_FILE <- "gwas-catalog-download-associations-alt-full.tsv"
TRAIT_MAP_FILE <- "trait_map_curated.tsv"
VCF_DIR <- "."

OUTDIR <- "gwas_catalog_trait_specific_novelty_results"

# Association thresholds
P_GWS <- 5e-8
P_SUGGESTIVE <- 1e-6

# Preliminary physical-window comparison with GWAS Catalog.
# This is intentionally broad; Step 3 should refine it with LD.
CATALOG_LOCUS_WINDOW_KB <- 500

# Regional support filter for isolated association signals.
# A variant is supported when at least MIN_SUPPORTING_POSITIONS other DISTINCT
# positions with P <= SUPPORT_P are found within +/-PRIMARY_SUPPORT_WINDOW_KB.
SUPPORT_P <- 1e-6
SUPPORT_WINDOWS_KB <- c(10L, 50L, 100L)
PRIMARY_SUPPORT_WINDOW_KB <- 50L
MIN_SUPPORTING_POSITIONS <- 1L

# TRUE: isolated signals are excluded from the primary clumping/lead table,
# but are retained in the isolated-signal review output.
# FALSE: isolated signals remain eligible for clumping, while still being flagged.
FILTER_ISOLATED_FOR_PRIMARY <- TRUE

# Optional PLINK2 LD clumping
RUN_PLINK_CLUMP <- TRUE
PLINK2 <- "plink2"
PLINK_PREFIX <- "common_qc"
CLUMP_R2 <- 0.1
CLUMP_KB <- 1000
THREADS <- 8
MEMORY_MB <- 16000

# Review flag only; Step 2 does not remove variants using this threshold.
HWE_REVIEW_P <- 1e-6

if (!(PRIMARY_SUPPORT_WINDOW_KB %in% SUPPORT_WINDOWS_KB)) {
  SUPPORT_WINDOWS_KB <- sort(unique(c(SUPPORT_WINDOWS_KB, PRIMARY_SUPPORT_WINDOW_KB)))
}

for (f in c(CATALOG_FILE, TRAIT_MAP_FILE)) {
  if (!file.exists(f)) stop("Missing file: ", f)
}

vcf_files <- sort(list.files(
  VCF_DIR,
  pattern = "\\.anno\\.vcf$",
  full.names = TRUE
))

if (!length(vcf_files)) {
  stop("No *.anno.vcf files found in ", VCF_DIR)
}

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "per_phenotype"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "clump"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "logs"), recursive = TRUE, showWarnings = FALSE)

# Utility functions

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[[:cntrl:]]+", " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

.clean_test <- c(
  "continuous",
  "Hemoglobin",
  "Cystatin C",
  "Total cholesterol",
  "intron_variant"
)
if (!identical(clean(.clean_test), .clean_test)) {
  stop("Internal clean() integrity check failed.")
}
rm(.clean_test)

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

collapse_unique <- function(x, max_n = 80L) {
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

regex_hit <- function(x, pattern) {
  pattern <- clean(pattern)[1]

  if (!nzchar(pattern) || pattern %in% c("(?!)", "$a", "^$")) {
    return(rep(FALSE, length(x)))
  }

  grepl(pattern, x, ignore.case = TRUE, perl = TRUE)
}

effective_regex <- function(x) {
  x <- clean(x)
  nzchar(x) & !(x %in% c("(?!)", "$a", "^$"))
}

info_get <- function(info, key) {
  info <- as.character(info)
  out <- rep(NA_character_, length(info))

  if (!length(info)) return(out)

  prefix <- paste0(key, "=")

  for (i in seq_along(info)) {
    value <- info[i]

    if (is.na(value) || !nzchar(value) || value == ".") next

    fields <- strsplit(value, ";", fixed = TRUE)[[1]]
    hit <- which(startsWith(fields, prefix))

    if (length(hit)) {
      extracted <- substring(fields[hit[1]], nchar(prefix) + 1L)
      if (nzchar(extracted) && extracted != ".") out[i] <- extracted
    }
  }

  out
}

parse_vcf_meta <- function(file_path) {
  file_name <- basename(file_path)
  phenotype_code <- file_name
  analysis_type <- "unknown"

  if (grepl("^gwas_cont_filt_withpca\\.", file_name)) {
    phenotype_code <- sub("^gwas_cont_filt_withpca\\.", "", file_name)
    phenotype_code <- sub("\\.glm\\.anno\\.vcf$", "", phenotype_code)
    analysis_type <- "continuous"

  } else if (grepl("^gwas_disease_bi_withpca\\.", file_name)) {
    phenotype_code <- sub("^gwas_disease_bi_withpca\\.", "", file_name)
    phenotype_code <- sub("\\.glm\\.logistic\\.anno\\.vcf$", "", phenotype_code)
    analysis_type <- "disease_binary"

  } else if (grepl("^gwas_pheno_bi_withpca\\.", file_name)) {
    phenotype_code <- sub("^gwas_pheno_bi_withpca\\.", "", file_name)
    phenotype_code <- sub("\\.glm\\.logistic\\.anno\\.vcf$", "", phenotype_code)
    analysis_type <- "phenotype_binary"

  } else {
    phenotype_code <- sub("\\.anno\\.vcf$", "", file_name)
  }

  data.table(
    file_path = file_path,
    file_name = file_name,
    phenotype_code = phenotype_code,
    detected_analysis_type = analysis_type
  )
}

vcf_header_status <- function(file_path) {
  con <- file(file_path, open = "r")
  on.exit(close(con), add = TRUE)

  header <- NULL
  has_data <- FALSE

  repeat {
    line <- readLines(con, n = 1, warn = FALSE)
    if (!length(line)) break

    if (startsWith(line, "#CHROM")) {
      header <- strsplit(sub("^#", "", line), "\t", fixed = TRUE)[[1]]

      repeat {
        next_line <- readLines(con, n = 1, warn = FALSE)
        if (!length(next_line)) break

        if (nzchar(next_line) && !startsWith(next_line, "#")) {
          has_data <- TRUE
          break
        }
      }

      break
    }
  }

  if (is.null(header)) {
    stop("Cannot find #CHROM header in VCF: ", file_path)
  }

  list(header = header, has_data = has_data)
}

catalog_genes <- function(x) {
  x <- clean(x)
  x <- x[nzchar(x)]

  if (!length(x)) return(character())

  genes <- unlist(
    strsplit(x, "\\s+-\\s+|[,;]|\\s+[xX]\\s+", perl = TRUE),
    use.names = FALSE
  )

  genes <- toupper(trimws(genes))

  unique(genes[
    nzchar(genes) &
      !(genes %in% c(
        "NA",
        "N/A",
        "NR",
        "INTERGENIC",
        "NO MAPPED GENE"
      ))
  ])
}

gene_hit <- function(gene_string, reference_genes) {
  if (
    is.na(gene_string) ||
      !nzchar(gene_string) ||
      !length(reference_genes)
  ) {
    return(NA)
  }

  genes <- toupper(trimws(
    unlist(strsplit(gene_string, ";", fixed = TRUE))
  ))

  any(genes[nzchar(genes)] %chin% reference_genes)
}

annotate_one_ann <- function(x) {
  if (is.na(x) || !nzchar(x)) {
    return(list(
      GENE_ALL = NA_character_,
      GENE_ID_ALL = NA_character_,
      CONSEQUENCE = NA_character_,
      IMPACT = NA_character_
    ))
  }

  entries <- strsplit(x, ",", fixed = TRUE)[[1]]
  fields <- strsplit(entries, "|", fixed = TRUE)

  get_field <- function(index) {
    vapply(
      fields,
      function(v) if (length(v) >= index) v[index] else "",
      character(1)
    )
  }

  consequence <- get_field(2)
  impact <- get_field(3)
  genes <- sort(unique(get_field(4)))
  gene_ids <- sort(unique(sub("\\..*$", "", get_field(5))))

  genes <- genes[nzchar(genes)]
  gene_ids <- gene_ids[nzchar(gene_ids)]

  severity <- c(
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_region_variant",
    "synonymous_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "regulatory_region_variant",
    "intergenic_variant"
  )

  first_consequence <- vapply(
    strsplit(consequence, "&", fixed = TRUE),
    function(v) v[1],
    character(1)
  )

  rank <- match(first_consequence, severity)
  rank[is.na(rank)] <- 999L
  best <- which.min(rank)

  list(
    GENE_ALL = if (length(genes)) paste(genes, collapse = ";") else NA_character_,
    GENE_ID_ALL = if (length(gene_ids)) paste(gene_ids, collapse = ";") else NA_character_,
    CONSEQUENCE = if (length(best)) consequence[best] else NA_character_,
    IMPACT = if (length(best)) impact[best] else NA_character_
  )
}

annotate_many_ann <- function(x) {
  rbindlist(lapply(x, annotate_one_ann), fill = TRUE)
}

position_index <- function(d) {
  if (!nrow(d)) return(list())

  lapply(
    split(d$POS, d$CHR),
    function(z) sort(unique(z))
  )
}

nearest_catalog_position <- function(chr, pos, index) {
  nearest_pos <- rep(NA_integer_, length(pos))
  distance <- rep(NA_real_, length(pos))

  for (current_chr in unique(chr)) {
    ii <- which(chr == current_chr & !is.na(pos))
    reference_pos <- index[[current_chr]]

    if (
      !length(ii) ||
        is.null(reference_pos) ||
        !length(reference_pos)
    ) next

    k <- findInterval(pos[ii], reference_pos)
    left_index <- pmax(k, 1L)
    right_index <- pmin(k + 1L, length(reference_pos))

    left_pos <- reference_pos[left_index]
    right_pos <- reference_pos[right_index]

    use_right <- abs(right_pos - pos[ii]) < abs(left_pos - pos[ii])
    best <- left_pos
    best[use_right] <- right_pos[use_right]

    nearest_pos[ii] <- best
    distance[ii] <- abs(best - pos[ii])
  }

  list(pos = nearest_pos, dist = distance)
}

aggregate_catalog <- function(d, prefix) {
  if (!nrow(d)) {
    empty <- data.table(
      KEY = character(),
      TRAITS = character(),
      PMIDS = character(),
      STUDIES = character(),
      VARIANTS = character(),
      GENES = character(),
      MIN_P = numeric()
    )

    setnames(
      empty,
      setdiff(names(empty), "KEY"),
      paste0(prefix, "_", setdiff(names(empty), "KEY"))
    )

    return(empty)
  }

  result <- d[
    ,
    .(
      TRAITS = collapse_unique(c(DISEASE_TRAIT, MAPPED_TRAIT)),
      PMIDS = collapse_unique(PUBMEDID),
      STUDIES = collapse_unique(STUDY_ACCESSION),
      VARIANTS = collapse_unique(c(SNPS, CURRENT_RSID)),
      GENES = collapse_unique(c(REPORTED_GENES, MAPPED_GENE)),
      MIN_P = if (all(is.na(CATALOG_P))) {
        NA_real_
      } else {
        min(CATALOG_P, na.rm = TRUE)
      }
    ),
    by = KEY
  ]

  setnames(
    result,
    setdiff(names(result), "KEY"),
    paste0(prefix, "_", setdiff(names(result), "KEY"))
  )

  result
}

attach_exact_catalog <- function(x, aggregated_catalog) {
  columns <- setdiff(names(aggregated_catalog), "KEY")

  for (column_name in columns) {
    if (!(column_name %in% names(x))) {
      if (grepl("MIN_P$", column_name)) {
        x[, (column_name) := NA_real_]
      } else {
        x[, (column_name) := NA_character_]
      }
    }
  }

  if (nrow(aggregated_catalog)) {
    x[
      aggregated_catalog,
      on = "KEY",
      (columns) := mget(paste0("i.", columns))
    ]
  }

  x
}

attach_nearest_catalog <- function(x, index, aggregated_catalog, prefix) {
  pos_column <- paste0(prefix, "_NEAREST_POS")
  distance_column <- paste0(prefix, "_DISTANCE_BP")
  character_columns <- paste0(
    prefix,
    "_NEAREST_",
    c("TRAITS", "PMIDS", "STUDIES", "VARIANTS", "GENES")
  )
  p_column <- paste0(prefix, "_NEAREST_MIN_P")

  if (!nrow(x)) {
    x[, (pos_column) := integer()]
    x[, (distance_column) := numeric()]

    for (column_name in character_columns) {
      x[, (column_name) := character()]
    }

    x[, (p_column) := numeric()]
    return(x[])
  }

  nearest <- nearest_catalog_position(x$CHROM, x$POS, index)

  x[, (pos_column) := as.integer(nearest$pos)]
  x[, (distance_column) := as.numeric(nearest$dist)]

  x[
    ,
    TMPKEY := fifelse(
      is.na(nearest$pos),
      NA_character_,
      paste(CHROM, nearest$pos, sep = ":")
    )
  ]

  if (nrow(aggregated_catalog)) {
    catalog_copy <- copy(aggregated_catalog)
    setnames(catalog_copy, "KEY", "TMPKEY")

    old_names <- setdiff(names(catalog_copy), "TMPKEY")
    setnames(
      catalog_copy,
      old_names,
      paste0(
        prefix,
        "_NEAREST_",
        sub("^[^_]+_", "", old_names)
      )
    )

    columns <- setdiff(names(catalog_copy), "TMPKEY")

    x[
      catalog_copy,
      on = "TMPKEY",
      (columns) := mget(paste0("i.", columns))
    ]
  }

  x[, TMPKEY := NULL]
  x[]
}

# Count nearby DISTINCT significant positions. Different ALT alleles at the same
# genomic position are not counted as independent regional support.
add_regional_support <- function(d) {
  count_columns <- paste0("N_SUPPORT_", SUPPORT_WINDOWS_KB, "KB")

  if (!nrow(d)) {
    d[, SUPPORT_ELIGIBLE := logical()]
    d[, NEAREST_SUPPORT_DISTANCE_BP := numeric()]

    for (column_name in count_columns) {
      d[, (column_name) := integer()]
    }

    d[, PRIMARY_SUPPORT_COUNT := integer()]
    d[, HAS_REGIONAL_SUPPORT := logical()]
    d[, IS_ISOLATED_SIGNAL := logical()]
    return(d[])
  }

  d[, SUPPORT_ELIGIBLE := !is.na(PVAL) & PVAL <= SUPPORT_P]
  d[, NEAREST_SUPPORT_DISTANCE_BP := NA_real_]

  for (column_name in count_columns) {
    d[, (column_name) := NA_integer_]
  }

  eligible_chromosomes <- unique(d[SUPPORT_ELIGIBLE == TRUE, CHROM])

  for (current_chr in eligible_chromosomes) {
    row_index <- which(
      d$CHROM == current_chr &
        d$SUPPORT_ELIGIBLE %in% TRUE &
        !is.na(d$POS)
    )

    if (!length(row_index)) next

    positions <- d$POS[row_index]
    unique_positions <- sort(unique(positions))

    if (length(unique_positions) <= 1L) {
      d[row_index, NEAREST_SUPPORT_DISTANCE_BP := Inf]

      for (column_name in count_columns) {
        d[row_index, (column_name) := 0L]
      }

      next
    }

    position_index_in_unique <- match(positions, unique_positions)

    left_distance <- rep(Inf, length(positions))
    right_distance <- rep(Inf, length(positions))

    has_left <- position_index_in_unique > 1L
    has_right <- position_index_in_unique < length(unique_positions)

    left_distance[has_left] <- (
      positions[has_left] -
        unique_positions[position_index_in_unique[has_left] - 1L]
    )

    right_distance[has_right] <- (
      unique_positions[position_index_in_unique[has_right] + 1L] -
        positions[has_right]
    )

    d[
      row_index,
      NEAREST_SUPPORT_DISTANCE_BP := pmin(
        left_distance,
        right_distance
      )
    ]

    for (window_kb in SUPPORT_WINDOWS_KB) {
      window_bp <- as.numeric(window_kb) * 1000
      left_count <- findInterval(
        positions - window_bp - 1,
        unique_positions
      )
      right_count <- findInterval(
        positions + window_bp,
        unique_positions
      )

      support_count <- pmax(
        0L,
        as.integer(right_count - left_count - 1L)
      )

      column_name <- paste0("N_SUPPORT_", window_kb, "KB")
      d[row_index, (column_name) := support_count]
    }
  }

  primary_column <- paste0(
    "N_SUPPORT_",
    PRIMARY_SUPPORT_WINDOW_KB,
    "KB"
  )

  d[
    ,
    PRIMARY_SUPPORT_COUNT := get(primary_column)
  ]

  d[
    ,
    HAS_REGIONAL_SUPPORT := fifelse(
      SUPPORT_ELIGIBLE,
      !is.na(PRIMARY_SUPPORT_COUNT) &
        PRIMARY_SUPPORT_COUNT >= MIN_SUPPORTING_POSITIONS,
      NA
    )
  ]

  d[
    ,
    IS_ISOLATED_SIGNAL := fifelse(
      SUPPORT_ELIGIBLE,
      !HAS_REGIONAL_SUPPORT,
      NA
    )
  ]

  d[]
}

read_vcf <- function(file_path) {
  status <- vcf_header_status(file_path)

  if (status$has_data) {
    d <- fread(
      file_path,
      skip = "#CHROM",
      sep = "\t",
      header = TRUE,
      quote = "",
      fill = TRUE,
      colClasses = "character",
      showProgress = FALSE
    )

    setnames(d, sub("^#", "", names(d)))

  } else {
    d <- as.data.table(setNames(
      replicate(
        length(status$header),
        character(),
        simplify = FALSE
      ),
      sub("^#", "", status$header)
    ))

    message(
      "  Empty VCF (header only), recorded as zero variants: ",
      basename(file_path)
    )
  }

  required_columns <- c(
    "CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "QUAL",
    "FILTER",
    "INFO"
  )

  missing_columns <- setdiff(required_columns, names(d))

  if (length(missing_columns)) {
    stop(
      "Bad VCF header: ",
      file_path,
      "; missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  for (column_name in intersect(
    c("CHROM", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"),
    names(d)
  )) {
    set(
      d,
      j = column_name,
      value = clean(d[[column_name]])
    )
  }

  d[, ROW_ID := seq_len(.N)]
  d[, CHROM := norm_chr(CHROM)]
  d[, POS := suppressWarnings(as.integer(POS))]
  d[, KEY := paste(CHROM, POS, sep = ":")]

  d[
    is.na(ID) | ID == "" | ID == ".",
    ID := paste(CHROM, POS, REF, ALT, sep = "_")
  ]

  numeric_info_fields <- c(
    "AF",
    "PVAL",
    "OBS_CT",
    "BETA",
    "OR",
    "SE",
    "L95",
    "U95",
    "T_STAT",
    "Z_STAT",
    "HWE_P"
  )

  for (field in numeric_info_fields) {
    d[
      ,
      (field) := suppressWarnings(
        as.numeric(info_get(INFO, field))
      )
    ]
  }

  d[, ANN_RAW := info_get(INFO, "ANN")]

  d[
    ,
    VARIANT_TYPE := ifelse(
      nchar(REF) == 1L &
        nchar(ALT) == 1L &
        grepl("^[ACGT]$", REF, ignore.case = TRUE) &
        grepl("^[ACGT]$", ALT, ignore.case = TRUE),
      "SNV",
      "INDEL_OR_OTHER"
    )
  ]

  d[
    ,
    POSITION_MATCH_CONFIDENCE := ifelse(
      VARIANT_TYPE == "SNV",
      "High_coordinate_match_for_SNV",
      "Position_only_review_INDEL"
    )
  ]

  d[
    ,
    SIGNIFICANCE_CLASS := fcase(
      !is.na(PVAL) & PVAL < P_GWS,
      "Genome-wide_significant",

      !is.na(PVAL) & PVAL < P_SUGGESTIVE,
      "Suggestive",

      default = "Below_suggestive_threshold"
    )
  ]

  d[, VARIANT_KEY := paste(CHROM, POS, REF, ALT, sep = ":")]

  d[
    ,
    HWE_REVIEW_FLAG := fifelse(
      is.na(HWE_P),
      NA,
      HWE_P < HWE_REVIEW_P
    )
  ]

  add_regional_support(d)
}

# PLINK clumping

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

  character()
}

physical_leads <- function(d) {
  x <- copy(d[!is.na(PVAL) & PVAL <= P_SUGGESTIVE])

  if (!nrow(x)) return(character())

  setorder(x, PVAL)

  keep <- logical(nrow(x))
  blocked <- logical(nrow(x))
  window_bp <- CLUMP_KB * 1000

  for (i in seq_len(nrow(x))) {
    if (blocked[i]) next

    keep[i] <- TRUE

    blocked <- blocked | (
      x$CHROM == x$CHROM[i] &
        abs(x$POS - x$POS[i]) <= window_bp
    )
  }

  x$ID[keep]
}

read_clumps <- function(prefix) {
  plain_file <- paste0(prefix, ".clumps")
  compressed_file <- paste0(plain_file, ".zst")

  if (file.exists(plain_file)) {
    return(fread(plain_file, showProgress = FALSE))
  }

  if (
    file.exists(compressed_file) &&
      nzchar(Sys.which("zstdcat"))
  ) {
    return(fread(
      cmd = paste("zstdcat", shQuote(compressed_file)),
      showProgress = FALSE
    ))
  }

  NULL
}

run_clump <- function(d, phenotype_code) {
  fallback <- list(
    ids = physical_leads(d),
    method = "Physical_distance_fallback"
  )

  input <- unique(
    d[
      !is.na(PVAL) & PVAL <= P_SUGGESTIVE,
      .(
        ID,
        P = pmax(PVAL, 1e-300)
      )
    ],
    by = "ID"
  )

  if (!nrow(input) || !RUN_PLINK_CLUMP) {
    return(fallback)
  }

  plink_input <- plink_input_args(PLINK_PREFIX)

  if (
    !length(plink_input) ||
      !nzchar(Sys.which(PLINK2))
  ) {
    return(fallback)
  }

  safe_code <- gsub(
    "[^A-Za-z0-9_.-]",
    "_",
    phenotype_code
  )

  association_file <- file.path(
    OUTDIR,
    "clump",
    paste0(safe_code, ".input.tsv")
  )

  output_prefix <- file.path(
    OUTDIR,
    "clump",
    safe_code
  )

  log_file <- file.path(
    OUTDIR,
    "logs",
    paste0(safe_code, ".clump.log")
  )

  fwrite(input, association_file, sep = "\t")

  arguments <- c(
    plink_input,
    "--clump",
    association_file,
    "--clump-id-field",
    "ID",
    "--clump-p-field",
    "P",
    "--clump-p1",
    format(P_SUGGESTIVE, scientific = TRUE),
    "--clump-p2",
    format(P_SUGGESTIVE, scientific = TRUE),
    "--clump-r2",
    CLUMP_R2,
    "--clump-kb",
    CLUMP_KB,
    "--clump-unphased",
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

  if (is.na(status) || status != 0) {
    return(fallback)
  }

  clumps <- read_clumps(output_prefix)

  if (is.null(clumps) || !nrow(clumps)) {
    return(fallback)
  }

  setnames(clumps, sub("^#", "", names(clumps)))

  id_column <- intersect(c("ID", "SNP"), names(clumps))[1]

  if (is.na(id_column)) {
    return(fallback)
  }

  ids <- unique(clean(clumps[[id_column]]))
  ids <- ids[nzchar(ids)]

  if (!length(ids)) {
    fallback
  } else {
    list(
      ids = ids,
      method = "PLINK2_LD_clump"
    )
  }
}

# Trait map

trait_map_raw <- fread(
  TRAIT_MAP_FILE,
  sep = "\t",
  quote = "",
  na.strings = c("", "NA"),
  check.names = FALSE
)

required_map_columns <- c(
  "file_name",
  "phenotype_code",
  "analysis_type",
  "display_name",
  "strict_trait_regex",
  "related_trait_regex",
  "exclude_trait_regex",
  "mapping_status",
  "mapping_notes"
)

missing_map_columns <- setdiff(
  required_map_columns,
  names(trait_map_raw)
)

if (length(missing_map_columns)) {
  stop(
    "Trait map lacks required columns: ",
    paste(missing_map_columns, collapse = ", ")
  )
}

for (column_name in required_map_columns) {
  set(
    trait_map_raw,
    j = column_name,
    value = clean(trait_map_raw[[column_name]])
  )
}

vcf_meta <- rbindlist(
  lapply(vcf_files, parse_vcf_meta),
  fill = TRUE
)

vcf_meta[, file_order := seq_len(.N)]
vcf_meta[, code_key := norm_code(phenotype_code)]

map_for_merge <- copy(trait_map_raw)

setnames(
  map_for_merge,
  c("file_name", "phenotype_code", "analysis_type"),
  c(
    "map_file_name",
    "map_phenotype_code",
    "map_analysis_type"
  )
)

map_for_merge[, code_key := norm_code(map_phenotype_code)]

duplicated_map_codes <- map_for_merge[, .N, by = code_key][N > 1]

if (nrow(duplicated_map_codes)) {
  stop(
    "Duplicated phenotype_code values in trait map: ",
    paste(duplicated_map_codes$code_key, collapse = ", ")
  )
}

trait_map <- merge(
  vcf_meta,
  map_for_merge,
  by = "code_key",
  all.x = TRUE,
  sort = FALSE
)

setorder(trait_map, file_order)

text_columns <- c(
  "map_file_name",
  "map_phenotype_code",
  "map_analysis_type",
  "display_name",
  "strict_trait_regex",
  "related_trait_regex",
  "exclude_trait_regex",
  "mapping_status",
  "mapping_notes"
)

for (column_name in text_columns) {
  if (!(column_name %in% names(trait_map))) {
    trait_map[, (column_name) := ""]
  }

  trait_map[
    is.na(get(column_name)),
    (column_name) := ""
  ]
}

trait_map[, map_analysis_type := tolower(clean(map_analysis_type))]
trait_map[, detected_analysis_type := tolower(clean(detected_analysis_type))]

trait_map[
  ,
  analysis_type := fifelse(
    detected_analysis_type %chin% c(
      "continuous",
      "disease_binary",
      "phenotype_binary"
    ),
    detected_analysis_type,
    map_analysis_type
  )
]

trait_map[
  !analysis_type %chin% c(
    "continuous",
    "disease_binary",
    "phenotype_binary"
  ),
  analysis_type := "unknown"
]

trait_map[
  ,
  analysis_type_source := fifelse(
    detected_analysis_type %chin% c(
      "continuous",
      "disease_binary",
      "phenotype_binary"
    ),
    "VCF_filename",
    "trait_map"
  )
]

trait_map[
  ,
  display_name := fifelse(
    nzchar(display_name),
    display_name,
    phenotype_code
  )
]

# Determine availability before replacing empty regular expressions.
trait_map[
  ,
  strict_mapping_available := effective_regex(strict_trait_regex)
]

trait_map[
  ,
  related_mapping_available := effective_regex(related_trait_regex)
]

trait_map[
  ,
  mapping_available := (
    strict_mapping_available |
      related_mapping_available
  ) & mapping_status != "Needs_definition"
]

trait_map[
  !nzchar(strict_trait_regex),
  strict_trait_regex := "(?!)"
]

trait_map[
  !nzchar(related_trait_regex),
  related_trait_regex := "(?!)"
]

trait_map[
  !nzchar(exclude_trait_regex),
  exclude_trait_regex := "(?!)"
]

trait_map[
  !nzchar(mapping_status),
  mapping_status := "Missing_trait_mapping"
]

trait_map[
  !nzchar(mapping_notes),
  mapping_notes := paste(
    "No curated row matched this phenotype_code;",
    "global Catalog matching remains available,",
    "but phenotype-specific interpretation is unresolved."
  )
]

missing_codes <- trait_map[
  mapping_available == FALSE,
  phenotype_code
]

if (length(missing_codes)) {
  warning(
    "No usable phenotype-specific Catalog mapping for phenotype code(s): ",
    paste(missing_codes, collapse = ", "),
    ". Global Catalog matching will still be performed."
  )
}

name_mismatch <- trait_map[
  nzchar(map_file_name) &
    map_file_name != file_name,
  .(
    file_name,
    map_file_name,
    phenotype_code
  )
]

if (nrow(name_mismatch)) {
  message(
    "Note: ",
    nrow(name_mismatch),
    " VCF filename(s) differ from the old file_name field; ",
    "phenotype_code matching was used instead."
  )
}

fwrite(
  trait_map[
    ,
    .(
      file_name,
      file_path,
      phenotype_code,
      analysis_type,
      analysis_type_source,
      detected_analysis_type,
      map_analysis_type,
      display_name,
      map_file_name,
      map_phenotype_code,
      strict_mapping_available,
      related_mapping_available,
      mapping_available,
      mapping_status,
      mapping_notes
    )
  ],
  file.path(
    OUTDIR,
    "00_vcf_trait_mapping_diagnostics.tsv"
  ),
  sep = "\t",
  na = ""
)

# GWAS Catalog: read once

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
  "P-VALUE",
  "DATE"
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
    "Catalog columns missing: ",
    paste(missing_catalog_columns, collapse = ", ")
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
    "CATALOG_P",
    "PUBLICATION_DATE"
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
  !is.na(POS) &
    nzchar(CHR)
]

catalog[, KEY := paste(CHR, POS, sep = ":")]

catalog[
  ,
  CURRENT_RSID := ifelse(
    !nzchar(SNP_ID_CURRENT),
    NA_character_,
    ifelse(
      grepl("^rs", SNP_ID_CURRENT, ignore.case = TRUE),
      SNP_ID_CURRENT,
      paste0("rs", SNP_ID_CURRENT)
    )
  )
]

catalog[
  ,
  TRAIT_TEXT := tolower(
    paste(DISEASE_TRAIT, MAPPED_TRAIT, sep = " | ")
  )
]

catalog_any_aggregated <- aggregate_catalog(
  catalog,
  "ANY"
)

catalog_any_index <- position_index(unique(
  catalog[, .(CHR, POS)]
))

catalog_any_genes <- catalog_genes(c(
  catalog$REPORTED_GENES,
  catalog$MAPPED_GENE
))

message(
  "Catalog rows retained: ",
  format(nrow(catalog), big.mark = ",")
)

# Main loop

SUMMARY_LIST <- list()
SUGGESTIVE_LIST <- list()
GWS_LIST <- list()
PRIMARY_LEAD_LIST <- list()
TRAIT_NOVEL_LEAD_LIST <- list()
ISOLATED_LIST <- list()
EXACT_DETAIL_LIST <- list()

for (i in seq_len(nrow(trait_map))) {
  map_row <- trait_map[i]
  phenotype_code <- map_row$phenotype_code
  vcf_file <- map_row$file_path

  message(
    "[",
    i,
    "/",
    nrow(trait_map),
    "] ",
    phenotype_code,
    " <- ",
    map_row$file_name
  )

  strict_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$strict_trait_regex
  )

  related_only_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$related_trait_regex
  )

  exclude_hit <- regex_hit(
    catalog$TRAIT_TEXT,
    map_row$exclude_trait_regex
  )

  strict_hit <- strict_hit & !exclude_hit
  related_hit <- (strict_hit | related_only_hit) & !exclude_hit

  strict_catalog <- catalog[strict_hit]
  related_catalog <- catalog[related_hit]

  strict_aggregated <- aggregate_catalog(
    strict_catalog,
    "STRICT"
  )

  related_aggregated <- aggregate_catalog(
    related_catalog,
    "RELATED"
  )

  strict_index <- position_index(unique(
    strict_catalog[, .(CHR, POS)]
  ))

  related_index <- position_index(unique(
    related_catalog[, .(CHR, POS)]
  ))

  strict_genes <- catalog_genes(c(
    strict_catalog$REPORTED_GENES,
    strict_catalog$MAPPED_GENE
  ))

  related_genes <- catalog_genes(c(
    related_catalog$REPORTED_GENES,
    related_catalog$MAPPED_GENE
  ))

  d <- read_vcf(vcf_file)

  d[
    ,
    `:=`(
      PHENOTYPE_CODE = phenotype_code,
      PHENOTYPE = map_row$display_name,
      ANALYSIS_TYPE = map_row$analysis_type,
      ANALYSIS_TYPE_SOURCE = map_row$analysis_type_source,
      MAPPING_STATUS = map_row$mapping_status,
      STRICT_MAPPING_AVAILABLE = map_row$strict_mapping_available,
      RELATED_MAPPING_AVAILABLE = map_row$related_mapping_available,
      TRAIT_MAPPING_AVAILABLE = map_row$mapping_available
    )
  ]

  # Attach exact-position and nearest-position Catalog information.
  d <- attach_exact_catalog(d, catalog_any_aggregated)
  d <- attach_exact_catalog(d, strict_aggregated)
  d <- attach_exact_catalog(d, related_aggregated)

  d <- attach_nearest_catalog(
    d,
    catalog_any_index,
    catalog_any_aggregated,
    "ANY"
  )

  d <- attach_nearest_catalog(
    d,
    strict_index,
    strict_aggregated,
    "STRICT"
  )

  d <- attach_nearest_catalog(
    d,
    related_index,
    related_aggregated,
    "RELATED"
  )

  evaluated_rows <- which(
    d$SIGNIFICANCE_CLASS != "Below_suggestive_threshold"
  )

  d[
    ,
    `:=`(
      GENE_ALL = NA_character_,
      GENE_ID_ALL = NA_character_,
      MOST_SEVERE_CONSEQUENCE = NA_character_,
      MOST_SEVERE_IMPACT = NA_character_,
      CATALOG_GENE_ANY = NA,
      CATALOG_GENE_STRICT = NA,
      CATALOG_GENE_RELATED = NA
    )
  ]

  if (length(evaluated_rows)) {
    annotation <- annotate_many_ann(
      d$ANN_RAW[evaluated_rows]
    )

    d[
      evaluated_rows,
      `:=`(
        GENE_ALL = annotation$GENE_ALL,
        GENE_ID_ALL = annotation$GENE_ID_ALL,
        MOST_SEVERE_CONSEQUENCE = annotation$CONSEQUENCE,
        MOST_SEVERE_IMPACT = annotation$IMPACT
      )
    ]

    d[
      evaluated_rows,
      CATALOG_GENE_ANY := vapply(
        GENE_ALL,
        gene_hit,
        logical(1),
        reference_genes = catalog_any_genes
      )
    ]

    d[
      evaluated_rows,
      CATALOG_GENE_STRICT := vapply(
        GENE_ALL,
        gene_hit,
        logical(1),
        reference_genes = strict_genes
      )
    ]

    d[
      evaluated_rows,
      CATALOG_GENE_RELATED := vapply(
        GENE_ALL,
        gene_hit,
        logical(1),
        reference_genes = related_genes
      )
    ]
  }

  catalog_window_bp <- CATALOG_LOCUS_WINDOW_KB * 1000

  d[
    ,
    `:=`(
      STRICT_EXACT_POSITION = !is.na(STRICT_TRAITS),
      RELATED_EXACT_POSITION = !is.na(RELATED_TRAITS),
      ANY_EXACT_POSITION = !is.na(ANY_TRAITS),

      STRICT_WITHIN_WINDOW = (
        !is.na(STRICT_DISTANCE_BP) &
          STRICT_DISTANCE_BP <= catalog_window_bp
      ),

      RELATED_WITHIN_WINDOW = (
        !is.na(RELATED_DISTANCE_BP) &
          RELATED_DISTANCE_BP <= catalog_window_bp
      ),

      ANY_WITHIN_WINDOW = (
        !is.na(ANY_DISTANCE_BP) &
          ANY_DISTANCE_BP <= catalog_window_bp
      )
    )
  ]

  # Phenotype-specific novelty
  # Exact-trait novelty:
  #   no Catalog signal for the STRICT target phenotype within the window.
  # Conservative novelty:
  #   no Catalog signal for either the target phenotype or a related phenotype.

  d[
    ,
    NOVEL_FOR_EXACT_TRAIT_WINDOW := fifelse(
      STRICT_MAPPING_AVAILABLE,
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold" &
        !STRICT_WITHIN_WINDOW,
      NA
    )
  ]

  d[
    ,
    NOVEL_BEYOND_RELATED_TRAITS_WINDOW := fifelse(
      TRAIT_MAPPING_AVAILABLE,
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold" &
        !RELATED_WITHIN_WINDOW,
      NA
    )
  ]

  d[
    ,
    CATALOG_UNREPORTED_WINDOW := (
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold" &
        !ANY_WITHIN_WINDOW
    )
  ]

  d[
    ,
    NOVEL_EXACT_TRAIT_AT_RELATED_TRAIT_LOCUS := (
      NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE &
        RELATED_WITHIN_WINDOW
    )
  ]

  d[
    ,
    NOVEL_EXACT_TRAIT_AT_OTHER_GWAS_LOCUS := (
      NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE &
        !RELATED_WITHIN_WINDOW &
        ANY_WITHIN_WINDOW
    )
  ]

  d[
    ,
    NOVEL_EXACT_TRAIT_CATALOG_UNREPORTED := (
      NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE &
        !ANY_WITHIN_WINDOW
    )
  ]

  d[, TRAIT_NOVELTY_CLASS := "NOT_EVALUATED_P_GE_1E-6"]

  d[
    evaluated_rows,
    TRAIT_NOVELTY_CLASS := fcase(
      STRICT_EXACT_POSITION,
      "Known_same_trait_exact_position",

      STRICT_WITHIN_WINDOW,
      paste0(
        "Known_same_trait_locus_",
        CATALOG_LOCUS_WINDOW_KB,
        "kb"
      ),

      RELATED_EXACT_POSITION,
      "Candidate_novel_exact_trait_known_related_trait_exact_position",

      RELATED_WITHIN_WINDOW,
      paste0(
        "Candidate_novel_exact_trait_known_related_trait_locus_",
        CATALOG_LOCUS_WINDOW_KB,
        "kb"
      ),

      ANY_EXACT_POSITION,
      "Candidate_novel_exact_trait_known_other_trait_exact_position",

      ANY_WITHIN_WINDOW,
      paste0(
        "Candidate_novel_exact_trait_at_known_GWAS_locus_",
        CATALOG_LOCUS_WINDOW_KB,
        "kb"
      ),

      default = paste0(
        "Candidate_novel_exact_trait_Catalog_unreported_locus_",
        CATALOG_LOCUS_WINDOW_KB,
        "kb"
      )
    )
  ]

  # Gene-level novelty is supplementary because mapped/nearest genes are not
  # necessarily causal genes.
  d[
    ,
    GENE_NOVEL_FOR_EXACT_TRAIT := fifelse(
      STRICT_MAPPING_AVAILABLE &
        !is.na(GENE_ALL) &
        nzchar(GENE_ALL) &
        !is.na(CATALOG_GENE_STRICT),
      !CATALOG_GENE_STRICT,
      NA
    )
  ]

  d[
    ,
    GENE_NOVEL_BEYOND_RELATED_TRAITS := fifelse(
      TRAIT_MAPPING_AVAILABLE &
        !is.na(GENE_ALL) &
        nzchar(GENE_ALL) &
        !is.na(CATALOG_GENE_RELATED),
      !CATALOG_GENE_RELATED,
      NA
    )
  ]

  d[
    ,
    GENE_CATALOG_UNREPORTED := fifelse(
      !is.na(GENE_ALL) &
        nzchar(GENE_ALL) &
        !is.na(CATALOG_GENE_ANY),
      !CATALOG_GENE_ANY,
      NA
    )
  ]

  # Effect scale
  if (map_row$analysis_type == "continuous") {
    d[
      ,
      `:=`(
        EFFECT_MEASURE = "Beta",
        EFFECT = BETA,
        EFFECT_L95 = L95,
        EFFECT_U95 = U95,
        EFFECT_SOURCE = fifelse(
          !is.na(BETA),
          "BETA",
          "missing"
        )
      )
    ]

  } else if (map_row$analysis_type %chin% c(
    "disease_binary",
    "phenotype_binary"
  )) {
    d[
      ,
      `:=`(
        EFFECT_MEASURE = "OR",

        EFFECT = fifelse(
          !is.na(OR),
          OR,
          fifelse(
            !is.na(BETA),
            exp(BETA),
            NA_real_
          )
        ),

        EFFECT_L95 = fifelse(
          !is.na(OR),
          L95,
          fifelse(
            !is.na(BETA) & !is.na(L95),
            exp(L95),
            NA_real_
          )
        ),

        EFFECT_U95 = fifelse(
          !is.na(OR),
          U95,
          fifelse(
            !is.na(BETA) & !is.na(U95),
            exp(U95),
            NA_real_
          )
        ),

        EFFECT_SOURCE = fifelse(
          !is.na(OR),
          "OR_direct",
          fifelse(
            !is.na(BETA),
            "exp(BETA)",
            "missing"
          )
        )
      )
    ]

  } else {
    d[
      ,
      `:=`(
        EFFECT_MEASURE = fifelse(
          !is.na(BETA),
          "Beta",
          fifelse(!is.na(OR), "OR", "Unknown")
        ),
        EFFECT = fifelse(!is.na(BETA), BETA, OR),
        EFFECT_L95 = L95,
        EFFECT_U95 = U95,
        EFFECT_SOURCE = fifelse(
          !is.na(BETA),
          "BETA_inferred",
          fifelse(
            !is.na(OR),
            "OR_inferred",
            "missing"
          )
        )
      )
    ]

    warning(
      "Unknown analysis type for phenotype ",
      phenotype_code,
      "; effect scale was inferred from INFO fields."
    )
  }

  # Primary clumping set

  if (FILTER_ISOLATED_FOR_PRIMARY) {
    clump_input <- d[
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold" &
        HAS_REGIONAL_SUPPORT %in% TRUE
    ]
  } else {
    clump_input <- d[
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold"
    ]
  }

  clump_result <- run_clump(
    clump_input,
    phenotype_code
  )

  d[
    ,
    IS_PRIMARY_LEAD := ID %chin% clump_result$ids
  ]

  d[
    ,
    LEAD_METHOD := clump_result$method
  ]

  d[
    ,
    PRIMARY_SIGNAL_ELIGIBLE := (
      SIGNIFICANCE_CLASS != "Below_suggestive_threshold" &
        (
          !FILTER_ISOLATED_FOR_PRIMARY |
            HAS_REGIONAL_SUPPORT %in% TRUE
        )
    )
  ]

  setorder(d, ROW_ID)

  support_columns <- c(
    "SUPPORT_ELIGIBLE",
    "NEAREST_SUPPORT_DISTANCE_BP",
    paste0("N_SUPPORT_", SUPPORT_WINDOWS_KB, "KB"),
    "PRIMARY_SUPPORT_COUNT",
    "HAS_REGIONAL_SUPPORT",
    "IS_ISOLATED_SIGNAL",
    "PRIMARY_SIGNAL_ELIGIBLE"
  )

  output_columns <- c(
    "PHENOTYPE_CODE",
    "PHENOTYPE",
    "ANALYSIS_TYPE",
    "ANALYSIS_TYPE_SOURCE",
    "MAPPING_STATUS",
    "STRICT_MAPPING_AVAILABLE",
    "RELATED_MAPPING_AVAILABLE",
    "TRAIT_MAPPING_AVAILABLE",

    "CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "VARIANT_KEY",
    "VARIANT_TYPE",
    "POSITION_MATCH_CONFIDENCE",

    "AF",
    "PVAL",
    "SIGNIFICANCE_CLASS",
    "OBS_CT",
    "BETA",
    "OR",
    "SE",
    "L95",
    "U95",
    "T_STAT",
    "Z_STAT",

    "EFFECT_MEASURE",
    "EFFECT_SOURCE",
    "EFFECT",
    "EFFECT_L95",
    "EFFECT_U95",

    "HWE_P",
    "HWE_REVIEW_FLAG",

    support_columns,

    "GENE_ALL",
    "GENE_ID_ALL",
    "MOST_SEVERE_CONSEQUENCE",
    "MOST_SEVERE_IMPACT",

    "CATALOG_GENE_ANY",
    "CATALOG_GENE_STRICT",
    "CATALOG_GENE_RELATED",
    "GENE_NOVEL_FOR_EXACT_TRAIT",
    "GENE_NOVEL_BEYOND_RELATED_TRAITS",
    "GENE_CATALOG_UNREPORTED",

    "STRICT_EXACT_POSITION",
    "RELATED_EXACT_POSITION",
    "ANY_EXACT_POSITION",

    "STRICT_WITHIN_WINDOW",
    "RELATED_WITHIN_WINDOW",
    "ANY_WITHIN_WINDOW",

    "NOVEL_FOR_EXACT_TRAIT_WINDOW",
    "NOVEL_BEYOND_RELATED_TRAITS_WINDOW",
    "CATALOG_UNREPORTED_WINDOW",

    "NOVEL_EXACT_TRAIT_AT_RELATED_TRAIT_LOCUS",
    "NOVEL_EXACT_TRAIT_AT_OTHER_GWAS_LOCUS",
    "NOVEL_EXACT_TRAIT_CATALOG_UNREPORTED",

    "TRAIT_NOVELTY_CLASS",

    "IS_PRIMARY_LEAD",
    "LEAD_METHOD",

    "STRICT_TRAITS",
    "STRICT_PMIDS",
    "STRICT_STUDIES",

    "RELATED_TRAITS",
    "RELATED_PMIDS",
    "RELATED_STUDIES",

    "ANY_TRAITS",
    "ANY_PMIDS",
    "ANY_STUDIES",

    "STRICT_NEAREST_POS",
    "STRICT_DISTANCE_BP",
    "STRICT_NEAREST_TRAITS",
    "STRICT_NEAREST_PMIDS",

    "RELATED_NEAREST_POS",
    "RELATED_DISTANCE_BP",
    "RELATED_NEAREST_TRAITS",
    "RELATED_NEAREST_PMIDS",

    "ANY_NEAREST_POS",
    "ANY_DISTANCE_BP",
    "ANY_NEAREST_TRAITS",
    "ANY_NEAREST_PMIDS"
  )

  output_columns <- output_columns[
    output_columns %chin% names(d)
  ]

  fwrite(
    d[, ..output_columns],
    file.path(
      OUTDIR,
      "per_phenotype",
      paste0(
        phenotype_code,
        ".catalog_trait_specific_annotated.tsv.gz"
      )
    ),
    sep = "\t",
    quote = FALSE,
    na = ""
  )

  suggestive <- d[
    SIGNIFICANCE_CLASS != "Below_suggestive_threshold"
  ]

  gws <- d[
    SIGNIFICANCE_CLASS == "Genome-wide_significant"
  ]

  primary_leads <- suggestive[
    IS_PRIMARY_LEAD == TRUE
  ]

  trait_novel_leads <- primary_leads[
    NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE
  ]

  isolated_signals <- suggestive[
    IS_ISOLATED_SIGNAL %in% TRUE
  ]

  SUGGESTIVE_LIST[[phenotype_code]] <- suggestive[
    ,
    ..output_columns
  ]

  GWS_LIST[[phenotype_code]] <- gws[
    ,
    ..output_columns
  ]

  PRIMARY_LEAD_LIST[[phenotype_code]] <- primary_leads[
    ,
    ..output_columns
  ]

  TRAIT_NOVEL_LEAD_LIST[[phenotype_code]] <- trait_novel_leads[
    ,
    ..output_columns
  ]

  ISOLATED_LIST[[phenotype_code]] <- isolated_signals[
    ,
    ..output_columns
  ]

  # Exact-position Catalog details
  if (nrow(suggestive)) {
    matching_catalog_rows <- which(
      catalog$KEY %chin% suggestive$KEY
    )

    catalog_details <- catalog[matching_catalog_rows]

    catalog_details[
      ,
      MATCH_SCOPE := fcase(
        strict_hit[matching_catalog_rows],
        "Strict_same_trait",

        related_hit[matching_catalog_rows],
        "Related_trait",

        default = "Other_trait"
      )
    ]

    details <- merge(
      suggestive[
        ,
        .(
          PHENOTYPE_CODE,
          PHENOTYPE,
          CHROM,
          POS,
          ID,
          REF,
          ALT,
          PVAL,
          GENE_ALL,
          KEY
        )
      ],
      catalog_details[
        ,
        .(
          KEY,
          SNPS,
          CURRENT_RSID,
          DISEASE_TRAIT,
          MAPPED_TRAIT,
          MAPPED_TRAIT_URI,
          REPORTED_GENES,
          MAPPED_GENE,
          PUBMEDID,
          STUDY_ACCESSION,
          CATALOG_P,
          PUBLICATION_DATE,
          MATCH_SCOPE
        )
      ],
      by = "KEY",
      allow.cartesian = TRUE
    )

    if (nrow(details)) {
      EXACT_DETAIL_LIST[[phenotype_code]] <- details
    }
  }

  count_class <- function(x, pattern) {
    sum(grepl(pattern, x$TRAIT_NOVELTY_CLASS))
  }

  primary_gws <- primary_leads[
    SIGNIFICANCE_CLASS == "Genome-wide_significant"
  ]

  summary_row <- data.table(
    phenotype_code = phenotype_code,
    phenotype = map_row$display_name,
    analysis_type = map_row$analysis_type,
    analysis_type_source = map_row$analysis_type_source,
    mapping_status = map_row$mapping_status,
    strict_mapping_available = map_row$strict_mapping_available,
    related_mapping_available = map_row$related_mapping_available,
    trait_mapping_available = map_row$mapping_available,

    n_input_candidate_variants = nrow(d),
    n_variants_p_lt_1e6 = nrow(suggestive),
    n_variants_p_lt_5e_8 = nrow(gws),

    n_isolated_variants_p_lt_1e6 = sum(
      suggestive$IS_ISOLATED_SIGNAL %in% TRUE
    ),

    n_isolated_variants_p_lt_5e_8 = sum(
      gws$IS_ISOLATED_SIGNAL %in% TRUE
    ),

    n_regionally_supported_variants_p_lt_1e6 = sum(
      suggestive$HAS_REGIONAL_SUPPORT %in% TRUE
    ),

    n_regionally_supported_variants_p_lt_5e_8 = sum(
      gws$HAS_REGIONAL_SUPPORT %in% TRUE
    ),

    n_primary_lead_associations_p_lt_1e6 = nrow(primary_leads),

    n_primary_gws_lead_associations = nrow(primary_gws),

    primary_gws_known_same_trait = count_class(
      primary_gws,
      "^Known_same_trait"
    ),

    primary_gws_candidate_novel_exact_trait_known_related = count_class(
      primary_gws,
      "^Candidate_novel_exact_trait_known_related"
    ),

    primary_gws_candidate_novel_exact_trait_known_other = count_class(
      primary_gws,
      "^Candidate_novel_exact_trait_(known_other|at_known_GWAS)"
    ),

    primary_gws_candidate_novel_exact_trait_catalog_unreported = count_class(
      primary_gws,
      "^Candidate_novel_exact_trait_Catalog_unreported"
    ),

    primary_gws_candidate_novel_exact_trait_total = sum(
      primary_gws$NOVEL_FOR_EXACT_TRAIT_WINDOW %in% TRUE
    ),

    primary_gws_candidate_novel_beyond_related_traits = sum(
      primary_gws$NOVEL_BEYOND_RELATED_TRAITS_WINDOW %in% TRUE
    ),

    primary_gws_gene_novel_for_exact_trait = sum(
      primary_gws$GENE_NOVEL_FOR_EXACT_TRAIT %in% TRUE
    ),

    primary_gws_gene_novel_beyond_related_traits = sum(
      primary_gws$GENE_NOVEL_BEYOND_RELATED_TRAITS %in% TRUE
    ),

    primary_gws_hwe_review_flags = sum(
      primary_gws$HWE_REVIEW_FLAG %in% TRUE
    ),

    lead_method = clump_result$method,
    strict_catalog_rows = nrow(strict_catalog),
    related_catalog_rows = nrow(related_catalog)
  )

  SUMMARY_LIST[[phenotype_code]] <- summary_row

  rm(
    d,
    suggestive,
    gws,
    primary_leads,
    primary_gws,
    trait_novel_leads,
    isolated_signals,
    strict_catalog,
    related_catalog,
    strict_aggregated,
    related_aggregated
  )

  invisible(gc())
}

# Combine and write outputs

summary_dt <- rbindlist(SUMMARY_LIST, fill = TRUE)
suggestive_dt <- rbindlist(SUGGESTIVE_LIST, fill = TRUE)
gws_dt <- rbindlist(GWS_LIST, fill = TRUE)
primary_lead_dt <- rbindlist(PRIMARY_LEAD_LIST, fill = TRUE)
trait_novel_lead_dt <- rbindlist(TRAIT_NOVEL_LEAD_LIST, fill = TRUE)
isolated_dt <- rbindlist(ISOLATED_LIST, fill = TRUE)

if (length(EXACT_DETAIL_LIST)) {
  exact_detail_dt <- rbindlist(
    EXACT_DETAIL_LIST,
    fill = TRUE
  )
} else {
  exact_detail_dt <- data.table(
    KEY = character(),
    PHENOTYPE_CODE = character(),
    PHENOTYPE = character(),
    CHROM = character(),
    POS = integer(),
    ID = character(),
    REF = character(),
    ALT = character(),
    PVAL = numeric(),
    GENE_ALL = character(),
    SNPS = character(),
    CURRENT_RSID = character(),
    DISEASE_TRAIT = character(),
    MAPPED_TRAIT = character(),
    MAPPED_TRAIT_URI = character(),
    REPORTED_GENES = character(),
    MAPPED_GENE = character(),
    PUBMEDID = character(),
    STUDY_ACCESSION = character(),
    CATALOG_P = numeric(),
    PUBLICATION_DATE = character(),
    MATCH_SCOPE = character()
  )
}

setorder(summary_dt, analysis_type, phenotype_code)

if (nrow(suggestive_dt)) {
  setorder(suggestive_dt, PHENOTYPE_CODE, PVAL)
}

if (nrow(gws_dt)) {
  setorder(gws_dt, PHENOTYPE_CODE, PVAL)
}

if (nrow(primary_lead_dt)) {
  setorder(primary_lead_dt, PHENOTYPE_CODE, PVAL)
}

if (nrow(trait_novel_lead_dt)) {
  setorder(
    trait_novel_lead_dt,
    PHENOTYPE_CODE,
    PVAL
  )
}

if (nrow(isolated_dt)) {
  setorder(isolated_dt, PHENOTYPE_CODE, PVAL)
}

fwrite(
  summary_dt,
  file.path(OUTDIR, "01_phenotype_summary.tsv"),
  sep = "\t",
  na = ""
)

fwrite(
  primary_lead_dt,
  file.path(
    OUTDIR,
    "02_primary_supported_lead_associations.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  trait_novel_lead_dt,
  file.path(
    OUTDIR,
    "03_candidate_trait_novel_supported_leads.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  isolated_dt,
  file.path(
    OUTDIR,
    "04_isolated_signals_for_review.tsv"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  gws_dt,
  file.path(
    OUTDIR,
    "05_all_gws_variants.tsv.gz"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  suggestive_dt,
  file.path(
    OUTDIR,
    "06_all_suggestive_variants.tsv.gz"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  exact_detail_dt,
  file.path(
    OUTDIR,
    "07_exact_catalog_match_details.tsv.gz"
  ),
  sep = "\t",
  na = ""
)

fwrite(
  trait_map,
  file.path(
    OUTDIR,
    "08_trait_map_used.tsv"
  ),
  sep = "\t",
  na = ""
)

parameters <- data.table(
  parameter = c(
    "Script_version",
    "Catalog_file",
    "Trait_map_file",
    "P_GWS",
    "P_SUGGESTIVE",
    "Catalog_locus_window_kb",
    "Support_p_threshold",
    "Support_windows_kb",
    "Primary_support_window_kb",
    "Minimum_supporting_positions",
    "Filter_isolated_for_primary",
    "Run_PLINK_clump",
    "PLINK_prefix",
    "Clump_r2",
    "Clump_kb",
    "Catalog_read_strategy",
    "Primary_novelty_definition",
    "Conservative_novelty_definition",
    "Continuous_effect_scale",
    "Binary_effect_scale",
    "HWE_review_threshold"
  ),

  value = c(
    "6.0",
    CATALOG_FILE,
    TRAIT_MAP_FILE,
    P_GWS,
    P_SUGGESTIVE,
    CATALOG_LOCUS_WINDOW_KB,
    SUPPORT_P,
    paste(SUPPORT_WINDOWS_KB, collapse = ","),
    PRIMARY_SUPPORT_WINDOW_KB,
    MIN_SUPPORTING_POSITIONS,
    FILTER_ISOLATED_FOR_PRIMARY,
    RUN_PLINK_CLUMP,
    PLINK_PREFIX,
    CLUMP_R2,
    CLUMP_KB,
    "Read once, retained in memory",
    "No strict same-phenotype Catalog association within physical window",
    "No same-or-related phenotype Catalog association within physical window",
    "BETA/L95/U95 used directly",
    "OR/L95/U95 used directly",
    HWE_REVIEW_P
  )
)

fwrite(
  parameters,
  file.path(
    OUTDIR,
    "00_analysis_parameters.tsv"
  ),
  sep = "\t"
)

# Concise Excel workbook

if (requireNamespace("openxlsx", quietly = TRUE)) {
  workbook <- openxlsx::createWorkbook()

  add_sheet <- function(
    sheet_name,
    data,
    freeze_first_row = TRUE
  ) {
    openxlsx::addWorksheet(workbook, sheet_name)

    openxlsx::writeDataTable(
      workbook,
      sheet_name,
      data,
      tableStyle = "TableStyleMedium2"
    )

    if (freeze_first_row) {
      openxlsx::freezePane(
        workbook,
        sheet_name,
        firstRow = TRUE
      )
    }
  }

  add_sheet(
    "Phenotype_summary",
    summary_dt
  )

  add_sheet(
    "Primary_supported_leads",
    primary_lead_dt
  )

  add_sheet(
    "Candidate_trait_novel",
    trait_novel_lead_dt
  )

  add_sheet(
    "Isolated_signal_review",
    isolated_dt
  )

  add_sheet(
    "Trait_map",
    trait_map
  )

  add_sheet(
    "Parameters",
    parameters
  )

  openxlsx::saveWorkbook(
    workbook,
    file.path(
      OUTDIR,
      "Supplementary_GWAS_trait_specific_novelty.xlsx"
    ),
    overwrite = TRUE
  )

} else {
  message(
    "openxlsx not installed; TSV outputs were created. ",
    "Install with install.packages('openxlsx') for Excel."
  )
}

message("\nFinished: ", normalizePath(OUTDIR))

message(
  "Primary phenotype summary: ",
  file.path(OUTDIR, "01_phenotype_summary.tsv")
)

message(
  "Primary supported lead table: ",
  file.path(
    OUTDIR,
    "02_primary_supported_lead_associations.tsv"
  )
)

message(
  "Candidate exact-trait novel leads: ",
  file.path(
    OUTDIR,
    "03_candidate_trait_novel_supported_leads.tsv"
  )
)

message(
  "Isolated signals retained for review: ",
  file.path(
    OUTDIR,
    "04_isolated_signals_for_review.tsv"
  )
)

message(
  "\nInterpretation: candidate exact-trait novelty means that no GWAS Catalog ",
  "association for the strict target phenotype was found within +/-",
  CATALOG_LOCUS_WINDOW_KB,
  " kb. Signals reported only for related or other traits remain candidate ",
  "novel associations for the exact target phenotype."
)

message(
  "Regional support filter: at least ",
  MIN_SUPPORTING_POSITIONS,
  " other distinct P<=",
  format(SUPPORT_P, scientific = TRUE),
  " position(s) within +/-",
  PRIMARY_SUPPORT_WINDOW_KB,
  " kb."
)

message(
  "The physical Catalog window and regional-support filter are preliminary. ",
  "Use LD refinement and variant-level QC before a definitive novelty claim."
)
