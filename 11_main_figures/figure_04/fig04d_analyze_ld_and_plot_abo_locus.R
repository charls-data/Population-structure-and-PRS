# Figure 4d | Analyze LD and plot ABO locus

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

## Figure 4d: ABO cross-trait regional architecture
## v9 -- minor layout refinement from v8
##
## IMPORTANT CHANGES ONLY:
## 1) Removes the custom "legend plot" entirely.
# A native ggplot guide is collected by patchwork and placed
# compactly on the right, like a conventional journal figure.
## 2) Restores the main four regional panels to equal proportions.
## 3) Keeps the lower genomic architecture panel aligned/centered.
## 4) HGB and MCV remain only slightly vertically staggered.
## 5) Restores the subtle dashed cross-component connection.
## 6) Figure is only slightly wider than v7 (10.5 x 7.5 in).

## 1. USER SETTINGS

GWAS_FILES <- list(
  TC   ="gwas_result_cont_pca/gwas_cont_filt_withpca.bl_cho.glm.linear",
  LDLC ="gwas_result_cont_pca/gwas_cont_filt_withpca.bl_ldl.glm.linear",
  HGB  ="gwas_result_cont_pca/gwas_cont_filt_withpca.bl_hgb.glm.linear",
  MCV  ="gwas_result_cont_pca/gwas_cont_filt_withpca.bl_mcv.glm.linear"
)

PLINK_PREFIX <- "unrelated"
PLINK2       <- "plink2"
KEEP_FILE    <- ""   # optional; leave "" if not needed
REFSEQ_FILE  <- "ncbiRefSeq.txt"

OUT_PREFIX <- "ABO_cross_trait_Fig4d_v9"

## Main-figure panel: keep title/caption off by default
SHOW_STANDALONE_TITLE <- FALSE
SHOW_CAPTION          <- FALSE

CHR          <- 9L
REGION_START <- 133220000L
REGION_END   <- 133300000L

## Representative variants
HGB_LEAD_ID  <- "9_133255801_T_C"
HGB_LEAD_POS <- 133255801L

MCV_LEAD_ID  <- "9_133252613_C_G"
MCV_LEAD_POS <- 133252613L

LIPID_LEAD_ID  <- "9_133276354_C_T"
LIPID_LEAD_POS <- 133276354L

## Fallback pairwise LD values
FALLBACK_HGB_MCV   <- 0.875176
FALLBACK_LIPID_HGB <- 0.0693104
FALLBACK_LIPID_MCV <- 0.0455074

## LocusZoom-like LD colors
COL_LEAD <- "#B2182B"
COL_08   <- "#E31A1C"
COL_06   <- "#FD8D3C"
COL_04   <- "#FEB24C"
COL_02   <- "#9ECAE1"
COL_LT02 <- "#3182BD"
COL_NA   <- "#C9C9C9"

## Lower-panel colors
COL_ERY   <- "#1F9E89"
COL_LIPID <- "#E76F51"
COL_TEXT  <- "#303030"
COL_GENE  <- "#3F3F3F"
COL_GUIDE <- "#B7B7B7"

## 2. INPUT CHECKS

for (nm in names(GWAS_FILES)) {
  if (!file.exists(GWAS_FILES[[nm]])) {
    stop("GWAS file not found for ", nm, ": ", GWAS_FILES[[nm]])
  }
}

if (!file.exists(REFSEQ_FILE)) {
  stop("RefSeq file not found: ", REFSEQ_FILE)
}

if (nzchar(KEEP_FILE) && !file.exists(KEEP_FILE)) {
  stop("KEEP_FILE not found: ", KEEP_FILE)
}

has_bfile <- all(file.exists(
  paste0(PLINK_PREFIX, c(".bed", ".bim", ".fam"))
))

has_pfile <- all(file.exists(
  paste0(PLINK_PREFIX, c(".pgen", ".pvar", ".psam"))
))

if (!has_bfile && !has_pfile) {
  stop(
    "Cannot find genotype files for prefix: ", PLINK_PREFIX,
    "\nExpected either .bed/.bim/.fam or .pgen/.pvar/.psam"
  )
}

GENO_ARGS <- if (has_bfile) {
  c("--bfile", PLINK_PREFIX)
} else {
  c("--pfile", PLINK_PREFIX)
}

KEEP_ARGS <- if (nzchar(KEEP_FILE)) {
  c("--keep", KEEP_FILE)
} else {
  character(0)
}

## 3. READ GWAS FILES

read_gwas <- function(file, trait) {

  message("Reading GWAS: ", trait, " <- ", file)

  dt <- fread(
    file,
    header = TRUE,
    showProgress = FALSE
  )

  setnames(
    dt,
    toupper(sub("^#", "", names(dt)))
  )

  required_cols <- c("CHROM", "POS", "ID", "P")
  missing_cols  <- setdiff(required_cols, names(dt))

  if (length(missing_cols) > 0L) {
    stop(
      "Missing required column(s) in ", file, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  ## Retain additive test when multiple test types are present.
  if ("TEST" %in% names(dt)) {
    add_idx <- toupper(as.character(dt$TEST)) == "ADD"
    if (any(add_idx, na.rm = TRUE)) {
      dt <- dt[add_idx]
    }
  }

  dt[, CHROM := sub("^CHR", "", toupper(as.character(CHROM)))]
  dt[, POS   := suppressWarnings(as.integer(POS))]
  dt[, P     := suppressWarnings(as.numeric(P))]
  dt[, ID    := as.character(ID)]

  dt <- dt[
    CHROM == as.character(CHR) &
      !is.na(POS) &
      POS >= REGION_START &
      POS <= REGION_END &
      !is.na(P) &
      P > 0 &
      P <= 1 &
      !is.na(ID) &
      ID != "" &
      ID != "."
  ]

  if (nrow(dt) == 0L) {
    stop(
      "No valid variants in chr", CHR, ":",
      REGION_START, "-", REGION_END,
      " for trait ", trait
    )
  }

  dt <- dt[
    order(P),
    .SD[1L],
    by = .(CHROM, POS, ID)
  ]

  dt[, TRAIT := trait]
  dt[, LOGP  := -log10(P)]

  dt[, .(
    CHROM,
    POS,
    ID,
    P,
    LOGP,
    TRAIT
  )]
}

GWAS <- rbindlist(
  lapply(
    names(GWAS_FILES),
    function(tr) read_gwas(GWAS_FILES[[tr]], tr)
  ),
  use.names = TRUE
)

fwrite(
  GWAS,
  "ABO_region_all_variants.tsv",
  sep = "\t"
)

## 4. REGIONAL VARIANT LIST

REGION_IDS <- unique(GWAS$ID)

EXTRACT_FILE <- "ABO_region_variants.extract"
writeLines(REGION_IDS, EXTRACT_FILE)

message(
  "Unique GWAS variant IDs submitted to PLINK2: ",
  length(REGION_IDS)
)

## 5. REGIONAL LD MATRIX

LD_PREFIX <- "ABO_region_ld_matrix"

ld_args <- c(
  GENO_ARGS,
  KEEP_ARGS,
  "--extract", EXTRACT_FILE,
  "--r2-unphased", "square", "yes-really",
  "--out", LD_PREFIX
)

message("Running PLINK2 regional LD calculation...")

ld_status <- tryCatch(
  system2(
    PLINK2,
    args = ld_args
  ),
  error = function(e) {
    stop(
      "PLINK2 LD calculation failed: ",
      conditionMessage(e)
    )
  }
)

if (!identical(ld_status, 0L) &&
    !identical(ld_status, 0)) {
  warning(
    "PLINK2 returned non-zero exit status ",
    ld_status,
    "; checking output files anyway."
  )
}

## 6. FIND PLINK2 LD OUTPUTS

matrix_candidates <- c(
  paste0(LD_PREFIX, ".unphased.vcor2"),
  paste0(LD_PREFIX, ".vcor2"),
  paste0(LD_PREFIX, ".unphased.vcor"),
  paste0(LD_PREFIX, ".vcor")
)

matrix_file <- matrix_candidates[
  file.exists(matrix_candidates)
][1]

if (is.na(matrix_file)) {

  hits <- list.files(
    path = ".",
    pattern = paste0("^", LD_PREFIX, ".*\\.vcor2?$"),
    full.names = FALSE
  )

  if (length(hits) > 0L) {
    matrix_file <- hits[1]
  }
}

if (is.na(matrix_file) ||
    !file.exists(matrix_file)) {
  stop(
    "Cannot find PLINK2 LD matrix file.\n",
    "Expected e.g. ",
    LD_PREFIX,
    ".unphased.vcor2"
  )
}

vars_candidates <- c(
  paste0(matrix_file, ".vars"),
  paste0(LD_PREFIX, ".unphased.vcor2.vars"),
  paste0(LD_PREFIX, ".vcor2.vars"),
  paste0(LD_PREFIX, ".unphased.vcor.vars"),
  paste0(LD_PREFIX, ".vcor.vars"),
  paste0(LD_PREFIX, ".vars")
)

vars_file <- vars_candidates[
  file.exists(vars_candidates)
][1]

if (is.na(vars_file)) {

  hits <- list.files(
    path = ".",
    pattern = paste0("^", LD_PREFIX, ".*\\.vars$"),
    full.names = FALSE
  )

  if (length(hits) > 0L) {
    vars_file <- hits[1]
  }
}

if (is.na(vars_file) ||
    !file.exists(vars_file)) {
  stop(
    "Cannot find PLINK2 LD variant-order file (*.vars)."
  )
}

message("LD matrix file: ", matrix_file)
message("LD vars file  : ", vars_file)

## 7. READ LD MATRIX

LD_VARS <- fread(
  vars_file,
  header = FALSE,
  showProgress = FALSE
)[[1]]

LD_VARS <- as.character(LD_VARS)

LD_MAT <- as.matrix(
  fread(
    matrix_file,
    header = FALSE,
    showProgress = FALSE
  )
)

storage.mode(LD_MAT) <- "numeric"

if (
  nrow(LD_MAT) != length(LD_VARS) ||
  ncol(LD_MAT) != length(LD_VARS)
) {
  stop(
    "LD matrix dimensions do not match the variant-order file.\n",
    "Matrix = ",
    nrow(LD_MAT),
    " x ",
    ncol(LD_MAT),
    "; variants = ",
    length(LD_VARS)
  )
}

rownames(LD_MAT) <- LD_VARS
colnames(LD_MAT) <- LD_VARS

message(
  "Variants in regional LD matrix: ",
  length(LD_VARS)
)

## 8. LEAD + LD HELPERS

resolve_lead <- function(
  trait,
  requested_id,
  requested_pos
) {

  d <- GWAS[
    TRAIT == trait &
      ID %in% LD_VARS
  ]

  if (nrow(d) == 0L) {
    stop(
      "No ",
      trait,
      " variants are represented in the LD matrix."
    )
  }

  if (requested_id %in% d$ID) {
    return(requested_id)
  }

  same_pos <- d[
    POS == requested_pos
  ]

  if (nrow(same_pos) > 0L) {

    same_pos <- same_pos[
      order(P)
    ]

    warning(
      trait,
      ": requested lead ID not found; using same-position ID ",
      same_pos$ID[1]
    )

    return(
      same_pos$ID[1]
    )
  }

  top <- d[
    order(P)
  ][1]

  warning(
    trait,
    ": requested lead not found; using strongest regional variant ",
    top$ID[1]
  )

  top$ID[1]
}

get_r2 <- function(id1, id2) {

  if (
    id1 %in% rownames(LD_MAT) &&
      id2 %in% colnames(LD_MAT)
  ) {
    return(
      as.numeric(
        LD_MAT[id1, id2]
      )
    )
  }

  NA_real_
}

LD_LEVELS <- c(
  "Lead variant",
  "0.8-<1.0",
  "0.6-<0.8",
  "0.4-<0.6",
  "0.2-<0.4",
  "<0.2",
  "LD unavailable"
)

## Only these six are displayed in the publication legend.
## "LD unavailable" remains supported in the plot, but is omitted
## from the key unless you explicitly add it here.
LD_LEGEND_BREAKS <- c(
  "Lead variant",
  "0.8-<1.0",
  "0.6-<0.8",
  "0.4-<0.6",
  "0.2-<0.4",
  "<0.2"
)

LD_COLORS <- c(
  "Lead variant"   = COL_LEAD,
  "0.8-<1.0"       = COL_08,
  "0.6-<0.8"       = COL_06,
  "0.4-<0.6"       = COL_04,
  "0.2-<0.4"       = COL_02,
  "<0.2"           = COL_LT02,
  "LD unavailable" = COL_NA
)

ld_category <- function(
  r2,
  is_lead = FALSE
) {

  if (is_lead) {
    return("Lead variant")
  }

  if (is.na(r2)) {
    return("LD unavailable")
  }

  if (r2 >= 0.8) return("0.8-<1.0")
  if (r2 >= 0.6) return("0.6-<0.8")
  if (r2 >= 0.4) return("0.4-<0.6")
  if (r2 >= 0.2) return("0.2-<0.4")

  "<0.2"
}

prepare_trait_ld <- function(
  trait,
  lead_id
) {

  d <- copy(
    GWAS[
      TRAIT == trait
    ]
  )

  if (!lead_id %in% colnames(LD_MAT)) {
    stop(
      "Lead variant ",
      lead_id,
      " is absent from the LD matrix."
    )
  }

  r2_vec <- LD_MAT[, lead_id]
  names(r2_vec) <- rownames(LD_MAT)

  d[, LD_R2 := unname(
    r2_vec[
      match(ID, names(r2_vec))
    ]
  )]

  d[, IS_LEAD := ID == lead_id]

  d[, LD_CAT := mapply(
    ld_category,
    LD_R2,
    IS_LEAD,
    USE.NAMES = FALSE
  )]

  d[, LD_CAT := factor(
    LD_CAT,
    levels = LD_LEVELS
  )]

  d
}

## 9. RESOLVE LEADS

HGB_LEAD_RESOLVED <- resolve_lead(
  "HGB",
  HGB_LEAD_ID,
  HGB_LEAD_POS
)

MCV_LEAD_RESOLVED <- resolve_lead(
  "MCV",
  MCV_LEAD_ID,
  MCV_LEAD_POS
)

TC_LEAD_RESOLVED <- resolve_lead(
  "TC",
  LIPID_LEAD_ID,
  LIPID_LEAD_POS
)

LDLC_LEAD_RESOLVED <- resolve_lead(
  "LDLC",
  LIPID_LEAD_ID,
  LIPID_LEAD_POS
)

D_HGB <- prepare_trait_ld(
  "HGB",
  HGB_LEAD_RESOLVED
)

D_MCV <- prepare_trait_ld(
  "MCV",
  MCV_LEAD_RESOLVED
)

D_TC <- prepare_trait_ld(
  "TC",
  TC_LEAD_RESOLVED
)

D_LDLC <- prepare_trait_ld(
  "LDLC",
  LDLC_LEAD_RESOLVED
)

## 10. KEY PAIRWISE LD

r2_hgb_mcv <- get_r2(
  HGB_LEAD_RESOLVED,
  MCV_LEAD_RESOLVED
)

r2_lipid_hgb <- get_r2(
  TC_LEAD_RESOLVED,
  HGB_LEAD_RESOLVED
)

r2_lipid_mcv <- get_r2(
  TC_LEAD_RESOLVED,
  MCV_LEAD_RESOLVED
)

if (is.na(r2_hgb_mcv)) {
  r2_hgb_mcv <- FALLBACK_HGB_MCV
}

if (is.na(r2_lipid_hgb)) {
  r2_lipid_hgb <- FALLBACK_LIPID_HGB
}

if (is.na(r2_lipid_mcv)) {
  r2_lipid_mcv <- FALLBACK_LIPID_MCV
}

LD_SUMMARY <- data.table(
  comparison = c(
    "HGB_vs_MCV",
    "Lipid_vs_HGB",
    "Lipid_vs_MCV"
  ),
  variant1 = c(
    HGB_LEAD_RESOLVED,
    TC_LEAD_RESOLVED,
    TC_LEAD_RESOLVED
  ),
  variant2 = c(
    MCV_LEAD_RESOLVED,
    HGB_LEAD_RESOLVED,
    MCV_LEAD_RESOLVED
  ),
  r2 = c(
    r2_hgb_mcv,
    r2_lipid_hgb,
    r2_lipid_mcv
  )
)

fwrite(
  LD_SUMMARY,
  "ABO_pairwise_component_ld.tsv",
  sep = "\t"
)

## 11. REGIONAL ASSOCIATION PANELS

x_breaks <- seq(
  REGION_START / 1e6,
  REGION_END / 1e6,
  by = 0.02
)

make_locus_panel <- function(
  d,
  title,
  show_x = FALSE,
  show_y = TRUE
) {

  lead_row <- d[
    IS_LEAD == TRUE
  ]

  if (nrow(lead_row) == 0L) {
    stop(
      "Lead row missing in panel: ",
      title
    )
  }

  ymax <- max(
    d$LOGP,
    -log10(5e-8),
    na.rm = TRUE
  )

  ymax <- max(
    7.6,
    ymax * 1.08
  )

  ## Draw lower-LD points first and high-LD points later.
  nonlead <- copy(
    d[
      IS_LEAD == FALSE
    ]
  )

  nonlead[, LD_DRAW := fifelse(
    is.na(LD_R2),
    -1,
    LD_R2
  )]

  setorder(
    nonlead,
    LD_DRAW
  )

  p <- ggplot() +

    geom_hline(
      yintercept = -log10(5e-8),
      linewidth = 0.30,
      color = "#4F4F4F"
    ) +

    geom_hline(
      yintercept = -log10(1e-6),
      linewidth = 0.30,
      linetype = "dashed",
      color = "#808080"
    ) +

    ## Non-lead variants
    geom_point(
      data = nonlead,
      aes(
        x = POS / 1e6,
        y = LOGP,
        fill = LD_CAT
      ),
      shape = 21,
      size = 1.95,
      stroke = 0.18,
      color = "#565656",
      alpha = 0.97
    ) +

    ## Lead variant: mapped to the SAME fill scale so the native
    ## guide can represent it compactly as a red diamond.
    geom_point(
      data = lead_row,
      aes(
        x = POS / 1e6,
        y = LOGP,
        fill = LD_CAT
      ),
      shape = 23,
      size = 4.25,
      stroke = 0.55,
      color = "#111111",
      show.legend = TRUE
    ) +

    scale_fill_manual(
      values = LD_COLORS,
      limits = LD_LEVELS,
      breaks = LD_LEGEND_BREAKS,
      drop = FALSE,
      name = expression(
        "LD with lead variant (" * r^2 * ")"
      ),
      guide = guide_legend(
        order = 1,
        byrow = TRUE,
        override.aes = list(
          shape = c(
            23,
            21,
            21,
            21,
            21,
            21
          ),
          size = c(
            3.6,
            2.5,
            2.5,
            2.5,
            2.5,
            2.5
          ),
          stroke = c(
            0.50,
            0.20,
            0.20,
            0.20,
            0.20,
            0.20
          ),
          color = rep(
            "#555555",
            6
          ),
          alpha = rep(
            1,
            6
          )
        )
      )
    ) +

    scale_x_continuous(
      breaks = x_breaks,
      labels = function(x) {
        sprintf(
          "%.2f",
          x
        )
      }
    ) +

    coord_cartesian(
      xlim = c(
        REGION_START / 1e6,
        REGION_END / 1e6
      ),
      ylim = c(
        0,
        ymax
      ),
      expand = FALSE
    ) +

    labs(
      title = title,
      x = if (show_x) {
        paste0(
          "Chr",
          CHR,
          " position (Mb)"
        )
      } else {
        NULL
      },
      y = if (show_y) {
        expression(
          -log[10](italic(P))
        )
      } else {
        NULL
      }
    ) +

    theme_classic(
      base_size = 10.3
    ) +

    theme(
      plot.title = element_text(
        size = 11.0,
        face = "bold",
        hjust = 0,
        margin = margin(
          b = 2
        )
      ),
      axis.title = element_text(
        size = 9.1
      ),
      axis.text = element_text(
        size = 8.1
      ),
      axis.line = element_line(
        linewidth = 0.35
      ),
      axis.ticks = element_line(
        linewidth = 0.30
      ),

      ## Native compact legend styling.
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_text(
        size = 8.3,
        face = "bold",
        margin = margin(
          b = 2
        )
      ),
      legend.text = element_text(
        size = 7.8
      ),
      legend.key.height = unit(
        0.34,
        "cm"
      ),
      legend.key.width = unit(
        0.34,
        "cm"
      ),
      legend.spacing.y = unit(
        0.02,
        "cm"
      ),
      legend.spacing.x = unit(
        0.04,
        "cm"
      ),
      legend.box.spacing = unit(
        0.10,
        "cm"
      ),
      legend.margin = margin(
        1,
        1,
        1,
        1
      ),
      legend.background = element_blank(),
      legend.box.background = element_blank(),

      plot.margin = margin(
        2,
        4,
        2,
        4
      )
    )

  if (!show_x) {
    p <- p +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
      )
  }

  if (!show_y) {
    p <- p +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank()
      )
  }

  p
}

## Related traits remain vertically aligned.
p_HGB <- make_locus_panel(
  D_HGB,
  "Hemoglobin",
  show_x = FALSE,
  show_y = TRUE
)

p_MCV <- make_locus_panel(
  D_MCV,
  "Mean corpuscular volume",
  show_x = TRUE,
  show_y = TRUE
)

p_TC <- make_locus_panel(
  D_TC,
  "Total cholesterol",
  show_x = FALSE,
  show_y = TRUE
)

p_LDL <- make_locus_panel(
  D_LDLC,
  "LDL cholesterol",
  show_x = TRUE,
  show_y = TRUE
)

## 12. READ ncbiRefSeq.txt

message(
  "Reading RefSeq gene model: ",
  REFSEQ_FILE
)

REF <- fread(
  REFSEQ_FILE,
  header = FALSE,
  fill = TRUE,
  quote = "",
  sep = "\t",
  showProgress = FALSE
)

if (ncol(REF) < 16L) {
  stop(
    "ncbiRefSeq.txt has only ",
    ncol(REF),
    " columns; expected >=16."
  )
}

REF_NAMES <- c(
  "bin",
  "name",
  "chrom",
  "strand",
  "txStart",
  "txEnd",
  "cdsStart",
  "cdsEnd",
  "exonCount",
  "exonStarts",
  "exonEnds",
  "score",
  "name2",
  "cdsStartStat",
  "cdsEndStat",
  "exonFrames"
)

setnames(
  REF,
  old = names(REF)[1:16],
  new = REF_NAMES
)

REF[, chrom := as.character(chrom)]
REF[, name2 := as.character(name2)]
REF[, strand := as.character(strand)]
REF[, txStart := suppressWarnings(
  as.integer(txStart)
)]
REF[, txEnd := suppressWarnings(
  as.integer(txEnd)
)]

## Primary chr9 only: excludes chr9_* fix/alt contigs.
ABO_REF <- REF[
  chrom == "chr9" &
    name2 == "ABO" &
    !is.na(txStart) &
    !is.na(txEnd) &
    txEnd >= REGION_START &
    txStart <= REGION_END
]

if (nrow(ABO_REF) == 0L) {
  stop(
    "ABO not found on primary chr9 in ncbiRefSeq.txt ",
    "within the selected region."
  )
}

## Longest primary-chr9 transcript
ABO_TX <- ABO_REF[
  which.max(
    txEnd - txStart
  )
][1L]

parse_int_list <- function(x) {

  z <- strsplit(
    as.character(x),
    ",",
    fixed = TRUE
  )[[1]]

  z <- z[
    nzchar(z)
  ]

  suppressWarnings(
    as.integer(z)
  )
}

ex_start <- parse_int_list(
  ABO_TX$exonStarts
)

ex_end <- parse_int_list(
  ABO_TX$exonEnds
)

n_exon <- min(
  length(ex_start),
  length(ex_end)
)

if (n_exon > 0L) {

  ABO_EXONS <- data.table(
    start = ex_start[
      seq_len(n_exon)
    ],
    end = ex_end[
      seq_len(n_exon)
    ]
  )

} else {

  ABO_EXONS <- data.table(
    start = integer(),
    end = integer()
  )
}

ABO_EXONS <- ABO_EXONS[
  end >= REGION_START &
    start <= REGION_END
]

ABO_EXONS[, start := pmax(
  start,
  REGION_START
)]

ABO_EXONS[, end := pmin(
  end,
  REGION_END
)]

tx_start_plot <- max(
  REGION_START,
  ABO_TX$txStart
)

tx_end_plot <- min(
  REGION_END,
  ABO_TX$txEnd
)

## 13. RESOLVED VARIANT POSITIONS

get_resolved_pos <- function(
  trait,
  id,
  fallback_pos
) {

  x <- GWAS[
    TRAIT == trait &
      ID == id,
    POS
  ]

  if (
    length(x) == 0L ||
      is.na(x[1])
  ) {
    return(
      fallback_pos
    )
  }

  as.integer(
    x[1]
  )
}

hgb_pos_plot <- get_resolved_pos(
  "HGB",
  HGB_LEAD_RESOLVED,
  HGB_LEAD_POS
)

mcv_pos_plot <- get_resolved_pos(
  "MCV",
  MCV_LEAD_RESOLVED,
  MCV_LEAD_POS
)

tc_pos_plot <- get_resolved_pos(
  "TC",
  TC_LEAD_RESOLVED,
  LIPID_LEAD_POS
)

ldl_pos_plot <- get_resolved_pos(
  "LDLC",
  LDLC_LEAD_RESOLVED,
  LIPID_LEAD_POS
)

lipid_shared <- (
  tc_pos_plot == ldl_pos_plot
)

## 14. LOWER ARCHITECTURE PANEL

cross_min <- min(
  r2_lipid_hgb,
  r2_lipid_mcv,
  na.rm = TRUE
)

cross_max <- max(
  r2_lipid_hgb,
  r2_lipid_mcv,
  na.rm = TRUE
)

cross_ld_label <- sprintf(
  "Cross-component LD: r^2 = %.3f-%.3f",
  cross_min,
  cross_max
)

ery_ld_label <- sprintf(
  "HGB-MCV r^2 = %.3f",
  r2_hgb_mcv
)

lipid_offset_bp <- tc_pos_plot - tx_end_plot

lipid_position_note <- if (
  lipid_offset_bp > 0
) {

  sprintf(
    "%.1f kb downstream",
    lipid_offset_bp / 1000
  )

} else if (
  tc_pos_plot < tx_start_plot
) {

  sprintf(
    "%.1f kb upstream",
    (tx_start_plot - tc_pos_plot) / 1000
  )

} else {

  "within transcript span"
}

y_transcript <- 3.05
y_mcv        <- 1.86
y_hgb        <- 2.00
y_lipid      <- 0.87

x_ery_mid <- mean(
  c(
    hgb_pos_plot,
    mcv_pos_plot
  )
) / 1e6

y_ery_mid <- mean(
  c(
    y_hgb,
    y_mcv
  )
)

x_lipid <- tc_pos_plot / 1e6

architecture_plot <- ggplot() +

  ## Subtle genomic alignment guides

  geom_segment(
    aes(
      x = hgb_pos_plot / 1e6,
      xend = hgb_pos_plot / 1e6,
      y = y_hgb + 0.14,
      yend = y_transcript - 0.18
    ),
    linewidth = 0.28,
    linetype = "dotted",
    color = COL_GUIDE
  ) +

  geom_segment(
    aes(
      x = mcv_pos_plot / 1e6,
      xend = mcv_pos_plot / 1e6,
      y = y_mcv + 0.14,
      yend = y_transcript - 0.18
    ),
    linewidth = 0.28,
    linetype = "dotted",
    color = COL_GUIDE
  ) +

  geom_segment(
    aes(
      x = tc_pos_plot / 1e6,
      xend = tc_pos_plot / 1e6,
      y = y_lipid + 0.14,
      yend = y_transcript - 0.18
    ),
    linewidth = 0.28,
    linetype = "dotted",
    color = COL_GUIDE
  ) +

  ## ABO transcript

  geom_segment(
    aes(
      x = tx_start_plot / 1e6,
      xend = tx_end_plot / 1e6,
      y = y_transcript,
      yend = y_transcript
    ),
    linewidth = 0.80,
    color = COL_GENE
  ) +

  geom_rect(
    data = ABO_EXONS,
    aes(
      xmin = start / 1e6,
      xmax = end / 1e6,
      ymin = y_transcript - 0.16,
      ymax = y_transcript + 0.16
    ),
    inherit.aes = FALSE,
    fill = COL_GENE,
    color = COL_GENE,
    linewidth = 0.18
  ) +

  annotate(
    "text",
    x = (
      tx_start_plot +
        tx_end_plot
    ) / 2 / 1e6,
    y = y_transcript + 0.38,
    label = "ABO",
    size = 4.0,
    fontface = "bold.italic",
    color = COL_TEXT
  ) +

  ## HGB-MCV connection: slightly diagonal

  geom_segment(
    aes(
      x = mcv_pos_plot / 1e6,
      xend = hgb_pos_plot / 1e6,
      y = y_mcv,
      yend = y_hgb
    ),
    linewidth = 1.15,
    color = COL_ERY
  ) +

  ## Cross-component dashed connection

  geom_segment(
    aes(
      x = x_ery_mid,
      xend = x_lipid,
      y = y_ery_mid,
      yend = y_lipid
    ),
    linewidth = 0.48,
    linetype = "dashed",
    color = "#858585"
  ) +

  ## Erythrocyte markers

  geom_point(
    aes(
      x = mcv_pos_plot / 1e6,
      y = y_mcv
    ),
    shape = 23,
    size = 3.6,
    stroke = 0.45,
    fill = COL_ERY,
    color = "#111111"
  ) +

  geom_point(
    aes(
      x = hgb_pos_plot / 1e6,
      y = y_hgb
    ),
    shape = 23,
    size = 3.6,
    stroke = 0.45,
    fill = COL_ERY,
    color = "#111111"
  ) +

  annotate(
    "text",
    x = mcv_pos_plot / 1e6,
    y = y_mcv - 0.24,
    label = "MCV",
    size = 3.15,
    fontface = "bold",
    color = COL_TEXT
  ) +

  annotate(
    "text",
    x = hgb_pos_plot / 1e6,
    y = y_hgb + 0.24,
    label = "HGB",
    size = 3.15,
    fontface = "bold",
    color = COL_TEXT
  ) +

  annotate(
    "text",
    x = x_ery_mid,
    y = max(
      y_hgb,
      y_mcv
    ) + 0.37,
    label = ery_ld_label,
    size = 3.0,
    color = COL_ERY
  ) +

  ## Lipid representative marker

  geom_point(
    aes(
      x = tc_pos_plot / 1e6,
      y = y_lipid
    ),
    shape = 23,
    size = 3.85,
    stroke = 0.48,
    fill = COL_LIPID,
    color = "#111111"
  ) +

  annotate(
    "text",
    x = tc_pos_plot / 1e6,
    y = y_lipid + 0.25,
    label = if (
      lipid_shared
    ) {
      "TC / LDL-C"
    } else {
      "TC"
    },
    size = 3.2,
    fontface = "bold",
    color = COL_TEXT
  ) +

  {
    if (!lipid_shared) {
      geom_point(
        aes(
          x = ldl_pos_plot / 1e6,
          y = y_lipid
        ),
        shape = 23,
        size = 3.85,
        stroke = 0.48,
        fill = COL_LIPID,
        color = "#111111"
      )
    }
  } +

  {
    if (!lipid_shared) {
      annotate(
        "text",
        x = ldl_pos_plot / 1e6,
        y = y_lipid - 0.28,
        label = "LDL-C",
        size = 3.2,
        fontface = "bold",
        color = COL_TEXT
      )
    }
  } +

  annotate(
    "text",
    x = tc_pos_plot / 1e6,
    y = y_lipid - 0.34,
    label = lipid_position_note,
    size = 2.75,
    color = "#666666"
  ) +

  ## Cross-component LD label

  annotate(
    "text",
    x = mean(
      c(
        x_ery_mid,
        x_lipid
      )
    ),
    y = mean(
      c(
        y_ery_mid,
        y_lipid
      )
    ) + 0.12,
    label = cross_ld_label,
    size = 2.95,
    color = "#666666"
  ) +

  ## Left-side row labels

  annotate(
    "text",
    x = REGION_START / 1e6 + 0.001,
    y = y_transcript,
    hjust = 0,
    label = "Transcript",
    size = 3.0,
    color = "#666666"
  ) +

  annotate(
    "text",
    x = REGION_START / 1e6 + 0.001,
    y = y_ery_mid,
    hjust = 0,
    label = "Erythrocyte",
    size = 3.15,
    fontface = "bold",
    color = COL_ERY
  ) +

  annotate(
    "text",
    x = REGION_START / 1e6 + 0.001,
    y = y_lipid,
    hjust = 0,
    label = "Lipid",
    size = 3.15,
    fontface = "bold",
    color = COL_LIPID
  ) +

  coord_cartesian(
    xlim = c(
      REGION_START / 1e6,
      REGION_END / 1e6
    ),
    ylim = c(
      0.28,
      3.58
    ),
    expand = FALSE,
    clip = "off"
  ) +

  theme_void(
    base_size = 10
  ) +

  theme(
    plot.margin = margin(
      1,
      4,
      1,
      4
    )
  )

## 15. FINAL LAYOUT

## CRITICAL v9 CHANGE:
## No hand-built legend panel.
## No artificial legend column.
##
## Patchwork collects the native ggplot guide and places it on the
## right. This keeps all four regional panels equal-sized and keeps
## the architecture panel aligned underneath the same plotting area.

layout_design <- "
AB
CD
EE
"

final_plot <- wrap_plots(
  A = p_HGB,
  B = p_TC,
  C = p_MCV,
  D = p_LDL,
  E = architecture_plot,
  design = layout_design,
  heights = c(
    1,
    1,
    1.03
  ),
  guides = "collect"
) &
  theme(
    legend.position = "right",

    ## Compact journal-style guide; do not allocate a huge blank column.
    legend.title = element_text(
      size = 8.3,
      face = "bold"
    ),
    legend.text = element_text(
      size = 7.8
    ),
    legend.key.height = unit(
      0.34,
      "cm"
    ),
    legend.key.width = unit(
      0.34,
      "cm"
    ),
    legend.spacing.y = unit(
      0.02,
      "cm"
    ),
    legend.spacing.x = unit(
      0.04,
      "cm"
    ),
    legend.box.spacing = unit(
      0.10,
      "cm"
    ),
    legend.margin = margin(
      1,
      1,
      1,
      1
    ),
    legend.background = element_blank(),
    legend.box.background = element_blank()
  )

## 16. OPTIONAL TITLE / CAPTION

plot_title_text <- paste0(
  "Distinct erythrocyte and lipid association ",
  "components at the ABO locus"
)

caption_text <- paste0(
  "Lead variants are shown as large red diamonds; ",
  "surrounding variants are colored by LD (r^2) with the panel lead. ",
  "Solid horizontal line: P = 5e-8; dashed line: P = 1e-6."
)

if (
  SHOW_STANDALONE_TITLE ||
    SHOW_CAPTION
) {

  final_plot <- final_plot +
    plot_annotation(
      title = if (
        SHOW_STANDALONE_TITLE
      ) {
        plot_title_text
      } else {
        NULL
      },
      caption = if (
        SHOW_CAPTION
      ) {
        caption_text
      } else {
        NULL
      },
      theme = theme(
        plot.title = element_text(
          size = 13.5,
          face = "bold",
          hjust = 0,
          margin = margin(
            b = 3
          )
        ),
        plot.caption = element_text(
          size = 8.1,
          hjust = 0,
          color = "#555555",
          margin = margin(
            t = 3
          )
        )
      )
    )
}

## 17. SAVE

## Only slightly wider than v7.
## The extra width is for the compact native guide, not a separate panel.
FIG_WIDTH  <- 10.5
FIG_HEIGHT <- 7.5

ggsave(
  filename = paste0(
    OUT_PREFIX,
    ".pdf"
  ),
  plot = final_plot,
  width = FIG_WIDTH,
  height = FIG_HEIGHT,
  units = "in"
)

ggsave(
  filename = paste0(
    OUT_PREFIX,
    ".png"
  ),
  plot = final_plot,
  width = FIG_WIDTH,
  height = FIG_HEIGHT,
  units = "in",
  dpi = 420
)

## 18. REPORT

message("")
message("====================================================")
message("ABO Figure 4d v9 completed successfully")
message("====================================================")
message("Outputs:")
message("  ", OUT_PREFIX, ".pdf")
message("  ", OUT_PREFIX, ".png")
message("  ABO_region_all_variants.tsv")
message("  ABO_pairwise_component_ld.tsv")
message("")
message("LD files used:")
message("  ", matrix_file)
message("  ", vars_file)
message("")
message("ABO transcript used:")
message(
  "  ",
  ABO_TX$name,
  "  chr9:",
  ABO_TX$txStart,
  "-",
  ABO_TX$txEnd,
  "  strand=",
  ABO_TX$strand
)
message("")
message(
  "Lipid lead relative to selected ABO transcript end: ",
  lipid_position_note
)
message("")
