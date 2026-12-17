# Export ABO association and LD tables

# CHARLS Figure 4d source data export, derived from fig04d_analyze_ld_and_plot_abo_locus.R
# Does NOT rerun GWAS or PLINK2; uses files emitted by the original plotting run.
# Run in the same working directory as the original plotting script:
#   Rscript 04_export_abo_association_and_ld_tables.R

suppressPackageStartupMessages(library(data.table))

# USER SETTINGS
INPUT_DIR   <- "."  # directory containing the original ABO outputs
OUTPUT_DIR  <- file.path(INPUT_DIR, "Figure4d_SourceData")
REGION_FILE <- file.path(INPUT_DIR, "ABO_region_all_variants.tsv")
LD_PREFIX   <- file.path(INPUT_DIR, "ABO_region_ld_matrix")
PAIR_FILE   <- file.path(INPUT_DIR, "ABO_pairwise_component_ld.tsv")
REFSEQ_FILE <- file.path(INPUT_DIR, "ncbiRefSeq.txt")

CHR          <- "9"
REGION_START <- 133220000L
REGION_END   <- 133300000L

# Exact representative variants specified in fig04d_analyze_ld_and_plot_abo_locus.R.
REQUESTED <- data.table(
  TRAIT = c("HGB", "MCV", "TC", "LDLC"),
  trait_display = c("Hemoglobin", "Mean corpuscular volume", "Total cholesterol", "LDL cholesterol"),
  requested_lead_id = c("9_133255801_T_C", "9_133252613_C_G", "9_133276354_C_T", "9_133276354_C_T"),
  requested_lead_pos = c(133255801L, 133252613L, 133276354L, 133276354L)
)
FALLBACK <- c(HGB_vs_MCV = 0.875176,
              Lipid_vs_HGB = 0.0693104,
              Lipid_vs_MCV = 0.0455074)

# INPUT CHECKS
for (f in c(REGION_FILE, REFSEQ_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f, "\nRun the original v9 plot or fix INPUT_DIR.")
}

find_ld_file <- function(prefix) {
  candidates <- paste0(prefix, c(".unphased.vcor2", ".vcor2", ".unphased.vcor", ".vcor"))
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates)) return(candidates[1L])
  hits <- list.files(dirname(prefix), pattern = paste0("^", basename(prefix), ".*\\.vcor2?$"), full.names = TRUE)
  if (!length(hits)) stop("Cannot find PLINK2 LD matrix (", prefix, "*.vcor2).\n",
                          "The original plotting code produced it; supply that file and the .vars file.")
  hits[1L]
}
ld_file <- find_ld_file(LD_PREFIX)
var_candidates <- c(paste0(ld_file, ".vars"), paste0(LD_PREFIX, c(".unphased.vcor2.vars", ".vcor2.vars", ".unphased.vcor.vars", ".vcor.vars", ".vars")))
var_candidates <- var_candidates[file.exists(var_candidates)]
if (!length(var_candidates)) stop("Cannot find the matching LD variant-order file (.vars).")
vars_file <- var_candidates[1L]
message("GWAS input: ", REGION_FILE)
message("LD matrix : ", ld_file)
message("LD order  : ", vars_file)

# READ ORIGINAL PLOT DATA
GWAS <- fread(REGION_FILE, showProgress = FALSE)
req <- c("CHROM", "POS", "ID", "P", "LOGP", "TRAIT")
if (!all(req %in% names(GWAS))) stop("Regional file missing: ", paste(setdiff(req, names(GWAS)), collapse = ", "))
GWAS[, `:=`(CHROM = as.character(CHROM), POS = as.integer(POS),
            ID = as.character(ID), P = as.numeric(P), LOGP = as.numeric(LOGP),
            TRAIT = as.character(TRAIT))]
if (anyNA(GWAS[, ..req])) stop("Regional file contains missing data; inspect before exporting.")
if (any(GWAS$CHROM != CHR | GWAS$POS < REGION_START | GWAS$POS > REGION_END)) {
  stop("GWAS contains variants outside the region hard-coded in v9.")
}
if (any(GWAS$P <= 0 | GWAS$P > 1)) stop("Invalid P values found.")
if (!setequal(unique(GWAS$TRAIT), REQUESTED$TRAIT)) stop("Unexpected/missing traits in ABO_region_all_variants.tsv.")
if (anyDuplicated(GWAS, by = c("TRAIT", "CHROM", "POS", "ID"))) stop("Duplicate plot points found; verify input version.")
if (any(abs(GWAS$LOGP + log10(GWAS$P)) > 1e-6)) {
  stop("LOGP and P in the saved GWAS file disagree; check the plotting input.")
}

LD_VARS <- as.character(fread(vars_file, header = FALSE, showProgress = FALSE)[[1L]])
if (anyDuplicated(LD_VARS)) stop("Duplicate IDs in LD .vars file.")
LD_MAT <- as.matrix(fread(ld_file, header = FALSE, showProgress = FALSE))
storage.mode(LD_MAT) <- "numeric"
if (nrow(LD_MAT) != length(LD_VARS) || ncol(LD_MAT) != length(LD_VARS)) {
  stop("LD matrix dimensions do not match the associated .vars file.")
}
rownames(LD_MAT) <- LD_VARS
colnames(LD_MAT) <- LD_VARS

## These match the original v9 `resolve_lead()` and `ld_category()` exactly.
resolve_lead <- function(trait, requested_id, requested_pos) {
  d <- GWAS[TRAIT == trait & ID %in% LD_VARS]
  if (!nrow(d)) stop("No ", trait, " GWAS variant is represented in the LD matrix.")
  if (requested_id %in% d$ID) return(list(id = requested_id, method = "requested_id"))
  same_pos <- d[POS == requested_pos][order(P)]
  if (nrow(same_pos)) {
    warning(trait, ": requested lead missing; using same-position ID: ", same_pos$ID[1L])
    return(list(id = same_pos$ID[1L], method = "same_position_fallback"))
  }
  best <- d[order(P)][1L]
  warning(trait, ": requested lead missing; using strongest regional variant: ", best$ID)
  list(id = best$ID, method = "strongest_variant_fallback")
}
ld_category <- function(r2, is_lead) {
  if (is_lead) return("Lead variant")
  if (is.na(r2)) return("LD unavailable")
  if (r2 >= 0.8) return("0.8-<1.0")
  if (r2 >= 0.6) return("0.6-<0.8")
  if (r2 >= 0.4) return("0.4-<0.6")
  if (r2 >= 0.2) return("0.2-<0.4")
  "<0.2"
}
get_r2 <- function(a, b) {
  if (a %in% LD_VARS && b %in% LD_VARS) as.numeric(LD_MAT[a, b]) else NA_real_
}

PLOT_POINTS <- vector("list", nrow(REQUESTED))
LEAD_DATA <- vector("list", nrow(REQUESTED))
for (i in seq_len(nrow(REQUESTED))) {
  cfg <- REQUESTED[i]
  resolved <- resolve_lead(cfg$TRAIT, cfg$requested_lead_id, cfg$requested_lead_pos)
  lead_id <- resolved$id
  d <- copy(GWAS[TRAIT == cfg$TRAIT])
  d[, LD_R2 := as.numeric(LD_MAT[match(ID, LD_VARS), match(lead_id, LD_VARS)])]
  d[, IS_LEAD := ID == lead_id]
  if (sum(d$IS_LEAD) != 1L) stop("The selected lead is missing or duplicated for ", cfg$TRAIT)
  d[, LD_CATEGORY := mapply(ld_category, LD_R2, IS_LEAD, USE.NAMES = FALSE)]
  d[, `:=`(trait_display = cfg$trait_display,
           lead_variant_id = lead_id,
           position_mb = POS / 1e6,
           genome_wide_significant = P < 5e-8,
           suggestive_threshold = P < 1e-6)]
  setcolorder(d, c("TRAIT", "trait_display", "CHROM", "POS", "position_mb", "ID", "P", "LOGP",
                   "lead_variant_id", "LD_R2", "LD_CATEGORY", "IS_LEAD", "genome_wide_significant", "suggestive_threshold"))
  PLOT_POINTS[[i]] <- d
  lr <- d[IS_LEAD == TRUE]
  LEAD_DATA[[i]] <- data.table(
    TRAIT = cfg$TRAIT, trait_display = cfg$trait_display,
    requested_lead_id = cfg$requested_lead_id,
    resolved_lead_id = lead_id, lead_selection = resolved$method,
    CHROM = lr$CHROM, POS = lr$POS,
    P = lr$P, LOGP = lr$LOGP,
    region_n_points = nrow(d), missing_r2_points = sum(is.na(d$LD_R2))
  )
}
POINTS <- rbindlist(PLOT_POINTS, use.names = TRUE)
LEADS <- rbindlist(LEAD_DATA, use.names = TRUE)

# THREE LABELLED COMPONENT LD VALUES
get_lead <- function(trait) LEADS[TRAIT == trait, resolved_lead_id][1L]
PAIR_SPEC <- data.table(
  comparison = c("HGB_vs_MCV", "Lipid_vs_HGB", "Lipid_vs_MCV"),
  trait1 = c("HGB", "TC", "TC"), trait2 = c("MCV", "HGB", "MCV")
)
PAIRS <- copy(PAIR_SPEC)
PAIRS[, `:=`(variant1 = vapply(trait1, get_lead, character(1)),
            variant2 = vapply(trait2, get_lead, character(1)))]
PAIRS[, matrix_r2 := mapply(get_r2, variant1, variant2)]
PAIRS[, r2_used_in_figure := fifelse(is.na(matrix_r2), FALLBACK[comparison], matrix_r2)]
PAIRS[, r2_source := fifelse(is.na(matrix_r2), "fallback_constant_in_v9", "plink2_ld_matrix")]

if (file.exists(PAIR_FILE)) {
  published <- fread(PAIR_FILE)
  if (!all(c("comparison", "variant1", "variant2", "r2") %in% names(published))) {
    stop("Existing pairwise LD file lacks expected columns: ", PAIR_FILE)
  }
  test <- merge(PAIRS, published[, .(comparison, variant1, variant2, published_r2 = r2)],
                by = c("comparison", "variant1", "variant2"), all.x = TRUE)
  if (nrow(test) != nrow(PAIRS) || anyNA(test$published_r2) ||
      any(abs(test$r2_used_in_figure - test$published_r2) > 1e-7)) {
    stop("Reconstructed component LD differs from ABO_pairwise_component_ld.tsv.\n",
         "The LD matrix, GWAS output, and pairwise file may originate from different plotting runs.")
  }
} else {
  warning("Original ABO_pairwise_component_ld.tsv missing; pairwise LD cannot be cross-validated.")
}

# EXACT ABO TRANSCRIPT MODEL IN THE FIGURE
REF <- fread(REFSEQ_FILE, header = FALSE, fill = TRUE, quote = "", sep = "\t", showProgress = FALSE)
if (ncol(REF) < 16L) stop("ncbiRefSeq.txt contains fewer than 16 fields.")
setnames(REF, old = names(REF)[1:16], new = c(
  "bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd",
  "exonCount", "exonStarts", "exonEnds", "score", "name2", "cdsStartStat", "cdsEndStat", "exonFrames"
))
REF[, `:=`(chrom = as.character(chrom), name2 = as.character(name2),
           txStart = as.integer(txStart), txEnd = as.integer(txEnd))]
ABO <- REF[chrom == "chr9" & name2 == "ABO" & !is.na(txStart) & !is.na(txEnd) &
           txEnd >= REGION_START & txStart <= REGION_END]
if (!nrow(ABO)) stop("No overlapping primary-chr9 ABO transcript in ncbiRefSeq.txt.")
TX <- ABO[which.max(txEnd - txStart)][1L]
parse_coords <- function(x) {
  z <- strsplit(as.character(x), ",", fixed = TRUE)[[1L]]
  as.integer(z[nzchar(z)])
}
ex_start <- parse_coords(TX$exonStarts)
ex_end <- parse_coords(TX$exonEnds)
if (length(ex_start) != length(ex_end)) stop("ABO transcript exon-start/end arrays differ in length.")
EXONS <- data.table(exon_index = seq_along(ex_start), exon_start_0based = ex_start,
                    exon_end_0based_exclusive = ex_end)
EXONS <- EXONS[exon_end_0based_exclusive >= REGION_START & exon_start_0based <= REGION_END]
EXONS[, `:=`(plot_start_bp = pmax(exon_start_0based, REGION_START),
             plot_end_bp = pmin(exon_end_0based_exclusive, REGION_END),
             genomic_start_1based = exon_start_0based + 1L,
             genomic_end_1based = exon_end_0based_exclusive)]
EXONS[, `:=`(transcript_accession = TX$name, gene = "ABO", chromosome = "chr9")]
setcolorder(EXONS, c("gene", "transcript_accession", "chromosome", "exon_index",
                     "exon_start_0based", "exon_end_0based_exclusive",
                     "genomic_start_1based", "genomic_end_1based", "plot_start_bp", "plot_end_bp"))

transcript_plot_start <- max(REGION_START, TX$txStart)
transcript_plot_end <- min(REGION_END, TX$txEnd)
tc_pos <- LEADS[TRAIT == "TC", POS][1L]
ldlc_pos <- LEADS[TRAIT == "LDLC", POS][1L]
position_note <- if (tc_pos > transcript_plot_end) {
  sprintf("%.1f kb downstream", (tc_pos - transcript_plot_end) / 1000)
} else if (tc_pos < transcript_plot_start) {
  sprintf("%.1f kb upstream", (transcript_plot_start - tc_pos) / 1000)
} else "within transcript span"
TRANSCRIPT <- data.table(
  gene = "ABO", transcript_accession = as.character(TX$name),
  chromosome = as.character(TX$chrom), strand = as.character(TX$strand),
  transcript_start_0based = TX$txStart, transcript_end_0based_exclusive = TX$txEnd,
  genomic_start_1based = TX$txStart + 1L, genomic_end_1based = TX$txEnd,
  plot_start_bp = transcript_plot_start, plot_end_bp = transcript_plot_end,
  n_exons_plotted = nrow(EXONS), lipid_lead_pos_bp = tc_pos,
  lipid_position_note_in_figure = position_note,
  tc_ldlc_share_plot_position = tc_pos == ldlc_pos
)

# WRITE DATA TABLES + AUDIT
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUTPUTS <- list(
  Fig4d_Regional_Association = POINTS,
  Fig4d_Lead_Variants = LEADS,
  Fig4d_Pairwise_LD = PAIRS,
  Fig4d_ABO_Transcript = TRANSCRIPT,
  Fig4d_ABO_Exons = EXONS
)
for (nm in names(OUTPUTS)) {
  file <- file.path(OUTPUT_DIR, paste0(nm, ".tsv"))
  fwrite(OUTPUTS[[nm]], file, sep = "\t", na = "NA")
  message("Wrote: ", file, " (", nrow(OUTPUTS[[nm]]), " rows)")
}
AUDIT <- data.table(
  field = c("plotting_script", "regional_gwas_input", "ld_matrix", "ld_variant_order",
          "pairwise_ld_input", "refseq_input", "n_regional_plot_points", "n_lead_markers",
          "n_component_ld_comparisons", "n_ld_fallbacks", "n_points_missing_ld",
          "plot_region", "p_threshold_solid", "p_threshold_dashed", "genome_assembly"),
  value = c("fig04d_analyze_ld_and_plot_abo_locus.R", REGION_FILE, ld_file, vars_file,
            if (file.exists(PAIR_FILE)) PAIR_FILE else "NOT PRESENT",
            REFSEQ_FILE, nrow(POINTS), nrow(LEADS), nrow(PAIRS),
            sum(PAIRS$r2_source == "fallback_constant_in_v9"),
            sum(is.na(POINTS$LD_R2)), paste0("chr", CHR, ":", REGION_START, "-", REGION_END),
            "5e-8", "1e-6", "Confirm matching assembly from GWAS/genotype/RefSeq inputs")
)
fwrite(AUDIT, file.path(OUTPUT_DIR, "Fig4d_Audit.tsv"), sep = "\t")

readme <- c(
  "CHARLS Figure 4d - Source Data exported from original ABO v9 plotting outputs",
  "",
  "Fig4d_Regional_Association.tsv: exact four-trait regional plot points, P, -log10(P), lead ID, LD r2 and plotted LD category.",
  "Fig4d_Lead_Variants.tsv: requested and actually resolved lead for each of HGB, MCV, TC, LDLC.",
  "Fig4d_Pairwise_LD.tsv: LD between the three representative variants shown below the four plots; source flags potential fallback constants.",
  "Fig4d_ABO_Transcript.tsv / Fig4d_ABO_Exons.tsv: RefSeq model chosen by the original v9 script (longest overlapping primary-chr9 ABO transcript).",
  "Fig4d_Audit.tsv: input file paths, counts, missing LD, LD fallback usage, thresholds.",
  "",
  "PROVENANCE AND CAVEATS",
  "- Uses ABO_region_all_variants.tsv generated AFTER GWAS filtering/deduplication by original v9; does not rerun GWAS.",
  "- Per-point LD is read from the PLINK2 unphased r2 square matrix used by original v9; does not rerun PLINK2.",
  "- Requested lead IDs may be replaced by same-position or strongest regional variants when missing; see lead_selection.",
  "- If r2_source=fallback_constant_in_v9, a hard-coded value was used because the LD pair was unavailable; verify before publication.",
  "- The original v9 script plots txStart/txEnd, exonStarts/exonEnds directly from UCSC RefSeq (0-based, half-open).",
  "  For correct genomic interpretation, separate 1-based coordinate fields are provided; plot_start_bp/end_bp reproduce plotted numbers.",
  "- Check genome build is consistent across GWAS files, PLINK2 genotype data, and RefSeq annotation; v9 does not enforce this.",
  "- Fig4d_Regional_Association.tsv contains precisely the point-level plotting data, not necessarily a complete GWAS summary-statistics release.",
  "- This export contains no individual-level data; assess summary-statistics release requirements separately.",
  "- Output is only guaranteed to correspond to the same plotting run if input files were kept together without mixing versions."
)
writeLines(readme, file.path(OUTPUT_DIR, "README_Fig4d_SourceData.txt"))

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(OUTPUTS)) {
    sheet <- sub("^Fig4d_", "", nm)
    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, OUTPUTS[[nm]], withFilter = TRUE, na.string = "NA")
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  }
  openxlsx::addWorksheet(wb, "Audit")
  openxlsx::writeData(wb, "Audit", AUDIT, withFilter = TRUE)
  openxlsx::saveWorkbook(wb, file.path(OUTPUT_DIR, "Source_Data_Fig4d.xlsx"), overwrite = TRUE)
  message("Excel: ", file.path(OUTPUT_DIR, "Source_Data_Fig4d.xlsx"))
} else {
  message("openxlsx not installed: TSV outputs are complete; Excel is optional.")
  message("To enable Excel: Rscript -e 'install.packages(\"openxlsx\", repos=\"https://cloud.r-project.org\")'")
}
message("\nDone. Output directory: ", normalizePath(OUTPUT_DIR))
