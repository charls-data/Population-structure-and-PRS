# Export hyperuricaemia odds ratios

# Fig. 3b: export the EXACT model estimates used by the supplied forest-plot R script.
# Usage:
#   Rscript 03_export_hyperuricaemia_odds_ratios.R \
#     ../11_main_figures/figure_03/fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R Figure3_SourceData
# Place this script and the original plotting R script where the input files
# covariates_analysis.tsv, north_ids.tsv, south_ids.tsv,
# lingnan_ids.tsv, binary_traits.tsv and PRS_UA_LDpred2_Auto.txt
# are accessible at the relative paths used by the ORIGINAL plotting script.
# This evaluates the ORIGINAL script only up to (not including) its pdf() line.
# It does not overwrite the plot and does NOT rerun PRS estimation.

argv <- commandArgs(trailingOnly = TRUE)
plot_script <- if (length(argv) >= 1L) argv[[1]] else "../11_main_figures/figure_03/fig03b_estimate_and_plot_hyperuricaemia_odds_ratios.R"
out_dir_arg <- if (length(argv) >= 2L) argv[[2]] else "Figure3_SourceData"

plot_script <- normalizePath(plot_script, mustWork = TRUE)
# Resolve the output path BEFORE sourcing the plotting script.
out_dir <- if (grepl("^(/|[A-Za-z]:[/\\\\])", out_dir_arg)) {
  out_dir_arg
} else {
  file.path(getwd(), out_dir_arg)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Evaluating the analysis section of the ORIGINAL Figure 3b script: ",
        plot_script)
# The supplied original script starts plotting at pdf(...).
# Run only everything ABOVE that point, preserving all original filtering,
# percentile cutoffs, GLMs, and effect-size extraction; do not overwrite plots.
src_lines <- readLines(plot_script, warn = FALSE, encoding = "UTF-8")
plot_start <- grep("^[[:space:]]*pdf[[:space:]]*\\(", src_lines)
if (length(plot_start) < 1L) {
  stop("Could not find the plotting 'pdf(...)' call. ",
       "Use the matching Figure 3b analysis script.")
}
analysis_text <- paste(src_lines[seq_len(plot_start[[1]] - 1L)],
                       collapse = "\n")
original_dir <- getwd()
setwd(dirname(plot_script))
tryCatch(
  eval(parse(text = analysis_text), envir = .GlobalEnv),
  finally = setwd(original_dir)
)

required_objects <- c("plot_df", "tmp", "m_national_neutral",
                      "q20_nat", "q80_nat")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects)) {
  stop("Original plot script did not create: ",
       paste(missing_objects, collapse = ", "))
}

p <- as.data.frame(plot_df)
if (nrow(p) != 6L) {
  stop("Expected 6 forest-plot rows (3 regional + 3 pooled). Found: ",
       nrow(p), ". Examine the original model for absent coefficients.")
}
stopifnot(all(c("Category", "Model", "OR", "Lower", "Upper", "P") %in% names(p)))
stopifnot(all(c("UA_h", "group", "reg_tier", "nat_tier",
                "is_nat_bottom20", "SCORE1_AVG") %in% names(tmp)))

analysis_region <- c("north", "south", "lingnan", "north", "south", "lingnan")
benchmark <- c(rep("Regional_internal", 3L), rep("National_pooled", 3L))
reference_definition <- c(
  rep("Bottom 20% of PRS within the same region", 3L),
  rep("Bottom 20% of PRS in the pooled analysis sample", 3L)
)
exposed_definition <- c(
  rep("Top 20% of PRS within the same region", 3L),
  rep("Top 20% of PRS in the pooled analysis sample, restricted to region", 3L)
)

# Validate binary phenotype coding rather than silently inventing "cases".
y_chr <- as.character(tmp$UA_h)
if (!all(y_chr %in% c("0", "1"))) {
  stop("UA_h must be coded 0/1 to calculate case counts; found: ",
       paste(unique(y_chr), collapse = ", "))
}
count_case <- function(dat) sum(as.character(dat$UA_h) == "1")
count_n <- function(dat) nrow(dat)

# The national GLM in the original script excludes Mid60 and any unlisted
# factor levels; comparison is with *pooled* national Low20, not regional Low20.
get_groups <- function(i) {
  rg <- analysis_region[[i]]
  if (benchmark[[i]] == "Regional_internal") {
    exposed <- tmp[tmp$group == rg & tmp$reg_tier == "Top20", , drop = FALSE]
    reference <- tmp[tmp$group == rg & tmp$reg_tier == "Low20", , drop = FALSE]
  } else {
    exposed <- tmp[tmp$group == rg & tmp$nat_tier == "Top20", , drop = FALSE]
    reference <- tmp[
      !is.na(tmp$is_nat_bottom20) &
      as.character(tmp$is_nat_bottom20) == "National_Bottom20", ,
      drop = FALSE
    ]
  }
  list(exposed = exposed, reference = reference)
}

grps <- lapply(seq_len(nrow(p)), get_groups)
result <- data.frame(
  Panel = "b",
  Phenotype_column = "UA_h",
  Region = analysis_region,
  Reference_system = benchmark,
  Comparison = as.character(p$Model),
  Exposed_definition = exposed_definition,
  Reference_definition = reference_definition,
  N_exposed = vapply(grps, function(x) count_n(x$exposed), integer(1)),
  Cases_exposed = vapply(grps, function(x) count_case(x$exposed), integer(1)),
  N_reference = vapply(grps, function(x) count_n(x$reference), integer(1)),
  Cases_reference = vapply(grps, function(x) count_case(x$reference), integer(1)),
  Odds_ratio = as.numeric(p$OR),
  CI95_lower = as.numeric(p$Lower),
  CI95_upper = as.numeric(p$Upper),
  P_value = as.numeric(p$P),
  CI_method = "Wald, confint.default()",
  P_method = "Wald, summary(glm)",
  Covariates = "Gender; Smoke_status; BMI; Age",
  Source_plot_script = basename(plot_script),
  stringsAsFactors = FALSE
)

# The national pooled reference should be the same across the 3 blue rows.
if (length(unique(result$N_reference[4:6])) != 1L)
  stop("Pooled nationwide reference group N differs unexpectedly")
if (any(!is.finite(result$Odds_ratio)))
  warning("Non-finite OR detected; inspect separation or singular fits")

write_tsv <- function(dat, filename) {
  path <- file.path(out_dir, filename)
  write.table(dat, file = path, quote = FALSE, row.names = FALSE,
              sep = "\t", na = "NA", fileEncoding = "UTF-8")
  message("Wrote: ", path, " (", nrow(dat), " rows)")
}

write_tsv(result, "Fig3b_OR_CI_SourceData.tsv")

# Supplementary QC: exact score cut-offs used in the plot.
cutoffs <- do.call(rbind, lapply(c("north","south","lingnan"), function(rg) {
  sub <- tmp[tmp$group == rg, , drop = FALSE]
  data.frame(
    region = rg,
    n_all_complete_cases = nrow(sub),
    q20_regional_SCORE1_AVG = as.numeric(sub$q20_reg[[1]]),
    q80_regional_SCORE1_AVG = as.numeric(sub$q80_reg[[1]]),
    q20_pooled_PRS_nat_std = as.numeric(q20_nat),
    q80_pooled_PRS_nat_std = as.numeric(q80_nat),
    stringsAsFactors = FALSE
  )
}))
write_tsv(cutoffs, "Fig3b_PRS_cutoffs_audit.tsv")

audit <- data.frame(
  key = c("plot_script", "outcome", "n_complete_case_sample",
          "n_national_model", "n_forest_rows",
          "national_low20_reference_definition",
          "regional_low20_reference_definition",
          "confidence_interval", "p_value"),
  value = c(basename(plot_script), "UA_h", nrow(tmp),
            nobs(m_national_neutral), nrow(result),
            "Pooled Low20 among subjects after original sample filters",
            "Within-region Low20 among subjects after original sample filters",
            "Wald 95% CI from confint.default(glm)",
            "Two-sided Wald test from summary(glm)"),
  stringsAsFactors = FALSE
)
write_tsv(audit, "Fig3b_Audit.tsv")

writeLines(c(
  "Fig. 3b — Source Data (derived directly from the submitted plotting script)",
  "Fig3b_OR_CI_SourceData.tsv: six actual plotted estimates (no rounding).",
  "Fig3b_PRS_cutoffs_audit.tsv: regional and pooled percentile cutoffs.",
  "Fig3b_Audit.tsv: data/estimand/method metadata.",
  "",
  "IMPORTANT:",
  "1. National reference: pooled bottom PRS 20% after the original north/south/lingnan filters.",
  "2. Regional reference: bottom PRS 20% within each region.",
  "3. Both models adjust Gender, Smoke_status, BMI, and Age exactly as original.",
  "4. OR confidence intervals are Wald intervals, NOT profile likelihood CIs.",
  "5. UA_h denotes hyperuricaemia. The fitted score is serum urate LDpred2.",
  "6. If output group counts are small, review disclosure rules before public sharing."
), file.path(out_dir, "README_Fig3b.txt"), useBytes = TRUE)

message("DONE. Six plotted rows exported without rounding.")
