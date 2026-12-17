# Plot catalog overlap

# CHARLS variants vs public reference databases
# Input: summary.tsv
# Public databases:
#   1. dbSNP
#   2. 1KGP
#   3. gnomAD
#   4. ChinaMAP
#   5. WBBC
# summary.tsv:
#   Column 1     = frequency band
#   Columns 2-5  = variant-type counts
#   Columns 6+   = exact database-combination counts
# Frequency bands are summed before plotting.

# 1. Environment
if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram")
}

library(VennDiagram)
library(grid)

# 2. Read summary.tsv
cat("Reading summary.tsv ...\n")

dat <- read.delim(
  "summary.tsv",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,   # IMPORTANT: preserve '&' in column names
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

if (ncol(dat) < 6) {
  stop("summary.tsv should contain at least 6 columns.")
}

# 3. Convert numeric columns
for (i in 2:ncol(dat)) {
  dat[[i]] <- as.numeric(dat[[i]])
}

if (anyNA(dat[, 2:ncol(dat)])) {
  warning("NA values detected in numeric columns. Please check summary.tsv.")
}

# 4. Validate totals
# Columns 2-5 = codingSNP, non-codingSNP,
# codingINDEL, non-codingINDEL
# Columns 6+ = exact database combinations

variant_total_by_band <- rowSums(
  dat[, 2:5, drop = FALSE],
  na.rm = TRUE
)

combo_total_by_band <- rowSums(
  dat[, 6:ncol(dat), drop = FALSE],
  na.rm = TRUE
)

check_table <- data.frame(
  Band = dat[[1]],
  Variant_total = variant_total_by_band,
  Combination_total = combo_total_by_band,
  Difference = variant_total_by_band - combo_total_by_band
)

cat("\nChecking totals by frequency band:\n")
print(check_table, row.names = FALSE)

if (any(check_table$Difference != 0)) {
  warning(
    "Variant totals do not exactly match database-combination totals ",
    "for some frequency bands."
  )
} else {
  cat("\nAll frequency-band totals are consistent.\n")
}

# 5. Sum across frequency bands
# This is the key change for the new summary.tsv:
# we do NOT distinguish frequency groups in this figure.

combo_counts <- colSums(
  dat[, 6:ncol(dat), drop = FALSE],
  na.rm = TRUE
)

combo_names <- names(combo_counts)

cat("\nCounts after summing all frequency bands:\n")
print(
  data.frame(
    Combination = combo_names,
    Count = as.numeric(combo_counts)
  ),
  row.names = FALSE
)

# 6. Define the five public databases
db_names <- c(
  "dbSNP",
  "1KGP",
  "gnomAD",
  "ChinaMAP",
  "WBBC"
)

# Check whether each database appears in summary.tsv
all_tokens <- unique(
  unlist(strsplit(combo_names, "&", fixed = TRUE))
)

missing_db <- setdiff(db_names, all_tokens)

if (length(missing_db) > 0) {
  stop(
    "The following databases were not found in summary.tsv: ",
    paste(missing_db, collapse = ", ")
  )
}

# 7. Calculate inclusive intersections
# Each column of summary.tsv represents an EXACT combination.
# Example:
# CHARLS&dbSNP&gnomAD&ChinaMAP
# contributes to:
#   dbSNP
#   gnomAD
#   ChinaMAP
#   dbSNP & gnomAD
#   dbSNP & ChinaMAP
#   gnomAD & ChinaMAP
#   dbSNP & gnomAD & ChinaMAP
# Therefore we sum every exact-combination column containing
# all required databases.

calc_n <- function(required_db) {

  hit <- vapply(
    combo_names,
    FUN = function(x) {

      db_in_column <- strsplit(
        x,
        "&",
        fixed = TRUE
      )[[1]]

      all(required_db %in% db_in_column)
    },
    FUN.VALUE = logical(1)
  )

  sum(combo_counts[hit])
}

# 8. Calculate all Venn parameters

# Single database
n1 <- calc_n("dbSNP")
n2 <- calc_n("1KGP")
n3 <- calc_n("gnomAD")
n4 <- calc_n("ChinaMAP")
n5 <- calc_n("WBBC")

# Pairwise intersections
n12 <- calc_n(c("dbSNP", "1KGP"))
n13 <- calc_n(c("dbSNP", "gnomAD"))
n14 <- calc_n(c("dbSNP", "ChinaMAP"))
n15 <- calc_n(c("dbSNP", "WBBC"))

n23 <- calc_n(c("1KGP", "gnomAD"))
n24 <- calc_n(c("1KGP", "ChinaMAP"))
n25 <- calc_n(c("1KGP", "WBBC"))

n34 <- calc_n(c("gnomAD", "ChinaMAP"))
n35 <- calc_n(c("gnomAD", "WBBC"))

n45 <- calc_n(c("ChinaMAP", "WBBC"))

# Three-way intersections
n123 <- calc_n(c("dbSNP", "1KGP", "gnomAD"))
n124 <- calc_n(c("dbSNP", "1KGP", "ChinaMAP"))
n125 <- calc_n(c("dbSNP", "1KGP", "WBBC"))

n134 <- calc_n(c("dbSNP", "gnomAD", "ChinaMAP"))
n135 <- calc_n(c("dbSNP", "gnomAD", "WBBC"))
n145 <- calc_n(c("dbSNP", "ChinaMAP", "WBBC"))

n234 <- calc_n(c("1KGP", "gnomAD", "ChinaMAP"))
n235 <- calc_n(c("1KGP", "gnomAD", "WBBC"))
n245 <- calc_n(c("1KGP", "ChinaMAP", "WBBC"))

n345 <- calc_n(c("gnomAD", "ChinaMAP", "WBBC"))

# Four-way intersections
n1234 <- calc_n(c("dbSNP", "1KGP", "gnomAD", "ChinaMAP"))
n1235 <- calc_n(c("dbSNP", "1KGP", "gnomAD", "WBBC"))
n1245 <- calc_n(c("dbSNP", "1KGP", "ChinaMAP", "WBBC"))
n1345 <- calc_n(c("dbSNP", "gnomAD", "ChinaMAP", "WBBC"))
n2345 <- calc_n(c("1KGP", "gnomAD", "ChinaMAP", "WBBC"))

# Five-way intersection
n12345 <- calc_n(
  c("dbSNP", "1KGP", "gnomAD", "ChinaMAP", "WBBC")
)

# 9. Overall CHARLS statistics
total_charls <- sum(
  dat[, 2:5, drop = FALSE],
  na.rm = TRUE
)

if ("CHARLS" %in% names(combo_counts)) {
  charls_only <- unname(combo_counts["CHARLS"])
} else {
  charls_only <- 0
}

found_public <- total_charls - charls_only

charls_only_pct <- 100 * charls_only / total_charls
found_public_pct <- 100 * found_public / total_charls

cat("\n========================================\n")
cat("Overall CHARLS variant statistics\n")
cat("========================================\n")

cat(
  "Total CHARLS variants: ",
  format(total_charls, big.mark = ",", scientific = FALSE),
  "\n",
  sep = ""
)

cat(
  "Present in >=1 public database: ",
  format(found_public, big.mark = ",", scientific = FALSE),
  sprintf(" (%.2f%%)\n", found_public_pct),
  sep = ""
)

cat(
  "Absent from all five databases: ",
  format(charls_only, big.mark = ",", scientific = FALSE),
  sprintf(" (%.2f%%)\n", charls_only_pct),
  sep = ""
)

# 10. Database labels

fmt_num <- function(x) {
  format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

# Percentage here is relative to ALL CHARLS variants
make_db_label <- function(name, n) {

  pct <- 100 * n / total_charls

  paste0(
    name,
    "\n",
    fmt_num(n),
    " (",
    sprintf("%.1f", pct),
    "%)"
  )
}

db_labels <- c(
  make_db_label("dbSNP",    n1),
  make_db_label("1KGP",     n2),
  make_db_label("gnomAD",   n3),
  make_db_label("ChinaMAP", n4),
  make_db_label("WBBC",     n5)
)

# 11. Colors
my_colors <- c(
  "#4E79A7",
  "#E15759",
  "#76B7B2",
  "#59A14F",
  "#EDC948"
)

# 12. Draw Venn diagram
cat("\nGenerating Venn diagram ...\n")

venn_plot <- draw.quintuple.venn(

  area1 = n1,
  area2 = n2,
  area3 = n3,
  area4 = n4,
  area5 = n5,

  n12 = n12,
  n13 = n13,
  n14 = n14,
  n15 = n15,

  n23 = n23,
  n24 = n24,
  n25 = n25,

  n34 = n34,
  n35 = n35,

  n45 = n45,

  n123 = n123,
  n124 = n124,
  n125 = n125,

  n134 = n134,
  n135 = n135,
  n145 = n145,

  n234 = n234,
  n235 = n235,
  n245 = n245,

  n345 = n345,

  n1234 = n1234,
  n1235 = n1235,
  n1245 = n1245,
  n1345 = n1345,
  n2345 = n2345,

  n12345 = n12345,

  category = db_labels,

  fill = my_colors,
  alpha = rep(0.40, 5),

  # Internal labels
  # Recommended: raw counts.
  # Reason:
  # "percent" in VennDiagram is calculated relative to
  # variants inside the union of the five circles, and does
  # NOT include CHARLS-only variants outside the circles.
  # Using raw counts avoids ambiguity.
  print.mode = "raw",

  cex = 1.0,
  fontface = "bold",
  fontfamily = "sans",

  # Database labels
  cat.cex = 1.2,
  cat.fontface = "bold",
  cat.fontfamily = "sans",
  cat.col = my_colors,

  cat.dist = rep(0.09, 5),

  margin = 0.12
)

# 13. Export PDF
pdf(
  "CHARLS_PublicDatabase_Venn.pdf",
  width = 14,
  height = 14
)

grid.newpage()

pushViewport(
  viewport(
    width = 0.90,
    height = 0.86,
    y = 0.54
  )
)

grid.draw(venn_plot)

popViewport()

# Add CHARLS-only information outside the Venn circles
grid.text(
  paste0(
    "Absent from all five public databases: ",
    fmt_num(charls_only),
    " (",
    sprintf("%.1f", charls_only_pct),
    "% of all CHARLS variants)"
  ),
  x = 0.5,
  y = 0.035,
  gp = gpar(
    fontsize = 13,
    fontfamily = "sans",
    fontface = "bold"
  )
)

dev.off()

# 14. Export PNG
png(
  "CHARLS_PublicDatabase_Venn.png",
  width = 14,
  height = 14,
  units = "in",
  res = 300
)

grid.newpage()

pushViewport(
  viewport(
    width = 0.90,
    height = 0.86,
    y = 0.54
  )
)

grid.draw(venn_plot)

popViewport()

grid.text(
  paste0(
    "Absent from all five public databases: ",
    fmt_num(charls_only),
    " (",
    sprintf("%.1f", charls_only_pct),
    "% of all CHARLS variants)"
  ),
  x = 0.5,
  y = 0.035,
  gp = gpar(
    fontsize = 13,
    fontfamily = "sans",
    fontface = "bold"
  )
)

dev.off()

cat("\nDone.\n")
cat("Output files:\n")
cat("  CHARLS_PublicDatabase_Venn.pdf\n")
cat("  CHARLS_PublicDatabase_Venn.png\n")
