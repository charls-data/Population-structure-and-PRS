# Plot regional urate effects and frequencies

# Rscript 01_plot_urate_effects_and_frequencies.R [plot_input_weighted.tsv] [output.pdf]
library(data.table)
library(ggplot2)
library(patchwork)

# Display settings. Frequency cutoffs are fractions, so 0.02 is two percentage points.
target_n <- 47L
positive_share <- 0.5
window_bp <- 5000L
spread_cutoffs <- c(0.02, 0.05)
spread_weights <- c(0.40, 0.35, 0.25)
keep_singleton_chromosomes <- TRUE

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "plot_input_weighted.tsv"
output <- if (length(args) >= 2) args[2] else "CHARLS_Urate_Regional_Effect_Frequency_Balanced.pdf"
region_cols <- c("pop1_North", "pop2_South", "pop3_Lingnan")
region_names <- c("Northern Han", "Southern Han", "Lingnan Han")
region_colors <- setNames(c("#007A67", "#B25910", "#5C48A1"), region_names)
region_shapes <- setNames(c(16, 15, 17), region_names)
region_offsets <- setNames(c(-0.20, 0, 0.20), region_names)
tiers <- c("close", "intermediate", "wide")

stopifnot(target_n >= 1, positive_share >= 0, positive_share <= 1, window_bp >= 1,
          length(spread_cutoffs) == 2L, all(spread_cutoffs >= 0), all(spread_cutoffs <= 1),
          diff(spread_cutoffs) > 0, length(spread_weights) == 3L,
          all(spread_weights >= 0), sum(spread_weights) > 0)
dt <- fread(input)
required <- c("SNP", "BETA", "L95", "U95", region_cols)
stopifnot(all(required %in% names(dt)), nrow(dt) > 0L, !anyDuplicated(dt$SNP))
stopifnot(all(grepl("^chr([1-9]|1[0-9]|2[0-2])_[0-9]+$", dt$SNP)))
stopifnot(all(vapply(dt[, required[-1], with = FALSE], function(x) is.numeric(x) && all(is.finite(x)), logical(1))))
stopifnot(all(dt$L95 <= dt$BETA & dt$BETA <= dt$U95),
          all(dt[, region_cols, with = FALSE] >= 0), all(dt[, region_cols, with = FALSE] <= 1))

# Reassign slots from a thin stratum to strata that still have candidates.
allocate <- function(total, availability, weights) {
  desired <- total * weights / sum(weights)
  assigned <- integer(length(availability))
  for (unused in seq_len(min(total, sum(availability)))) {
    gap <- ifelse(assigned < availability, desired - assigned, -Inf)
    j <- tail(which(gap == max(gap)), 1L)
    assigned[j] <- assigned[j] + 1L
  }
  assigned
}

dt <- dt[BETA != 0]
stopifnot(nrow(dt) > 0L)
dt[, Input_order := .I]
dt[, c("chrom", "pos") := tstrsplit(SNP, "_", fixed = TRUE)]
dt[, `:=`(chrom = as.integer(sub("^chr", "", chrom)), pos = as.integer(pos), positive = BETA > 0)]
dt[, `:=`(bin = floor(pos / window_bp), abs_beta = abs(BETA))]
setorderv(dt, c("chrom", "bin", "positive", "abs_beta", "Input_order"), c(1, 1, 1, -1, 1))
pool <- dt[!duplicated(dt, by = c("chrom", "bin", "positive"))]
pool[, Singleton := .N == 1L, by = chrom]
pool[, `:=`(min_freq = do.call(pmin, .SD), max_freq = do.call(pmax, .SD)), .SDcols = region_cols]
pool[, spread := max_freq - min_freq]
pool[, Tier := findInterval(spread, spread_cutoffs) + 1L]

n <- min(target_n, nrow(pool))
signs <- list(pool[positive == FALSE], pool[positive == TRUE])
sign_quotas <- allocate(n, vapply(signs, nrow, integer(1)), c(1 - positive_share, positive_share))
selected <- rbindlist(lapply(seq_along(signs), function(i) {
  cells <- lapply(seq_along(tiers), function(j) signs[[i]][Tier == j])
  quotas <- allocate(sign_quotas[i], vapply(cells, nrow, integer(1)), spread_weights)
  rbindlist(lapply(seq_along(cells), function(j) {
    cell <- copy(cells[[j]])
    quota <- quotas[j]
    setorder(cell, chrom, pos)
    keep <- if (keep_singleton_chromosomes) head(cell[Singleton == TRUE], quota) else cell[0]
    rest <- cell[!SNP %in% keep$SNP]
    setorder(rest, abs_beta, chrom, pos)
    k <- quota - nrow(keep)
    idx <- if (k > 0L) floor((seq_len(k) - 0.5) * nrow(rest) / k) + 1L else integer()
    rbind(keep, rest[idx])
  }))
}))
stopifnot(nrow(selected) == n, !anyDuplicated(selected$SNP))
setorder(selected, BETA, chrom, pos)
selected[, `:=`(Rank = .I, spread_pp = spread * 100, spread_tier = tiers[Tier])]
selection_path <- paste0(tools::file_path_sans_ext(output), "_selected.tsv")
fwrite(selected[, c(required, "spread_pp", "spread_tier"), with = FALSE], selection_path, sep = "\t")

long <- melt(selected, id.vars = "Rank", measure.vars = region_cols,
             variable.name = "Population", value.name = "Frequency")
long[, Population := factor(Population, levels = region_cols, labels = region_names)]
long[, Draw_row := Rank + region_offsets[as.character(Population)]]
limits <- c(0.45, n + 0.55)
freq_max <- min(1, max(0.1, ceiling(max(selected$max_freq) * 10) / 10))
shared <- theme_classic(base_size = 10) +
  theme(panel.grid.major.x = element_line(color = "#E8EDF2", linewidth = 0.28),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.title = element_blank(), plot.title = element_text(face = "bold"))

left <- ggplot(selected, aes(y = Rank)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#778899", linewidth = 0.38) +
  geom_segment(aes(x = L95, xend = U95, yend = Rank, color = positive), linewidth = 0.40, alpha = 0.65) +
  geom_point(aes(x = BETA, color = positive), size = 1.45) +
  scale_color_manual(values = c("FALSE" = "#A95641", "TRUE" = "#35699D"), guide = "none") +
  scale_y_continuous(limits = limits, breaks = selected$Rank, labels = selected$SNP, expand = c(0, 0)) +
  labs(title = "Serum urate association", x = "GWAS beta (95% CI)", y = NULL) +
  shared + theme(axis.text.y = element_text(size = 6.8))
right <- ggplot(long, aes(x = Frequency, y = Draw_row, color = Population, shape = Population)) +
  geom_segment(data = selected, inherit.aes = FALSE,
               aes(x = min_freq, xend = max_freq, y = Rank, yend = Rank),
               color = "#BBC6D1", linewidth = 0.35) +
  geom_point(size = 1.6, alpha = 0.89) +
  scale_color_manual(values = region_colors) + scale_shape_manual(values = region_shapes) +
  scale_y_continuous(limits = limits, expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, freq_max), labels = scales::label_percent()) +
  labs(title = "Regional allele frequencies", x = "GWAS effect allele frequency", y = NULL) +
  shared + theme(axis.text.y = element_blank())
f <- table(factor(selected$spread_tier, levels = tiers))
subtitle <- sprintf("%d variants, %d negative and %d positive GWAS effects", n, sum(!selected$positive), sum(selected$positive))
caption <- sprintf("Frequency spread across regions (max minus min): <%g pp (n=%d), %g to <%g pp (n=%d), >=%g pp (n=%d).",
                   100 * spread_cutoffs[1], f[1], 100 * spread_cutoffs[1], 100 * spread_cutoffs[2],
                   f[2], 100 * spread_cutoffs[2], f[3])
figure <- (left | right) + plot_layout(widths = c(1, 1.12), guides = "collect") +
  plot_annotation(title = "Serum urate-associated variants", subtitle = subtitle, caption = caption,
                  theme = theme(plot.title = element_text(face = "bold", size = 18),
                                plot.caption = element_text(hjust = 0, size = 8)))
ggsave(output, figure & theme(legend.position = "bottom"), device = "pdf", width = 7.6, height = 9.1)
message(sprintf("Selected %d from %d variants after %g kb positional binning.", n, nrow(pool), window_bp / 1000))
