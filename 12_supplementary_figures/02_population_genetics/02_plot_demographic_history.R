# Plot MSMC2 demographic history

## MSMC2 demographic history:
##   a. Effective population size
##   b. Relative cross-coalescence rate
##
## Base R only

## 1. Basic parameters

mu  <- 1.25e-8
gen <- 32

## 2. Population names

## Region aliases follow the archived plot. Confirm against the restricted sample key.

pop_names <- c(
  pop1 = "North",
  pop2 = "East/Central",
  pop3 = "Southwest",
  pop4 = "Lingnan"
)

## Population used as the main highlighted regional group
lingnan_id <- "pop4"

## 3. Input files

## Effective population size files
ne_files <- c(
  pop1 = "pop1.ne_estimate.final.txt",
  pop2 = "pop2.ne_estimate.final.txt",
  pop3 = "pop3.ne_estimate.final.txt",
  pop4 = "pop4.ne_estimate.final.txt"
)

## Cross-population MSMC2 files
cross_files <- c(
  pop1_pop2 = "pop1_pop2.combined.msmc2.final.txt",
  pop2_pop3 = "pop2_pop3.combined.msmc2.final.txt",
  pop3_pop4 = "pop3_pop4.combined.msmc2.final.txt",
  pop1_pop4 = "pop1_pop4.combined.msmc2.final.txt",
  pop1_pop3 = "pop1_pop3.combined.msmc2.final.txt",
  pop2_pop4 = "pop2_pop4.combined.msmc2.final.txt"
)

## 4. Check input files

all_input_files <- c(ne_files, cross_files)

missing_files <- all_input_files[!file.exists(all_input_files)]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "The following input files were not found:\n",
      paste(missing_files, collapse = "\n")
    )
  )
}

## 5. Plot ranges

## Left panel:
## 2,000 years to 2 million years
left_xlim <- c(2e3, 2e6)
left_ylim <- c(0, 50000)

## Right panel:
## 20,000 years to 500,000 years
## Zoomed y-axis to show subtle regional differences
right_xlim <- c(2e4, 5e5)
right_ylim <- c(0.75, 1.02)

## If you need to display the rCCR = 0.5 reference line directly,
## replace the previous setting with:
##
## right_ylim <- c(0.45, 1.02)

## 6. Colours

## Colour-blind-friendly population colours
pop_cols <- c(
  pop1 = "#0072B2",  # blue
  pop2 = "#009E73",  # green
  pop3 = "#E69F00",  # orange
  pop4 = "#CC79A7"   # purple-pink
)

## Colour for less important comparisons
grey_col <- "#B8B8B8"

## 7. Functions for reading data

read_ne_data <- function(file_name) {

  dat <- read.table(
    file_name,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_columns <- c("left_time_boundary", "lambda")

  missing_columns <- setdiff(required_columns, colnames(dat))

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "Missing columns in ", file_name, ": ",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  dat$years <- dat$left_time_boundary / mu * gen
  dat$Ne    <- (1 / dat$lambda) / (2 * mu)

  dat <- dat[
    is.finite(dat$years) &
      is.finite(dat$Ne) &
      dat$years > 0 &
      dat$Ne >= 0,
    ,
    drop = FALSE
  ]

  dat <- dat[order(dat$years), , drop = FALSE]

  return(dat)
}

read_cross_data <- function(file_name) {

  dat <- read.table(
    file_name,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_columns <- c(
    "left_time_boundary",
    "lambda_00",
    "lambda_01",
    "lambda_11"
  )

  missing_columns <- setdiff(required_columns, colnames(dat))

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "Missing columns in ", file_name, ": ",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  denominator <- dat$lambda_00 + dat$lambda_11

  dat$years <- dat$left_time_boundary / mu * gen

  dat$rCCR <- 2 * dat$lambda_01 / denominator

  dat <- dat[
    is.finite(dat$years) &
      is.finite(dat$rCCR) &
      dat$years > 0 &
      denominator > 0,
    ,
    drop = FALSE
  ]

  dat <- dat[order(dat$years), , drop = FALSE]

  return(dat)
}

## 8. Read all data

ne_data <- lapply(ne_files, read_ne_data)

cross_data <- lapply(cross_files, read_cross_data)

## 9. Generate pair labels

pair_members <- strsplit(names(cross_files), "_")

pair_labels <- vapply(
  pair_members,
  function(x) {
    paste(unname(pop_names[x]), collapse = " - ")
  },
  character(1)
)

## 10. Identify Lingnan comparisons

is_lingnan_comparison <- vapply(
  pair_members,
  function(x) lingnan_id %in% x,
  logical(1)
)

names(is_lingnan_comparison) <- names(cross_files)

## 11. Set cross-population colours

cross_cols <- rep(grey_col, length(cross_files))
names(cross_cols) <- names(cross_files)

## For Lingnan-related comparisons, use the colour of the
## corresponding non-Lingnan population.
for (pair_name in names(cross_files)[is_lingnan_comparison]) {

  members <- strsplit(pair_name, "_")[[1]]

  other_population <- setdiff(members, lingnan_id)

  cross_cols[pair_name] <- pop_cols[other_population]
}

## 12. Line types and widths

cross_lty <- rep(1, length(cross_files))
cross_lwd <- rep(2.4, length(cross_files))

names(cross_lty) <- names(cross_files)
names(cross_lwd) <- names(cross_files)

## Non-Lingnan comparisons are thinner and use different
## dashed line types.
other_pairs <- names(cross_files)[!is_lingnan_comparison]

if (length(other_pairs) > 0) {

  grey_line_types <- c(3, 2, 4)

  cross_lty[other_pairs] <- grey_line_types[
    seq_along(other_pairs)
  ]

  cross_lwd[other_pairs] <- 1.3
}

## 13. Axis tick positions

left_x_ticks <- c(
  2e3,
  1e4,
  5e4,
  2e5,
  1e6,
  2e6
)

left_x_labels <- c(
  "2 ka",
  "10 ka",
  "50 ka",
  "200 ka",
  "1 Ma",
  "2 Ma"
)

left_y_ticks <- seq(0, 50000, by = 10000)

left_y_labels <- format(
  left_y_ticks,
  big.mark = ",",
  scientific = FALSE,
  trim = TRUE
)

right_x_ticks <- c(
  2e4,
  5e4,
  1e5,
  2e5,
  3e5,
  5e5
)

right_x_labels <- c(
  "20 ka",
  "50 ka",
  "100 ka",
  "200 ka",
  "300 ka",
  "500 ka"
)

right_y_ticks <- c(
  0.75,
  0.80,
  0.85,
  0.90,
  0.95,
  1.00
)

right_y_labels <- sprintf("%.2f", right_y_ticks)

## 14. Main plotting function

plot_demographic_history <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(
    par(old_par),
    add = TRUE
  )

  par(
    mfrow  = c(1, 2),
    mar    = c(4.8, 5.2, 3.8, 1.3),
    oma    = c(0.2, 0.2, 0.2, 0.2),
    mgp    = c(2.9, 0.75, 0),
    tcl    = -0.25,
    las    = 1,
    family = "sans",
    lend   = 2,
    xpd    = FALSE
  )

  ## Panel a: Effective population size

  plot(
    x = left_xlim,
    y = left_ylim,
    type = "n",
    log = "x",
    xlim = left_xlim,
    ylim = left_ylim,
    axes = FALSE,
    ann = FALSE,
    xaxs = "i",
    yaxs = "i"
  )

  ## Horizontal grid lines
  abline(
    h = left_y_ticks,
    col = "#E8E8E8",
    lwd = 0.8
  )

  ## Add trajectories
  for (pop_id in names(ne_data)) {

    dat <- ne_data[[pop_id]]

    lines(
      dat$years,
      dat$Ne,
      type = "s",
      col = pop_cols[pop_id],
      lwd = 2.3
    )
  }

  axis(
    side = 1,
    at = left_x_ticks,
    labels = left_x_labels,
    cex.axis = 0.88
  )

  axis(
    side = 2,
    at = left_y_ticks,
    labels = left_y_labels,
    cex.axis = 0.88
  )

  box(
    bty = "l",
    lwd = 1
  )

  mtext(
    "Years ago",
    side = 1,
    line = 2.8,
    cex = 0.95
  )

  mtext(
    "Effective population size",
    side = 2,
    line = 3.7,
    cex = 0.95,
    las = 0
  )

  title(
    main = "a   Effective population size through time",
    adj = 0,
    line = 1.4,
    cex.main = 1.08,
    font.main = 2
  )

  legend(
    "topright",
    legend = unname(pop_names[names(ne_data)]),
    col = pop_cols[names(ne_data)],
    lty = 1,
    lwd = 2.3,
    bty = "n",
    cex = 0.86,
    inset = 0.015,
    seg.len = 2.5
  )

  ## Panel b: Relative cross-coalescence rates

  plot(
    x = right_xlim,
    y = right_ylim,
    type = "n",
    log = "x",
    xlim = right_xlim,
    ylim = right_ylim,
    axes = FALSE,
    ann = FALSE,
    xaxs = "i",
    yaxs = "i"
  )

  ## Horizontal grid lines
  abline(
    h = right_y_ticks,
    col = "#E8E8E8",
    lwd = 0.8
  )

  ## Reference for complete coalescence
  abline(
    h = 1,
    col = "#777777",
    lty = 2,
    lwd = 1
  )

  ## Draw grey comparisons first, then highlighted comparisons.
  ## This prevents the grey lines from covering the coloured lines.
  draw_order <- c(
    names(cross_data)[!is_lingnan_comparison],
    names(cross_data)[is_lingnan_comparison]
  )

  for (pair_name in draw_order) {

    dat <- cross_data[[pair_name]]

    lines(
      dat$years,
      dat$rCCR,
      type = "s",
      col = cross_cols[pair_name],
      lty = cross_lty[pair_name],
      lwd = cross_lwd[pair_name]
    )
  }

  axis(
    side = 1,
    at = right_x_ticks,
    labels = right_x_labels,
    cex.axis = 0.84
  )

  axis(
    side = 2,
    at = right_y_ticks,
    labels = right_y_labels,
    cex.axis = 0.88
  )

  box(
    bty = "l",
    lwd = 1
  )

  mtext(
    "Years ago",
    side = 1,
    line = 2.8,
    cex = 0.95
  )

  mtext(
    "Relative cross-coalescence rate",
    side = 2,
    line = 3.7,
    cex = 0.95,
    las = 0
  )

  title(
    main = "b   Relative cross-coalescence rates",
    adj = 0,
    line = 1.4,
    cex.main = 1.08,
    font.main = 2
  )

  ## If the displayed range includes 0.5, show the split threshold.
  ## Otherwise, state clearly that the y-axis is zoomed.
  if (right_ylim[1] <= 0.5) {

    abline(
      h = 0.5,
      col = "#555555",
      lty = 3,
      lwd = 1.2
    )

    text(
      x = right_xlim[1] * 1.08,
      y = 0.5,
      labels = "rCCR = 0.5",
      pos = 3,
      cex = 0.72,
      col = "#555555"
    )

  } else {

    mtext(
      "Zoomed y-axis; rCCR = 0.5 lies below the displayed range",
      side = 3,
      line = 0.15,
      adj = 1,
      cex = 0.67,
      col = "#555555"
    )
  }

  ## Legend order

  ## Put Lingnan-related comparisons first
  preferred_highlight_order <- c(
    "pop1_pop4",
    "pop2_pop4",
    "pop3_pop4"
  )

  highlight_order <- intersect(
    preferred_highlight_order,
    names(cross_data)[is_lingnan_comparison]
  )

  remaining_highlights <- setdiff(
    names(cross_data)[is_lingnan_comparison],
    highlight_order
  )

  other_order <- names(cross_data)[!is_lingnan_comparison]

  legend_order <- c(
    highlight_order,
    remaining_highlights,
    other_order
  )

  legend_labels <- unname(pair_labels[legend_order])

  legend(
  "bottomright",
  legend = legend_labels,
  col = unname(cross_cols[legend_order]),
  lty = unname(cross_lty[legend_order]),
  lwd = unname(cross_lwd[legend_order]),
  bty = "n",
  cex = 0.76,
  ncol = 2,
  inset = 0.012,
  seg.len = 2.6,
  x.intersp = 0.8,
  y.intersp = 0.9
  )
}

## 15. Save high-resolution PNG

png_file <- "msmc2_regional_demography_zoomed.png"

if (capabilities("cairo")) {

  png(
    filename = png_file,
    width = 3600,
    height = 1700,
    res = 300,
    type = "cairo",
    bg = "white"
  )

} else {

  png(
    filename = png_file,
    width = 3600,
    height = 1700,
    res = 300,
    bg = "white"
  )
}

plot_demographic_history()

dev.off()

## 16. Save vector PDF

pdf(
  file = "msmc2_regional_demography_zoomed.pdf",
  width = 12,
  height = 5.7,
  family = "sans",
  useDingbats = FALSE,
  onefile = FALSE
)

plot_demographic_history()

dev.off()

## 17. Completion message

cat(
  paste0(
    "\nPlots completed:\n",
    "1. msmc2_regional_demography_zoomed.png\n",
    "2. msmc2_regional_demography_zoomed.pdf\n"
  )
)
