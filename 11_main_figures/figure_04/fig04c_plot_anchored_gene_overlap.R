# Figure 4c | Plot anchored gene overlap

# CHARLS-WGS cross-trait gene-overlap analysis
# Plot the anchored overlap matrix and module links.
# Reads the STEP-1 RDS and draws the Figure 4c-style heatmap + module network.
# Default main heatmap:
#   "anchored" = standard Jaccard on complete credible P<1e-6 gene sets,
# but a cell is shown only when >=1 shared gene is GWS
# (P<5e-8) in either trait.
# For direct apples-to-apples comparison, the SAME STEP-1 run also stores:
#   "raw"    = unmasked credible-gene Jaccard
#   "strict" = final strict lead-gene Jaccard
# The right-side Gene Share / FDR network is identical in all modes and is
# calculated from final clumped/nonisolated GWS lead genes.

suppressPackageStartupMessages({
  required_packages <- c(
    "tidyverse",
    "data.table",
    "scales",
    "linkET"
  )

  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]

  if (length(missing_packages)) {
    stop(
      "Missing R package(s): ",
      paste(
        missing_packages,
        collapse = ", "
      )
    )
  }

  library(tidyverse)
  library(data.table)
  library(scales)
  library(linkET)
})

# 1. USER CONFIGURATION

DATA_FILE <- file.path(
  "cross_trait_gene_overlap_v8_final_clean_step1",
  "cross_trait_gene_overlap_v8_plot_data.rds"
)

# Recommended:
HEATMAP_MODE <- "anchored"
# Other choices:
# HEATMAP_MODE <- "raw"
# HEATMAP_MODE <- "strict"

# If TRUE, Step2 additionally exports raw + anchored + strict comparison figures
# using exactly the same phenotype list/order and network.
EXPORT_ALL_THREE_MODES <- TRUE

OUTPUT_PREFIX <- "Figure4c_CrossTrait_GeneOverlap_v8_final_compact"

PDF_WIDTH <- 14.5
PDF_HEIGHT <- 11.5
PNG_DPI <- 600

SHOW_NS_LINKS <- TRUE
# Draw a red phenotype node / curve only when strict lead-gene sharing is > 0.
MIN_GENE_SHARE <- 0

# HEATMAP DISPLAY-ONLY FILTERS
# These parameters DO NOT change Step-1 statistics or the saved Jaccard values.
# They only hide weak cells in the plotted figure.
# Recommended FIRST look after isolated-candidate filtering:
#   JACCARD_PLOT_MIN = 0.00
# If the supported-signal matrix is still too dense, try 0.05, 0.08, or 0.10.
# 0.50 is extremely stringent and will usually make the matrix nearly blank.
JACCARD_PLOT_MIN <- 0.00

# Minimum number of shared genes required to display a pair.
# Default 1 preserves single-gene biological examples such as TMPRSS6/HBS1L.
MIN_SHARED_GENES_PLOT <- 1L

# Final compact Figure 4c phenotype policy.
# These four ordinary binary phenotypes were retained in Step1 but add no useful
# information to the current cross-trait panel, so they are omitted at plotting.
PLOT_EXCLUDED_TRAITS <- c(
  "Menopause",
  "Chewing ability",
  "Dentures",
  "Tooth loss",
  "Cystatin C"
)

# Stable phenotype order.
# Functional domains are fixed biologically; within domains the order is chosen
# to keep the observed overlap structure compact and readable.
CUSTOM_ORDER <- c(
  # 1. Hepatic / bilirubin / inflammatory / muscle
  "ALT",
  "AST",
  "GGT",
  "High CRP",
  "TBIL",
  "DBIL",
  "LDH",
  "CK",

  # 2. Cardiorenal
  "Creatinine",
 ## "Cystatin C",
  "Uric Acid",
  "BUN",
  "Hypertension",

  # 3. Lipid
  "Cholesterol",
  "LDL-C",
  "Liquid_ab",
  "HDL-C",
  "Triglycerides",

  # 4. Glycemic
  "Glucose",
  "HbA1c",
  "Diabetes",

  # 5. Hematologic / immune
  "Hemoglobin",
  "HCT",
  "MCV",
  "Platelet",
  "WBC",
  "Vitamin D"
)

# Right-side functional modules.
# Module Gene Share/FDR is recalculated below from the SAME strict final
# lead-gene sets saved in Step1; Jaccard values are untouched.
MODULES <- list(
  "Lipid Metabolism" = c(
    "Cholesterol",
    "LDL-C",
    "Liquid_ab",
    "HDL-C",
    "Triglycerides"
  ),
  "Hematologic Traits" = c(
    "Hemoglobin",
    "HCT",
    "MCV",
    "Platelet",
    "WBC"
  ),
  "Glycemic Regulation" = c(
    "Glucose",
    "HbA1c",
    "Diabetes"
  )
)

MODULE_ORDER <- c(
  "Lipid Metabolism",
  "Hematologic Traits",
  "Glycemic Regulation"
)

# Horizontal node shifts for the three module labels/red points.
# geom_couple() uses plot x-coordinate units rather than physical cm.
# For the current 28-trait / 14.5-inch layout, ~1.5 x-units is approximately
# 1 cm. Thus the requested top/middle/bottom shifts are ~1/2/3 cm.
MODULE_X_UNITS_PER_CM <- 1.5

MODULE_NODE_OFFSET_X <- list(
  "Lipid Metabolism" = -1 * MODULE_X_UNITS_PER_CM,
  "Hematologic Traits" = -2 * MODULE_X_UNITS_PER_CM,
  "Glycemic Regulation" = -3 * MODULE_X_UNITS_PER_CM
)

# 2. LOAD STEP-1 DATA

if (!file.exists(DATA_FILE)) {
  stop(
    "Cannot find STEP-1 RDS:\n",
    DATA_FILE
  )
}

cached <- readRDS(
  DATA_FILE
)

required_objects <- c(
  "display_traits",
  "jaccard_raw",
  "jaccard_GWS_anchored_display",
  "jaccard_strict_lead",
  "jaccard_pairs",
  "strict_lead_gene_sets",
  "trait_summary",
  "parameters"
)

missing_objects <- setdiff(
  required_objects,
  names(cached)
)

if (length(missing_objects)) {
  stop(
    "RDS is missing object(s): ",
    paste(
      missing_objects,
      collapse = ", "
    )
  )
}

display_traits <- as.character(
  cached$display_traits
)

trait_summary <- as.data.table(
  cached$trait_summary
)

jaccard_pairs <- as.data.table(
  cached$jaccard_pairs
)

strict_lead_gene_sets <- cached$strict_lead_gene_sets

# 3. ONE FIXED PHENOTYPE ORDER FOR ALL COMPARISONS

available_traits <- setdiff(
  display_traits,
  PLOT_EXCLUDED_TRAITS
)

final_order <- intersect(
  CUSTOM_ORDER,
  available_traits
)

extra_traits <- setdiff(
  available_traits,
  final_order
)

# Put additional GWS-supported disease/questionnaire traits after the core traits.
final_order <- c(
  final_order,
  sort(
    extra_traits
  )
)

if (!length(final_order)) {
  stop("No phenotypes remain for plotting.")
}

# 4. RECALCULATE MODULE Gene Share + HYPERGEOMETRIC P + BH-FDR
# The module definitions changed for presentation:
#   Cardiorenal–Erythroid Axis -> Hematologic Traits
# To keep the statistics correct, module links are recalculated here from the
# exact strict final lead-gene sets stored in the Step1 RDS.
# Definition remains unchanged:
#   Gene Share =
# |trait strict lead genes ∩ union(other traits in same module)| /
# |trait strict lead genes|
# Enrichment P = one-sided hypergeometric test
# FDR          = BH across all module-trait tests

all_lead_genes <- sort(
  unique(
    unlist(
      strict_lead_gene_sets,
      use.names = FALSE
    )
  )
)

all_lead_genes <- all_lead_genes[
  !is.na(all_lead_genes) &
    nzchar(all_lead_genes)
]

N_universe <- length(
  all_lead_genes
)

module_rows <- list()
module_index <- 0L

for (module_name in names(MODULES)) {

  requested <- intersect(
    MODULES[[module_name]],
    final_order
  )

  present <- intersect(
    requested,
    names(strict_lead_gene_sets)
  )

  # Need at least two module traits with strict lead genes for within-module
  # sharing to be interpretable.
  if (length(present) < 2L) {
    next
  }

  for (trait in present) {

    trait_genes <- intersect(
      strict_lead_gene_sets[[trait]],
      all_lead_genes
    )

    other_traits <- setdiff(
      present,
      trait
    )

    other_genes <- sort(
      unique(
        unlist(
          strict_lead_gene_sets[
            other_traits
          ],
          use.names = FALSE
        )
      )
    )

    other_genes <- intersect(
      other_genes,
      all_lead_genes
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

    gene_share <- if (n_trait > 0L) {
      n_shared / n_trait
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

links_data <- if (length(module_rows)) {
  rbindlist(
    module_rows,
    fill = TRUE
  )
} else {
  data.table()
}

if (nrow(links_data)) {

  links_data[
    ,
    FDR := p.adjust(
      P_value,
      method = "BH"
    )
  ]

  links_data[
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

  # Only positive strict lead-gene sharing produces a red point/curve.
  links_data <- links_data[
    spec %in% final_order &
      !is.na(Gene_Share) &
      Gene_Share > MIN_GENE_SHARE
  ]

  links_data[
    ,
    env := factor(
      env,
      levels = intersect(
        MODULE_ORDER,
        unique(
          as.character(env)
        )
      )
    )
  ]

  links_data[
    ,
    spec := factor(
      spec,
      levels = final_order
    )
  ]

  links_data[
    ,
    FDR_group := factor(
      FDR_group,
      levels = c(
        "< 0.001",
        "0.001-<0.01",
        "0.01-<0.05",
        ">= 0.05"
      )
    )
  ]

  if (!SHOW_NS_LINKS) {
    links_data <- links_data[
      !is.na(FDR) &
        FDR < 0.05
    ]
  }
}

# 5. MATRIX SELECTOR + DISPLAY-ONLY FILTER

get_matrix <- function(mode) {
  if (mode == "anchored") {
    mat <- cached$jaccard_GWS_anchored_display

  } else if (mode == "raw") {
    mat <- cached$jaccard_raw

  } else if (mode == "strict") {
    mat <- cached$jaccard_strict_lead

  } else {
    stop(
      "HEATMAP_MODE must be 'anchored', 'raw', or 'strict'."
    )
  }

  if (!is.matrix(mat)) {
    mat <- as.matrix(
      mat
    )
  }

  missing_traits <- setdiff(
    final_order,
    rownames(mat)
  )

  if (length(missing_traits)) {
    stop(
      "Matrix is missing retained trait(s): ",
      paste(
        missing_traits,
        collapse = ", "
      )
    )
  }

  mat[
    final_order,
    final_order,
    drop = FALSE
  ]
}

get_shared_gene_count <- function(
  trait1,
  trait2,
  mode
) {
  if (trait1 == trait2) {
    return(Inf)
  }

  if (mode %in% c(
    "raw",
    "anchored"
  )) {
    hit <- jaccard_pairs[
      (Trait1 == trait1 & Trait2 == trait2) |
        (Trait1 == trait2 & Trait2 == trait1)
    ]

    if (!nrow(hit)) {
      return(0L)
    }

    return(
      as.integer(
        hit$N_shared[1]
      )
    )
  }

  # strict mode: count overlap directly from final lead gene sets.
  g1 <- if (
    trait1 %in% names(
      strict_lead_gene_sets
    )
  ) {
    strict_lead_gene_sets[[trait1]]
  } else {
    character()
  }

  g2 <- if (
    trait2 %in% names(
      strict_lead_gene_sets
    )
  ) {
    strict_lead_gene_sets[[trait2]]
  } else {
    character()
  }

  length(
    intersect(
      g1,
      g2
    )
  )
}

apply_display_filters <- function(
  mat,
  mode
) {
  plot_mat <- mat

  if (
    !is.numeric(JACCARD_PLOT_MIN) ||
      length(JACCARD_PLOT_MIN) != 1L ||
      is.na(JACCARD_PLOT_MIN) ||
      JACCARD_PLOT_MIN < 0 ||
      JACCARD_PLOT_MIN > 1
  ) {
    stop(
      "JACCARD_PLOT_MIN must be a single number between 0 and 1."
    )
  }

  if (
    !is.numeric(MIN_SHARED_GENES_PLOT) ||
      length(MIN_SHARED_GENES_PLOT) != 1L ||
      is.na(MIN_SHARED_GENES_PLOT) ||
      MIN_SHARED_GENES_PLOT < 0
  ) {
    stop(
      "MIN_SHARED_GENES_PLOT must be a non-negative integer."
    )
  }

  n <- nrow(
    plot_mat
  )

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) {
        next
      }

      trait_i <- rownames(
        plot_mat
      )[i]

      trait_j <- colnames(
        plot_mat
      )[j]

      shared_n <- get_shared_gene_count(
        trait_i,
        trait_j,
        mode
      )

      hide_cell <- (
        is.na(plot_mat[i, j]) ||
          plot_mat[i, j] < JACCARD_PLOT_MIN ||
          shared_n < MIN_SHARED_GENES_PLOT
      )

      if (hide_cell) {
        plot_mat[i, j] <- 0
      }
    }
  }

  plot_mat
}

get_plot_matrix <- function(mode) {
  apply_display_filters(
    get_matrix(
      mode
    ),
    mode
  )
}

# 6. DRAW ONE MODE

draw_one_mode <- function(mode) {
  mat <- get_plot_matrix(
    mode
  )

  cor_obj <- as_correlate(
    mat
  )

  p <- qcorrplot(
    cor_obj,
    type = "lower",
    diag = FALSE
  ) +
    geom_tile(
      fill = "#FFFDF2",
      color = "#E0E0E0",
      linewidth = 0.20
    ) +
    geom_square() +
    scale_fill_gradientn(
      colors = c(
        "#FFF7BC",
        "#FEE391",
        "#FEC44F",
        "#FE9929",
        "#CC4C02",
        "#8C2D04"
      ),
      values = scales::rescale(
        c(
          0,
          0.05,
          0.15,
          0.30,
          0.60,
          1
        )
      ),
      limits = c(
        0,
        1
      ),
      name = "Jaccard Index",
      na.value = "#FFF7BC"
    )

  if (nrow(links_data)) {
    p <- p +
      geom_couple(
        data = links_data,
        mapping = aes(
          colour = FDR_group,
          size = Gene_Share
        ),
        node.colour = "#D73027",
        node.size = 3,
        curvature = 0.20,
        offset_x = MODULE_NODE_OFFSET_X
      ) +
      scale_color_manual(
        values = c(
          "< 0.001" = "#1B7837",
          "0.001-<0.01" = "#2166AC",
          "0.01-<0.05" = "#E66101",
          ">= 0.05" = "#BDBDBD"
        ),
        drop = FALSE,
        name = "Enrichment FDR"
      ) +
      scale_size_continuous(
        range = c(
          0.35,
          1.35
        ),
        limits = c(
          0,
          1
        ),
        breaks = c(
          0.25,
          0.50,
          0.75,
          1.00
        ),
        labels = c(
          "0.25",
          "0.50",
          "0.75",
          "1.00"
        ),
        name = "Gene Share"
      )
  }

  p +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 8,
        color = "black"
      ),
      axis.text.y = element_text(
        size = 8,
        color = "black"
      ),
      legend.position = "right",
      legend.box = "vertical",
      panel.background = element_blank(),
      plot.margin = margin(
        8,
        16,
        8,
        8
      )
    )
}

# 7. EXPORT HELPER

export_mode <- function(mode, suffix) {
  p <- draw_one_mode(
    mode
  )

  prefix <- paste0(
    OUTPUT_PREFIX,
    "_",
    suffix
  )

  ggsave(
    paste0(
      prefix,
      ".pdf"
    ),
    p,
    width = PDF_WIDTH,
    height = PDF_HEIGHT,
    units = "in",
    device = cairo_pdf
  )

  ggsave(
    paste0(
      prefix,
      ".png"
    ),
    p,
    width = PDF_WIDTH,
    height = PDF_HEIGHT,
    units = "in",
    dpi = PNG_DPI,
    bg = "white"
  )

  mat <- get_plot_matrix(
    mode
  )

  fwrite(
    data.table(
      Trait = rownames(
        mat
      ),
      as.data.table(
        mat
      )
    ),
    paste0(
      prefix,
      "_matrix_used.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    na = ""
  )

  invisible(
    p
  )
}

# 8. EXPORT MAIN FIGURE

main_plot <- export_mode(
  HEATMAP_MODE,
  paste0(
    "MAIN_",
    HEATMAP_MODE
  )
)

# Optional direct comparison outputs from the SAME Step-1 dataset.
if (EXPORT_ALL_THREE_MODES) {
  other_modes <- setdiff(
    c(
      "raw",
      "anchored",
      "strict"
    ),
    HEATMAP_MODE
  )

  for (m in other_modes) {
    export_mode(
      m,
      paste0(
        "COMPARE_",
        m
      )
    )
  }
}

# Audit files.
module_definition_used <- rbindlist(
  lapply(
    names(MODULES),
    function(module_name) {
      data.table(
        Module = module_name,
        Trait = MODULES[[module_name]]
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  module_definition_used,
  paste0(
    OUTPUT_PREFIX,
    "_module_definition_used.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  links_data,
  paste0(
    OUTPUT_PREFIX,
    "_module_links_used.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  trait_summary[
    PLOT_LABEL %in% final_order
  ],
  paste0(
    OUTPUT_PREFIX,
    "_traits_used.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = ""
)

message("\n============================================================")
message("STEP 2 v8 FINAL COMPACT COMPLETED")
message("============================================================")
message("Main heatmap mode: ", HEATMAP_MODE)
message("Phenotypes plotted: ", length(final_order))
message("Jaccard display minimum: ", JACCARD_PLOT_MIN)
message("Minimum shared genes displayed: ", MIN_SHARED_GENES_PLOT)
message("Network links plotted: ", nrow(links_data))
message("Plot-only traits excluded: ", paste(PLOT_EXCLUDED_TRAITS, collapse = "; "))
message("Module nodes shifted left by approximately 1 / 2 / 3 cm.")
message("Main output prefix: ", OUTPUT_PREFIX, "_MAIN_", HEATMAP_MODE)
message("Comparison modes exported: ", EXPORT_ALL_THREE_MODES)
message("============================================================")
