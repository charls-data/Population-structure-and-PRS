# Figure 4b | Plot multitrait manhattan 3d
# The display ceiling of 80 applies only to the plotted values.

# CHARLS Figure 4b -- refined 3D multi-trait Manhattan plot
# v6: PCA-corrected raw GWAS -> explicit phenotype de-duplication ->
# display-only genomic thinning -> new transparent cache -> plot

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Package 'data.table' is required.")
  if (!requireNamespace("scatterplot3d", quietly = TRUE)) stop("Package 'scatterplot3d' is required.")
  if (!requireNamespace("scales", quietly = TRUE)) stop("Package 'scales' is required.")
  library(data.table)
  library(scatterplot3d)
  library(scales)
})

# 0. USER CONFIGURATION

# Folder(s) containing PCA-corrected PLINK2 GWAS outputs.
# Expected filename prefixes are the same as the current project:
#   gwas_cont_filt_withpca.<trait>.glm.linear[.gz]
#   gwas_pheno_bi_withpca.<trait>.glm.logistic.hybrid[.gz]
#   gwas_disease_bi_withpca.<trait>.glm.logistic.hybrid[.gz]
GWAS_DIRS <- c(".")
RECURSIVE_SEARCH <- FALSE

# Curated trait names used in the cross-trait workflow. If absent, fallback names
# are generated from phenotype codes.
TRAIT_MAP_FILE <- "trait_map_curated.tsv"

# IMPORTANT: first run = TRUE. After Figure4b_plot_data_v6.rds is created and
# checked, set to FALSE for fast plotting-only reruns.
REBUILD_PLOT_DATA <- FALSE
CACHE_FILE <- "Figure4b_plot_data_v6.rds"

OUT_PDF <- "Figure4b_3D_Manhattan_refined_v6.pdf"
OUT_TRAIT_MANIFEST <- "Figure4b_trait_manifest_v6.tsv"
OUT_DUP_DIAG <- "Figure4b_duplicate_label_diagnostics_v6.tsv"

# Genome-wide significance.
P_GWS <- 5e-8

# Display thinning only; this does NOT alter the GWAS results.
# 1) retain every variant with P < P_KEEP_ALL;
# 2) for the remaining variants, retain the lowest-P variant in each BIN_SIZE_BP
# genomic bin. This restores a visible low-level Manhattan background without
# drawing tens/hundreds of millions of points per phenotype.
P_KEEP_ALL <- 1e-5
BIN_SIZE_BP <- 4e6

# Z-axis display cap. Very strong associations are capped for drawing rather than
# physically deleted. The original P values remain in the cache.
Z_CAP <- 80

# 3D layout. Kept close to the previous accepted Figure 4b geometry.
PLOT_WIDTH <- 14.5
PLOT_HEIGHT <- 8.2
PLOT_ANGLE <- 45
SCALE_Y <- 1.55
GROUP_GAP <- 0.75

# Point appearance: background first, then stronger layers on top.
BG_CEX <- 0.25
BG_ALPHA <- 0.24
SUG_CEX <- 0.30
SUG_ALPHA <- 0.62
GWS_CEX <- 0.34
GWS_ALPHA <- 0.88

# 1. Phenotype selection and removal of duplicate definitions

# Known self-report duplicates / threshold-derived / redundant traits.
# NOTE: Liquid_ab is intentionally NOT excluded; it is retained as the objective
# blood-test dyslipidemia phenotype. Cystatin C is additionally removed here
# because it was dropped after the QC review.
DUPLICATE_OR_DERIVED_EXCLUDED_CODES <- c(
  "Cdisease_1", "Cdisease_2", "Cdisease_3",
  "Anemia",
  "bl_ibil",
  "BUN_h", "CHO_h", "CYSc_h", "HDL_l", "LDL_h", "TG_h", "UA_h", "VD_l",
  "Diagnosed_hyp_conditional",
  "Kidney_GFR_EPI",
  "Metabolic_disease",
  "Pre_diabetes",
  "Dyslipidemia",
  "Liver",        # duplicate of Liver diseases
  "bl_cysc"       # current project decision: remove Cystatin C from downstream figures
)

# Disease traits are shown only if the PCA-corrected GWAS contains >=1 GWS hit.
KEEP_DISEASE_ONLY_IF_GWS <- FALSE

# If two remaining files collapse to the same standardized label, prefer:
# continuous > phenotype_binary > disease_binary.
SOURCE_PRIORITY <- c(
  continuous = 1L,
  phenotype_binary = 2L,
  disease_binary = 3L,
  unknown = 4L
)

# 2. LABELS AND BIOLOGICALLY CLEANER GROUPING

DISEASE_MAP <- c(
  "Cdisease_1"  = "Hypertension",
  "Cdisease_2"  = "Dyslipidemia",
  "Cdisease_3"  = "Diabetes",
  "Cdisease_4"  = "Cancer",
  "Cdisease_5"  = "Lung diseases",
  "Cdisease_6"  = "Liver diseases",
  "Cdisease_7"  = "Heart diseases",
  "Cdisease_8"  = "Stroke",
  "Cdisease_9"  = "Kidney diseases",
  "Cdisease_10" = "Digestive disease",
  "Cdisease_11" = "Emotional problems",
  "Cdisease_12" = "Memory-related disease",
  "Cdisease_13" = "Atrophy",
  "Cdisease_14" = "Parkinson disease",
  "Cdisease_15" = "Arthritis/rheumatism",
  "Cdisease_16" = "Asthma"
)

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

norm_code <- function(x) tolower(gsub("[^a-zA-Z0-9]+", "", clean_text(x)))

first_existing_column <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (!length(hit)) return(NA_character_)
  hit[1]
}

pretty_trait_label_one <- function(s) {
  s <- clean_text(s)
  sl <- tolower(s)

  if (grepl("alanine aminotransferase|(^|[^a-z])alt([^a-z]|$)", sl)) return("ALT")
  if (grepl("aspartate aminotransferase|(^|[^a-z])ast([^a-z]|$)", sl)) return("AST")
  if (grepl("gamma[- ]?glutamyl|(^|[^a-z])ggt([^a-z]|$)", sl)) return("GGT")

  if (grepl("total bilirubin|(^|[^a-z])tbil([^a-z]|$)", sl)) return("TBIL")
  if (grepl("indirect bilirubin|(^|[^a-z])ibil([^a-z]|$)", sl)) return("IBIL")
  if (grepl("direct bilirubin|(^|[^a-z])dbil([^a-z]|$)", sl)) return("DBIL")
  if (grepl("lactate dehydrogenase|(^|[^a-z])ldh([^a-z]|$)", sl)) return("LDH")

  if (grepl("serum creatinine|^creatinine$", sl)) return("Creatinine")
  if (grepl("cystatin[ -]?c", sl)) return("Cystatin C")
  if (grepl("serum urate|uric acid|urate/uric", sl)) return("Uric Acid")
  if (grepl("blood urea nitrogen|(^|[^a-z])bun([^a-z]|$)", sl)) return("BUN")

  if (grepl("hba1c|hbalc|glycated hemoglobin|glycated haemoglobin", sl)) return("HbA1c")
  if (grepl("hemoglobin|haemoglobin", sl)) return("Hemoglobin")
  if (grepl("hematocrit|haematocrit|(^|[^a-z])hct([^a-z]|$)", sl)) return("HCT")
  if (grepl("mean corpuscular volume|(^|[^a-z])mcv([^a-z]|$)", sl)) return("MCV")
  if (grepl("white blood cell|(^|[^a-z])wbc([^a-z]|$)", sl)) return("WBC")
  if (grepl("platelet", sl)) return("Platelet")

  if (grepl("creatine kinase|(^|[^a-z])ck([^a-z]|$)", sl)) return("CK")

  if (grepl("ldl cholesterol|low density lipoprotein|low-density lipoprotein", sl)) return("LDL-C")
  if (grepl("hdl cholesterol|high density lipoprotein|high-density lipoprotein", sl)) return("HDL-C")
  if (grepl("total cholesterol|^cholesterol$", sl)) return("Cholesterol")
  if (grepl("triglyceride", sl)) return("Triglycerides")
  if (grepl("dyslipidem", sl)) return("Dyslipidemia")
  if (grepl("liquid[ _-]?ab", sl)) return("Liquid Ab")

  if (grepl("blood glucose|fasting glucose|^glucose$", sl)) return("Glucose")
  if (grepl("type 2 diabetes|^diabetes$", sl)) return("Diabetes")
  if (grepl("hypertension", sl)) return("Hypertension")

  if (grepl("c-reactive protein|high crp|(^|[^a-z])crp([^a-z]|$)", sl)) return("High CRP")
  if (grepl("vitamin d", sl)) return("Vitamin D")
  if (grepl("menopause", sl)) return("Menopause")

  if (grepl("lung disease", sl)) return("Lung diseases")
  if (grepl("parkinson", sl)) return("Parkinson disease")

  s
}

pretty_trait_label <- function(x) vapply(x, pretty_trait_label_one, character(1))

fallback_label_from_code <- function(code) {
  if (code %in% names(DISEASE_MAP)) return(unname(DISEASE_MAP[code]))

  z <- tolower(code)
  lookup <- c(
    "bl_alt" = "ALT", "bl_ast" = "AST", "bl_ggt" = "GGT",
    "bl_tbil" = "TBIL", "bl_dbil" = "DBIL", "bl_ibil" = "IBIL",
    "bl_ldh" = "LDH", "bl_bun" = "BUN", "bl_crea" = "Creatinine",
    "bl_ua" = "Uric Acid", "bl_cysc" = "Cystatin C",
    "bl_ldl" = "LDL-C", "bl_hdl" = "HDL-C", "bl_tg" = "Triglycerides",
    "bl_cho" = "Cholesterol", "bl_wbc" = "WBC", "bl_mcv" = "MCV",
    "bl_plt" = "Platelet", "bl_hct" = "HCT", "bl_hgb" = "Hemoglobin",
    "bl_glu" = "Glucose", "bl_hbalc" = "HbA1c", "bl_hba1c" = "HbA1c",
    "bl_ck" = "CK", "bl_vd" = "Vitamin D",
    "hypertension" = "Hypertension", "diabetes" = "Diabetes",
    "dyslipidemia" = "Dyslipidemia", "liquid_ab" = "Liquid Ab",
    "crp_h" = "High CRP", "menopause" = "Menopause"
  )
  if (z %in% names(lookup)) return(unname(lookup[z]))
  code
}

# Grouping is mainly biological; analysis-type categories are used only for the
# heterogeneous binary/disease layers. Two deliberate refinements vs v5:
# Uric Acid -> Glycemic/Metabolic rather than Renal
# LDH -> Other Biomarkers rather than Liver/Biliary (LDH is nonspecific)
assign_group_one <- function(label, analysis_type) {
  if (analysis_type == "disease_binary") return("Disease")

  # Primary binary traits remain together to avoid inventing many one-trait groups.
  if (analysis_type == "phenotype_binary") return("Clinical Binary")

  if (label %in% c("ALT", "AST", "GGT", "TBIL", "DBIL")) return("Liver/Biliary")
  if (label %in% c("Creatinine", "BUN")) return("Renal")
  if (label %in% c("Cholesterol", "LDL-C", "HDL-C", "Triglycerides")) return("Lipids")
  if (label %in% c("WBC", "Platelet", "Hemoglobin", "HCT", "MCV")) return("Hematologic")
  if (label %in% c("Glucose", "HbA1c", "Uric Acid")) return("Glycemic/Metabolic")
  return("Other Biomarkers")
}

GROUP_ORDER <- c(
  "Liver/Biliary",
  "Renal",
  "Lipids",
  "Hematologic",
  "Glycemic/Metabolic",
  "Other Biomarkers",
  "Clinical Binary",
  "Disease"
)

# Kept close to the existing Figure 4b palette to avoid changing the whole visual language.
group_colors <- c(
  "Liver/Biliary"      = "#D55E00",
  "Renal"              = "#E69F00",
  "Lipids"             = "#009E73",
  "Hematologic"        = "#56B4E9",
  "Glycemic/Metabolic" = "#CC79A7",
  "Other Biomarkers"   = "#0072B2",
  "Clinical Binary"    = "#F0E442",
  "Disease"            = "#999999"
)

WITHIN_GROUP_ORDER <- c(
  "ALT", "AST", "GGT", "TBIL", "DBIL",
  "Creatinine", "BUN",
  "Cholesterol", "LDL-C", "HDL-C", "Triglycerides",
  "WBC", "Platelet", "Hemoglobin", "HCT", "MCV",
  "Glucose", "HbA1c", "Uric Acid",
  "High CRP", "Vitamin D", "CK", "LDH",
  "Hypertension", "Diabetes", "Liquid Ab", "Menopause",
  "Cancer", "Lung diseases", "Liver diseases", "Heart diseases", "Stroke",
  "Kidney diseases", "Digestive disease", "Emotional problems",
  "Memory-related disease", "Atrophy", "Parkinson disease",
  "Arthritis/rheumatism", "Asthma"
)

# 3. GRCh38 CHROMOSOME MAP

chr_map <- data.table(
  CHR = 1:22,
  L = c(
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
    159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
    114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
    58617616, 64444167, 46709983, 50818468
  )
)
chr_map[, offset := c(0, cumsum(L)[-.N])]
chr_map[, center := offset + L / 2]

# 4. DISCOVER RAW PCA-CORRECTED GWAS FILES

parse_gwas_meta <- function(path) {
  b <- basename(path)
  code <- b
  atype <- "unknown"

  if (grepl("^gwas_cont_filt_withpca\\.", b)) {
    code <- sub("^gwas_cont_filt_withpca\\.", "", b)
    code <- sub("\\.glm\\.linear(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "continuous"
  } else if (grepl("^gwas_pheno_bi_withpca\\.", b)) {
    code <- sub("^gwas_pheno_bi_withpca\\.", "", b)
    code <- sub("\\.glm\\.logistic(?:\\.hybrid)?(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "phenotype_binary"
  } else if (grepl("^gwas_disease_bi_withpca\\.", b)) {
    code <- sub("^gwas_disease_bi_withpca\\.", "", b)
    code <- sub("\\.glm\\.logistic(?:\\.hybrid)?(?:\\.gz)?$", "", code, perl = TRUE)
    atype <- "disease_binary"
  } else {
    return(NULL)
  }

  data.table(
    file_path = normalizePath(path, mustWork = TRUE),
    file_name = b,
    PHENOTYPE_CODE = code,
    ANALYSIS_TYPE = atype
  )
}

find_gwas_files <- function() {
  out <- character()
  pat <- "^gwas_(cont_filt|pheno_bi|disease_bi)_withpca\\..*\\.glm\\.(linear|logistic(\\.hybrid)?)(\\.gz)?$"
  for (d in GWAS_DIRS) {
    if (!dir.exists(d)) stop("GWAS directory does not exist: ", d)
    out <- c(out, list.files(d, pattern = pat, full.names = TRUE,
                             recursive = RECURSIVE_SEARCH))
  }
  sort(unique(out))
}

# 5. STREAM-THIN ONE GWAS FILE

# This Linux/SGE-friendly AWK pass avoids loading the full WGS GWAS file into R.
# It preserves every P<P_KEEP_ALL point plus one lowest-P point per genomic bin
# from the remaining variants. TEST=ADD is used when a TEST column is present.
read_thinned_gwas <- function(path) {
  if (!nzchar(Sys.which("awk"))) stop("awk was not found in PATH.")

  awk_program <- paste0(
    'BEGIN{FS=OFS="\\t"} ',
    'NR==1{',
      'for(i=1;i<=NF;i++){',
        'h=$i; gsub(/^#/,"",h); ',
        'if(h=="CHROM") ccol=i; else if(h=="POS") poscol=i; ',
        'else if(h=="P") pcol=i; else if(h=="TEST") tcol=i;',
      '} ',
      'if(!ccol||!poscol||!pcol){exit 91} ',
      'next',
    '} ',
    '{',
      'if(tcol && $tcol!="ADD") next; ',
      'c=$ccol; gsub(/^chr/,"",c); ',
      'if(c!~/^[0-9]+$/ || c<1 || c>22) next; ',
      'pos=$poscol+0; pv=$pcol; ',
      'if(pos<=0 || pv=="" || pv=="NA" || pv==".") next; ',
      'p=pv+0; ',
      'if(p==0 && pv ~ /^0([.]0*)?([eE][+-]?[0-9]+)?$/) p=1e-300; ',
      'if(p<=0 || p>1) next; ',
      'if(p<pkeep){printf "%s\\t%d\\t%.17g\\t1\\n",c,pos,p; next} ',
      'bin=int((pos-1)/binsize); key=c SUBSEP bin; ',
      'if(!(key in minp) || p<minp[key]){minp[key]=p; minpos[key]=pos; minchr[key]=c}',
    '} ',
    'END{',
      'for(k in minp) printf "%s\\t%d\\t%.17g\\t0\\n",minchr[k],minpos[k],minp[k]',
    '}'
  )

  awk_args <- paste(
    "awk",
    paste0("-v pkeep=", format(P_KEEP_ALL, scientific = TRUE)),
    paste0("-v binsize=", as.integer(BIN_SIZE_BP)),
    shQuote(awk_program)
  )

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    cmd <- paste("gzip -dc", shQuote(path), "|", awk_args)
  } else {
    cmd <- paste(awk_args, shQuote(path))
  }

  d <- tryCatch(
    fread(cmd = cmd, sep = "\t", header = FALSE,
          col.names = c("CHR", "POS", "P", "keep_all"),
          showProgress = FALSE),
    error = function(e) {
      stop("Failed while reading/thinning: ", basename(path), "\n", conditionMessage(e))
    }
  )

  if (!nrow(d)) return(data.table(CHR=integer(), POS=integer(), P=numeric(), keep_all=integer()))

  d[, CHR := as.integer(CHR)]
  d[, POS := as.integer(POS)]
  d[, P := as.numeric(P)]
  d[, keep_all := as.integer(keep_all)]
  d <- d[!is.na(CHR) & CHR %between% c(1L,22L) & !is.na(POS) & POS > 0 & !is.na(P) & P > 0 & P <= 1]

  # A variant can appear both as keep-all and as a bin minimum only in edge cases;
  # keep the strongest/signal-layer representation deterministically.
  setorder(d, CHR, POS, P, -keep_all)
  d <- unique(d, by = c("CHR", "POS", "P"))
  d[]
}

# 6. BUILD THE NEW FIGURE-4b CACHE

build_plot_data <- function() {
  gwas_files <- find_gwas_files()
  if (!length(gwas_files)) {
    stop(
      "No PCA-corrected raw GWAS files found. Expected names such as:\n",
      "  gwas_cont_filt_withpca.<trait>.glm.linear\n",
      "  gwas_pheno_bi_withpca.<trait>.glm.logistic.hybrid\n",
      "  gwas_disease_bi_withpca.<trait>.glm.logistic.hybrid"
    )
  }

  meta_list <- Filter(Negate(is.null), lapply(gwas_files, parse_gwas_meta))
  meta <- rbindlist(meta_list, fill = TRUE)
  if (!nrow(meta)) stop("GWAS files were found, but none matched the expected PCA-corrected naming scheme.")

  meta[, CODE_KEY := norm_code(PHENOTYPE_CODE)]

  # If both plain/gz or logistic/logistic.hybrid duplicates exist for one code,
  # prefer logistic.hybrid, then uncompressed only as a stable tiebreaker.
  meta[, FILE_PRIORITY := fifelse(grepl("logistic\\.hybrid", file_name), 1L,
                                  fifelse(grepl("logistic", file_name), 2L, 1L))]
  meta[, COMP_PRIORITY := fifelse(grepl("\\.gz$", file_name), 2L, 1L)]
  setorder(meta, CODE_KEY, FILE_PRIORITY, COMP_PRIORITY, file_name)
  meta[, KEEP_CODE_FILE := seq_len(.N) == 1L, by = CODE_KEY]

  duplicate_file_codes <- meta[KEEP_CODE_FILE == FALSE,
                               .(file_name, PHENOTYPE_CODE, ANALYSIS_TYPE,
                                 reason = "duplicate raw file for same phenotype code")]
  meta <- meta[KEEP_CODE_FILE == TRUE]

  # Curated names.
  if (file.exists(TRAIT_MAP_FILE)) {
    tm0 <- fread(TRAIT_MAP_FILE, sep = "\t", quote = "", na.strings = c("", "NA"),
                 check.names = FALSE, showProgress = FALSE)
    code_col <- first_existing_column(names(tm0), c("phenotype_code", "PHENOTYPE_CODE", "code"))
    name_col <- first_existing_column(names(tm0), c("display_name", "PHENOTYPE", "phenotype", "trait"))
    if (!is.na(code_col) && !is.na(name_col)) {
      tm <- unique(tm0[, .(CODE_KEY = norm_code(get(code_col)),
                           MAP_DISPLAY_NAME = clean_text(get(name_col)))], by = "CODE_KEY")
      meta <- merge(meta, tm, by = "CODE_KEY", all.x = TRUE, sort = FALSE)
    } else {
      warning("trait_map_curated.tsv exists but code/name columns were not recognized; using fallback labels.")
      meta[, MAP_DISPLAY_NAME := NA_character_]
    }
  } else {
    meta[, MAP_DISPLAY_NAME := NA_character_]
    warning("trait_map_curated.tsv not found; using fallback labels from phenotype codes.")
  }

  meta[is.na(MAP_DISPLAY_NAME) | !nzchar(MAP_DISPLAY_NAME),
       MAP_DISPLAY_NAME := vapply(PHENOTYPE_CODE, fallback_label_from_code, character(1))]
  meta[, PLOT_LABEL := pretty_trait_label(MAP_DISPLAY_NAME)]

  # Explicit hard exclusions.
  excluded_key <- norm_code(DUPLICATE_OR_DERIVED_EXCLUDED_CODES)
  meta[, EXCLUDE_REASON := ""]
  meta[CODE_KEY %in% excluded_key, EXCLUDE_REASON := "known duplicate/derived/QC-excluded phenotype"]
  meta[PLOT_LABEL == "Cystatin C", EXCLUDE_REASON := "Cystatin C removed after phenotype QC"]

  candidate <- meta[EXCLUDE_REASON == ""]

  # Deterministic label-level de-duplication.
  candidate[, SOURCE_PRIORITY_NUM := unname(SOURCE_PRIORITY[ANALYSIS_TYPE])]
  candidate[is.na(SOURCE_PRIORITY_NUM), SOURCE_PRIORITY_NUM := SOURCE_PRIORITY[["unknown"]]]
  setorder(candidate, PLOT_LABEL, SOURCE_PRIORITY_NUM, PHENOTYPE_CODE)

  dup_diag <- candidate[, .(
    N_FILES = .N,
    CODES = paste(PHENOTYPE_CODE, collapse = ";"),
    TYPES = paste(ANALYSIS_TYPE, collapse = ";"),
    FILES = paste(file_name, collapse = ";")
  ), by = PLOT_LABEL][N_FILES > 1L]
  fwrite(dup_diag, OUT_DUP_DIAG, sep = "\t", quote = FALSE, na = "")

  candidate[, KEEP_AFTER_LABEL_DEDUP := seq_len(.N) == 1L, by = PLOT_LABEL]
  label_dropped <- candidate[KEEP_AFTER_LABEL_DEDUP == FALSE,
                             .(file_name, PHENOTYPE_CODE, ANALYSIS_TYPE,
                               reason = "duplicate standardized label; lower-priority source")]
  candidate <- candidate[KEEP_AFTER_LABEL_DEDUP == TRUE]

  message("\n>>> Phenotypes after hard de-duplication / label de-duplication: ", nrow(candidate))
  message(">>> Reading PCA-corrected raw GWAS files with display-only thinning...")

  plot_list <- list()
  trait_stats <- vector("list", nrow(candidate))

  for (i in seq_len(nrow(candidate))) {
    m <- candidate[i]
    message(sprintf("[%d/%d] %s -> %s", i, nrow(candidate), m$PHENOTYPE_CODE, m$PLOT_LABEL))
    d <- read_thinned_gwas(m$file_path)

    if (nrow(d)) {
      d[, `:=`(
        PHENOTYPE_CODE = m$PHENOTYPE_CODE,
        label = m$PLOT_LABEL,
        analysis_type = m$ANALYSIS_TYPE
      )]
      minp <- min(d$P, na.rm = TRUE)
      ngws <- sum(d$P < P_GWS, na.rm = TRUE)
    } else {
      minp <- NA_real_
      ngws <- 0L
    }

    plot_list[[m$PHENOTYPE_CODE]] <- d
    trait_stats[[i]] <- data.table(
      PHENOTYPE_CODE = m$PHENOTYPE_CODE,
      PLOT_LABEL = m$PLOT_LABEL,
      ANALYSIS_TYPE = m$ANALYSIS_TYPE,
      N_PLOT_POINTS_PRE_FILTER = nrow(d),
      MIN_P = minp,
      N_GWS_PLOT_POINTS = ngws
    )
  }

  stats <- rbindlist(trait_stats, fill = TRUE)
  candidate <- merge(candidate, stats,
                     by = c("PHENOTYPE_CODE", "PLOT_LABEL", "ANALYSIS_TYPE"),
                     all.x = TRUE, sort = FALSE)

  # Disease retention rule used in the cleaned cross-trait figure:
  # continuous and ordinary binary traits are retained; disease traits require GWS.
  candidate[, KEEP_FINAL := TRUE]
  candidate[, FINAL_EXCLUDE_REASON := ""]
  if (KEEP_DISEASE_ONLY_IF_GWS) {
    candidate[ANALYSIS_TYPE == "disease_binary" & (is.na(MIN_P) | MIN_P >= P_GWS),
              `:=`(KEEP_FINAL = FALSE,
                   FINAL_EXCLUDE_REASON = "disease trait without genome-wide significant hit")]
  }

  kept <- candidate[KEEP_FINAL == TRUE]
  if (!nrow(kept)) stop("No phenotypes remain after de-duplication / disease-result filtering.")

  # Combine only retained trait point layers.
  keep_codes <- kept$PHENOTYPE_CODE
  df_plot <- rbindlist(plot_list[keep_codes], fill = TRUE, use.names = TRUE)
  if (!nrow(df_plot)) stop("Retained phenotypes contain no drawable GWAS points.")

  # Group assignment.
  kept[, group := mapply(assign_group_one, PLOT_LABEL, ANALYSIS_TYPE, USE.NAMES = FALSE)]

  # Within-group ordering.
  kept[, order_rank := match(PLOT_LABEL, WITHIN_GROUP_ORDER)]
  kept[is.na(order_rank), order_rank := length(WITHIN_GROUP_ORDER) + frank(PLOT_LABEL, ties.method = "dense")]
  kept[, group_rank := match(group, GROUP_ORDER)]
  setorder(kept, group_rank, order_rank, PLOT_LABEL)

  # Add small gaps only BETWEEN groups, not between every phenotype.
  kept[, y_idx := NA_real_]
  cursor <- 1
  for (g in GROUP_ORDER) {
    idx <- which(kept$group == g)
    if (!length(idx)) next
    kept$y_idx[idx] <- cursor + seq_along(idx) - 1
    cursor <- cursor + length(idx) + GROUP_GAP
  }

  pheno_info <- kept[, .(
    PHENOTYPE_CODE,
    label = PLOT_LABEL,
    analysis_type = ANALYSIS_TYPE,
    group,
    y_idx,
    MIN_P,
    N_GWS_PLOT_POINTS,
    N_PLOT_POINTS_PRE_FILTER,
    file_name,
    file_path
  )]

  df_plot <- merge(df_plot,
                   pheno_info[, .(PHENOTYPE_CODE, group, y_idx)],
                   by = "PHENOTYPE_CODE", all.x = TRUE, sort = FALSE)

  df_plot <- merge(df_plot,
                   chr_map[, .(CHR, offset)],
                   by = "CHR", all.x = TRUE, sort = FALSE)
  df_plot[, POS_cum := offset + POS]
  df_plot[, logP := -log10(P)]
  df_plot[, logP_draw := pmin(logP, Z_CAP)]
  df_plot[, layer := fifelse(P < P_GWS, "GWS",
                             fifelse(P < P_KEEP_ALL, "suggestive", "background"))]

  groups <- GROUP_ORDER[GROUP_ORDER %in% unique(pheno_info$group)]

  # Full audit manifest: excluded hard-code entries + label duplicates + final disease filter.
  hard_excluded <- meta[EXCLUDE_REASON != "",
                        .(file_name, PHENOTYPE_CODE, ANALYSIS_TYPE,
                          PLOT_LABEL, status = "excluded",
                          reason = EXCLUDE_REASON)]
  label_excluded <- merge(label_dropped,
                          meta[, .(PHENOTYPE_CODE, PLOT_LABEL)],
                          by = "PHENOTYPE_CODE", all.x = TRUE)[,
                            .(file_name, PHENOTYPE_CODE, ANALYSIS_TYPE,
                              PLOT_LABEL, status = "excluded", reason)]
  rawfile_excluded <- if (nrow(duplicate_file_codes)) {
    duplicate_file_codes[, .(file_name, PHENOTYPE_CODE, ANALYSIS_TYPE,
                             PLOT_LABEL = NA_character_, status = "excluded", reason)]
  } else data.table()

  final_manifest <- candidate[, .(
    file_name, PHENOTYPE_CODE, ANALYSIS_TYPE, PLOT_LABEL,
    status = fifelse(KEEP_FINAL, "retained", "excluded"),
    reason = fifelse(KEEP_FINAL, "", FINAL_EXCLUDE_REASON),
    MIN_P, N_GWS_PLOT_POINTS, N_PLOT_POINTS_PRE_FILTER
  )]
  if (nrow(hard_excluded)) {
    hard_excluded[, `:=`(MIN_P = NA_real_, N_GWS_PLOT_POINTS = NA_integer_, N_PLOT_POINTS_PRE_FILTER = NA_integer_)]
  }
  if (nrow(label_excluded)) {
    label_excluded[, `:=`(MIN_P = NA_real_, N_GWS_PLOT_POINTS = NA_integer_, N_PLOT_POINTS_PRE_FILTER = NA_integer_)]
  }
  if (nrow(rawfile_excluded)) {
    rawfile_excluded[, `:=`(MIN_P = NA_real_, N_GWS_PLOT_POINTS = NA_integer_, N_PLOT_POINTS_PRE_FILTER = NA_integer_)]
  }

  manifest <- rbindlist(list(final_manifest, hard_excluded, label_excluded, rawfile_excluded),
                        fill = TRUE, use.names = TRUE)
  setorder(manifest, status, ANALYSIS_TYPE, PLOT_LABEL, PHENOTYPE_CODE)
  fwrite(manifest, OUT_TRAIT_MANIFEST, sep = "\t", quote = FALSE, na = "")

  params <- list(
    raw_source = "PCA-corrected PLINK2 .glm files",
    p_gws = P_GWS,
    p_keep_all = P_KEEP_ALL,
    bin_size_bp = BIN_SIZE_BP,
    z_cap = Z_CAP,
    disease_keep_rule = if (KEEP_DISEASE_ONLY_IF_GWS) "at least one P<5e-8 hit" else "all disease traits",
    excluded_codes = DUPLICATE_OR_DERIVED_EXCLUDED_CODES,
    phenotype_count = nrow(pheno_info)
  )

  out <- list(
    df_plot = df_plot,
    pheno_info = pheno_info,
    group_colors = group_colors,
    groups = groups,
    chr_map = chr_map,
    parameters = params
  )

  saveRDS(out, CACHE_FILE)

  message("\n>>> New cache saved: ", CACHE_FILE)
  message(">>> Retained phenotypes: ", nrow(pheno_info))
  message(">>> Drawn points: ", nrow(df_plot))
  message(">>> GWS points in display layer: ", sum(df_plot$P < P_GWS, na.rm = TRUE))
  message(">>> Points capped at -log10(P)=", Z_CAP, ": ", sum(df_plot$logP > Z_CAP, na.rm = TRUE))

  out
}

# 7. LOAD OR REBUILD

if (REBUILD_PLOT_DATA || !file.exists(CACHE_FILE)) {
  cached_data <- build_plot_data()
} else {
  message(">>> Loading existing transparent Figure 4b cache: ", CACHE_FILE)
  cached_data <- readRDS(CACHE_FILE)
}

df_plot <- as.data.table(cached_data$df_plot)
pheno_info <- as.data.table(cached_data$pheno_info)
group_colors <- cached_data$group_colors
groups <- cached_data$groups
chr_map <- as.data.table(cached_data$chr_map)

# Compatibility guard.
if ("y_index" %in% names(df_plot) && !"y_idx" %in% names(df_plot)) setnames(df_plot, "y_index", "y_idx")
if ("y_index" %in% names(pheno_info) && !"y_idx" %in% names(pheno_info)) setnames(pheno_info, "y_index", "y_idx")

# 8. DRAW FIGURE 4b

message(">>> Drawing ", OUT_PDF, " ...")

pdf(OUT_PDF, width = PLOT_WIDTH, height = PLOT_HEIGHT, useDingbats = FALSE)
par(xpd = NA)

X_MAX <- sum(chr_map$L)
Y_RANGE <- range(pheno_info$y_idx, na.rm = TRUE)

s3d <- scatterplot3d(
  x = c(0, X_MAX),
  y = Y_RANGE,
  z = c(0, Z_CAP),
  type = "n",
  angle = PLOT_ANGLE,
  scale.y = SCALE_Y,
  box = FALSE,
  grid = FALSE,
  tick.marks = FALSE,
  label.tick.marks = FALSE,
  xlab = "",
  ylab = "",
  zlab = "",
  mar = c(6.0, 8.0, 1.0, 2.4)
)

# 8.1 Category floor bands: same basic geometry as v5, but slightly lighter.
for (g in groups) {
  y_vals <- pheno_info[group == g, y_idx]
  if (!length(y_vals)) next
  ymin <- min(y_vals) - 0.42
  ymax <- max(y_vals) + 0.42
  col_val <- group_colors[g]

  for (i in seq_len(nrow(chr_map))) {
    x_s <- chr_map$offset[i]
    x_e <- x_s + chr_map$L[i]
    p2d <- s3d$xyz.convert(
      c(x_s, x_e, x_e, x_s),
      c(ymin, ymin, ymax, ymax),
      c(0, 0, 0, 0)
    )
    polygon(
      p2d$x, p2d$y,
      col = alpha(col_val, ifelse(i %% 2L == 1L, 0.20, 0.085)),
      border = NA
    )
  }
}

# 8.2 Point layers.
draw_layer <- function(layer_name, cex_now, alpha_now) {
  d <- df_plot[layer == layer_name]
  if (!nrow(d)) return(invisible(NULL))
  cols <- group_colors[as.character(d$group)]
  s3d$points3d(
    x = d$POS_cum,
    y = d$y_idx,
    z = d$logP_draw,
    col = alpha(cols, alpha_now),
    pch = 16,
    cex = cex_now
  )
}

draw_layer("background", BG_CEX, BG_ALPHA)
draw_layer("suggestive", SUG_CEX, SUG_ALPHA)
draw_layer("GWS", GWS_CEX, GWS_ALPHA)

# 8.3 Chromosome labels: staggered to avoid collisions.
for (i in seq_len(nrow(chr_map))) {
  y_shift <- ifelse(i %% 2L == 1L, -2.2, -4.1)
  pos <- s3d$xyz.convert(chr_map$center[i], min(Y_RANGE) + y_shift, 0)
  text(pos$x, pos$y, labels = chr_map$CHR[i], cex = 0.68)
}

xlab_pos <- s3d$xyz.convert(X_MAX / 2, min(Y_RANGE) - 7.2, 0)
text(xlab_pos$x, xlab_pos$y, "Chromosome", font = 2, cex = 1.10)

# 8.4 Group labels: only category names, not every phenotype, to keep the panel clean.
group_sum <- pheno_info[, .(mid = mean(y_idx)), by = group]
group_sum[, ord := match(group, GROUP_ORDER)]
setorder(group_sum, ord)

y_labs_pos <- s3d$xyz.convert(
  rep(-X_MAX * 0.030, nrow(group_sum)),
  group_sum$mid,
  rep(0, nrow(group_sum))
)
text(
  y_labs_pos$x, y_labs_pos$y,
  labels = group_sum$group,
  pos = 2,
  cex = 0.82,
  font = 2
)

# 8.5 Z axis. Stronger points are capped, never deleted.
z_ticks <- seq(0, Z_CAP, by = 10)
for (z in z_ticks) {
  t_s <- s3d$xyz.convert(0, min(Y_RANGE), z)
  t_e <- s3d$xyz.convert(-X_MAX * 0.014, min(Y_RANGE), z)
  lines(c(t_s$x, t_e$x), c(t_s$y, t_e$y), lwd = 0.8)
  text(t_e$x, t_e$y, labels = z, pos = 2, cex = 0.76)
}
mtext(expression(-log[10](P)), side = 2, line = -1.45, at = 0.49, las = 3, cex = 1.08)

# 8.6 Legend. Title corrected: entries are groups, not individual phenotypes.
legend(
  "bottomright",
  legend = groups,
  fill = group_colors[groups],
  border = NA,
  bty = "n",
  cex = 0.72,
  title = "Phenotype groups",
  inset = c(0.012, 0.04)
)

dev.off()

message("\n============================================================")
message("Figure 4b v6 completed")
message("PDF: ", OUT_PDF)
message("Cache: ", CACHE_FILE)
message("Trait audit: ", OUT_TRAIT_MANIFEST)
message("Duplicate-label audit: ", OUT_DUP_DIAG)
message("Retained phenotypes: ", nrow(pheno_info))
message("============================================================")
