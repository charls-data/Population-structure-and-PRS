# Export singleton burden summary

# CHARLS Figure 1b | Public, aggregate-only Source Data
# Reproduces the filtering used in fig01b_plot_singleton_burden_by_province.R:
#   Total singleton count = SNP + INDEL, join on IID, map birthplace,
#   province N >= 50, then remove within-province outliers using 1.5 x IQR.
# No per-sample counts, sample IDs, or individual-level rows are exported.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1L) args[1] else "."
OUT_DIR  <- if (length(args) >= 2L) args[2] else "Fig1b_SourceData_PUBLIC"
MIN_N <- 50L

province_map <- c(
  "黑龙江"="Heilongjiang", "吉林"="Jilin", "辽宁"="Liaoning",
  "北京"="Beijing", "天津"="Tianjin", "河北"="Hebell", "山西"="Shanxi",
  "内蒙古"="Inner_Mongolia", "陕西"="Shaanxi", "甘肃"="Gansu",
  "青海"="Qinghai", "宁夏"="Ningxia", "新疆"="Xinjiang",
  "山东"="Shandong", "江苏"="Jiangsu", "安徽"="Anhui",
  "上海"="Shanghai", "浙江"="Zhejiang", "福建"="Fujian",
  "河南"="Henan", "湖北"="Hubei", "湖南"="Hunan", "江西"="Jiangxi",
  "四川"="Sichuan", "重庆"="Chongqing", "云南"="Yunnan",
  "贵州"="Guizhou", "西藏"="Tibet", "广东"="Guangdong",
  "广西"="Guangxi", "海南"="Hainan", "中国大陆以外"="Overseas"
)

region_order <- c(
  "Heilongjiang", "Jilin", "Liaoning",
  "Beijing", "Tianjin", "Hebell", "Shanxi", "Inner_Mongolia",
  "Shaanxi", "Gansu", "Qinghai", "Ningxia", "Xinjiang",
  "Shandong", "Jiangsu", "Anhui", "Shanghai", "Zhejiang", "Fujian",
  "Henan", "Hubei", "Hunan", "Jiangxi",
  "Sichuan", "Chongqing", "Yunnan", "Guizhou", "Tibet",
  "Guangdong", "Guangxi", "Hainan", "Overseas"
)

read_text_table <- function(file, need) {
  if (!file.exists(file)) stop("Input not found: ", file)
  d <- readr::read_tsv(file,
                       col_types = readr::cols(.default = readr::col_character()),
                       progress = FALSE)
  names(d) <- sub("^\ufeff", "", names(d))
  missing <- setdiff(need, names(d))
  if (length(missing)) stop("Missing columns in ", file, ": ", paste(missing, collapse=", "))
  d
}

snp_file   <- file.path(DATA_DIR, "singleton_snps.scount")
indel_file <- file.path(DATA_DIR, "singleton_indels.scount")
pheno_file <- file.path(DATA_DIR, "cohort_metadata.csv")

snp <- read_text_table(snp_file, c("IID", "DIPLOID_SINGLETON_CT")) %>%
  transmute(IID = as.character(IID), CT = suppressWarnings(as.numeric(DIPLOID_SINGLETON_CT)))
indel <- read_text_table(indel_file, c("IID", "DIPLOID_SINGLETON_CT")) %>%
  transmute(IID = as.character(IID), CT = suppressWarnings(as.numeric(DIPLOID_SINGLETON_CT)))
# cohort_metadata.csv is a comma-separated CSV (not a TSV).
# Read the same CSV input as the plotting script.
# Reading all fields as character also preserves the original sample identifiers.
if (!file.exists(pheno_file)) stop("Input not found: ", pheno_file)
pheno_raw <- readr::read_csv(
  pheno_file,
  col_types = readr::cols(.default = readr::col_character()),
  progress = FALSE,
  show_col_types = FALSE
)
names(pheno_raw) <- trimws(sub("^\ufeff", "", names(pheno_raw)))
required_pheno_cols <- c("样品名称", "birthprov")
missing_pheno_cols <- setdiff(required_pheno_cols, names(pheno_raw))
if (length(missing_pheno_cols)) {
  stop("Missing columns in ", pheno_file, ": ",
       paste(missing_pheno_cols, collapse = ", "),
       "; detected columns: ", paste(names(pheno_raw), collapse = ", "))
}
pheno <- pheno_raw %>%
  transmute(
    IID = as.character(.data[["样品名称"]]),
    Province_ZH = trimws(as.character(.data[["birthprov"]]))
  )

for (nm in c("SNP", "INDEL", "phenotype")) {
  d <- switch(nm, SNP=snp, INDEL=indel, phenotype=pheno)
  if (anyNA(d$IID) || any(!nzchar(d$IID))) stop(nm, " has missing IID")
  if (anyDuplicated(d$IID)) stop(nm, " has duplicated IID; please check input")
}

# Faithful to the plotting code: a sample present in only one scount file
# still contributes the available count. An NA count leads to NA on summation.
counts <- bind_rows(snp, indel) %>%
  group_by(IID) %>%
  summarise(DIPLOID_SINGLETON_CT = sum(CT), .groups = "drop")

joined <- counts %>%
  inner_join(pheno, by = "IID") %>%
  mutate(Province = unname(province_map[Province_ZH])) %>%
  filter(!is.na(Province_ZH), !is.na(DIPLOID_SINGLETON_CT),
         is.finite(DIPLOID_SINGLETON_CT), !is.na(Province))

if (!nrow(joined)) stop("No valid samples after join and province mapping")

n_before <- joined %>% count(Province, name = "N_before_IQR")
eligible <- joined %>% group_by(Province) %>%
  mutate(sample_n = n()) %>% filter(sample_n >= MIN_N) %>%
  ungroup()

# Exact sample filtering used in the original plotting script:
# 1.5*IQR fences estimated separately within each province.
trimmed <- eligible %>% group_by(Province) %>%
  mutate(q1_filter = as.numeric(stats::quantile(DIPLOID_SINGLETON_CT, 0.25)),
         q3_filter = as.numeric(stats::quantile(DIPLOID_SINGLETON_CT, 0.75)),
         lower_filter = q1_filter - 1.5 * (q3_filter-q1_filter),
         upper_filter = q3_filter + 1.5 * (q3_filter-q1_filter)) %>%
  filter(DIPLOID_SINGLETON_CT >= lower_filter &
         DIPLOID_SINGLETON_CT <= upper_filter) %>%
  ungroup()

# Public disclosure threshold is also applied AFTER IQR removal.
# If a group falls below N=50 at this stage, suppress it from public exports.
count_after <- trimmed %>% count(Province, name = "N_after_IQR")
small_after <- count_after %>% filter(N_after_IQR < MIN_N)
if (nrow(small_after)) {
  warning(nrow(small_after), " plotted province group(s) have N<", MIN_N,
          " after IQR filtering and will be withheld from PUBLIC output. ",
          "This would leave the published summary incomplete; check privacy policy.")
}
trimmed_pub <- trimmed %>%
  filter(Province %in% count_after$Province[count_after$N_after_IQR >= MIN_N]) %>%
  mutate(Province = factor(Province, levels = intersect(region_order, unique(Province)))) %>%
  mutate(Province = droplevels(Province))
if (!nrow(trimmed_pub)) stop("No groups meet the PUBLIC threshold after trimming")

whisker_low <- function(x) {
  q <- as.numeric(stats::quantile(x, c(0.25,0.75), type=7))
  z <- x[x >= q[1] - 1.5*(q[2]-q[1]) & x <= q[2] + 1.5*(q[2]-q[1])]
  min(z)
}
whisker_high <- function(x) {
  q <- as.numeric(stats::quantile(x, c(0.25,0.75), type=7))
  z <- x[x >= q[1] - 1.5*(q[2]-q[1]) & x <= q[2] + 1.5*(q[2]-q[1])]
  max(z)
}

summ <- trimmed_pub %>%
  group_by(Province) %>%
  summarise(
    N_after_IQR = n(),
    Mean_singletons = mean(DIPLOID_SINGLETON_CT),
    SD_singletons = sd(DIPLOID_SINGLETON_CT),
    Median_singletons = median(DIPLOID_SINGLETON_CT),
    Q1_singletons = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.25, type=7)),
    Q3_singletons = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.75, type=7)),
    Boxplot_whisker_low = whisker_low(DIPLOID_SINGLETON_CT),
    Boxplot_whisker_high = whisker_high(DIPLOID_SINGLETON_CT),
    Min_observed = min(DIPLOID_SINGLETON_CT),
    Max_observed = max(DIPLOID_SINGLETON_CT),
    .groups = "drop"
  ) %>%
  mutate(Province = as.character(Province)) %>%
  left_join(n_before, by = "Province") %>%
  mutate(N_removed_by_IQR = N_before_IQR - N_after_IQR,
         Province_EN = ifelse(Province == "Hebell", "Hebei", Province),
         Plot_order = match(Province, region_order)) %>%
  select(Plot_order, Province_Plot = Province, Province_EN,
         N_before_IQR, N_after_IQR, N_removed_by_IQR,
         Mean_singletons, SD_singletons, Median_singletons,
         Q1_singletons, Q3_singletons,
         Boxplot_whisker_low, Boxplot_whisker_high,
         Min_observed, Max_observed) %>%
  arrange(Plot_order)

# The violin-density grid is aggregated/smoothed, not per-individual points.
# ggplot_build() recovers the same default violin statistic as geom_violin()
# used by the original plotting script (trim=TRUE, scale='area').
p <- ggplot(trimmed_pub, aes(x=Province, y=DIPLOID_SINGLETON_CT)) +
  geom_violin(trim=TRUE, scale="area")
v <- ggplot_build(p)$data[[1L]]
required_density_cols <- c("x", "y", "density", "scaled", "violinwidth")
if (!all(required_density_cols %in% names(v))) {
  stop("ggplot2 violin output columns changed; please check package version")
}
plot_provinces <- levels(trimmed_pub$Province)
if (any(abs(v$x - round(v$x)) > 1e-6) ||
    any(round(v$x) < 1 | round(v$x) > length(plot_provinces))) {
  stop("Cannot safely map violin x coordinates back to province names")
}
violin <- data.frame(
  Province_Plot = plot_provinces[round(v$x)],
  Singleton_count_grid = v$y,
  Kernel_density = v$density,
  Scaled_density = v$scaled,
  Violinwidth = v$violinwidth
)
violin$Province_EN <- ifelse(violin$Province_Plot == "Hebell", "Hebei", violin$Province_Plot)
violin <- violin[, c("Province_Plot","Province_EN","Singleton_count_grid",
                     "Kernel_density","Scaled_density","Violinwidth")]

# No individual sample identifiers or sample-level singleton counts in outputs.
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
write.table(summ, file.path(OUT_DIR, "Fig1b_Province_Summary.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE, na="NA", fileEncoding="UTF-8")
write.table(violin, file.path(OUT_DIR, "Fig1b_Violin_Density.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE, na="NA", fileEncoding="UTF-8")

audit <- data.frame(
  Item = c("snp_scount_rows", "indel_scount_rows", "pheno_rows",
           "unique_combined_IIDs", "matched_and_mapped_samples",
           "sample_count_before_IQR_in_N50_provinces",
           "sample_count_after_IQR_in_N50_provinces",
           "public_samples_after_IQR", "public_provinces",
           "provinces_excluded_below_N50_after_IQR",
           "public_minimum_group_N", "singleton_count_definition"),
  Value = as.character(c(nrow(snp),nrow(indel),nrow(pheno),nrow(counts),nrow(joined),
                         nrow(eligible),nrow(trimmed),nrow(trimmed_pub),nrow(summ),
                         nrow(small_after),MIN_N,"SNP + INDEL; DIPLOID_SINGLETON_CT")),
  stringsAsFactors=FALSE
)
write.table(audit, file.path(OUT_DIR, "Fig1b_Audit.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE, na="NA", fileEncoding="UTF-8")

readme <- c(
  "CHARLS Figure 1b | Source Data (public aggregate version)",
  "Input: singleton_snps.scount, singleton_indels.scount, cohort_metadata.csv",
  "Plotting script matched: fig01b_plot_singleton_burden_by_province.R",
  "Panel: Distribution of Total Genomic Singletons (SNP + INDEL).",
  "Eligibility: N >= 50 per province BEFORE filtering, as in plotting script.",
  "Outliers: within each province, remove observations outside [Q1-1.5*IQR, Q3+1.5*IQR].",
  "Public release: additionally suppress any province with N < 50 AFTER filtering.",
  "Summary: N, mean, SD, median, quartiles, and observed/boxplot whisker ranges for retained samples.",
  "Density: ggplot2 geom_violin() estimated density grid, not individual sample records.",
  "NO sample identifiers, individual singleton counts, or jitter coordinates exported.",
  "Province_Plot retains typo 'Hebell' from original plot code; Province_EN corrects it to 'Hebei'.",
  "Note: Without individual-level data, per-individual jitter points are not exactly reproducible.",
  "Before releasing, verify that this script uses exactly the genotype/phenotype files from the final plot.",
  "All human genetic data summaries remain subject to cohort privacy/data-release approval."
)
writeLines(readme, file.path(OUT_DIR, "README_Fig1b.txt"), useBytes=TRUE)

cat("\nFigure 1b public aggregated Source Data exported:\n")
cat("  ", file.path(OUT_DIR,"Fig1b_Province_Summary.tsv"), "  [",nrow(summ)," provinces]\n",sep="")
cat("  ", file.path(OUT_DIR,"Fig1b_Violin_Density.tsv"), "  [",nrow(violin)," grid points]\n",sep="")
cat("  ", file.path(OUT_DIR,"Fig1b_Audit.tsv"), "\n",sep="")
cat("  ", file.path(OUT_DIR,"README_Fig1b.txt"), "\n",sep="")
cat("  Note: NO individual-level output was written.\n")
