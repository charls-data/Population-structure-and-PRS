# Extract GWAS catalog trait associations

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop(
      "缺少R包 data.table，请先运行：\n",
      "install.packages('data.table', repos='https://cloud.r-project.org')"
    )
  }
  library(data.table)
})

# 参数
# 用法1：
# Rscript 01_extract_gwas_catalog_trait_associations.R
# 用法2：
# Rscript 01_extract_gwas_catalog_trait_associations.R \
#   gwas-catalog-download-associations-alt-full.tsv
# 用法3：
# Rscript 01_extract_gwas_catalog_trait_associations.R \
#   gwas_catalog_v1.0.2-associations_e116_r2026-07-10_full.zip \
#   step1_catalog_traits

args <- commandArgs(trailingOnly = TRUE)

default_tsv <- "gwas-catalog-download-associations-alt-full.tsv"
default_zip <- "gwas_catalog_v1.0.2-associations_e116_r2026-07-10_full.zip"

if (length(args) >= 1) {
  input_file <- args[1]
} else if (file.exists(default_tsv)) {
  input_file <- default_tsv
} else if (file.exists(default_zip)) {
  input_file <- default_zip
} else {
  stop(
    "没有找到GWAS Catalog文件。\n",
    "请把以下任意一个文件放在当前目录：\n",
    default_tsv, "\n",
    default_zip
  )
}

outdir <- if (length(args) >= 2) args[2] else "step1_catalog_traits"

if (!file.exists(input_file)) {
  stop("输入文件不存在：", input_file)
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 通用函数

clean_text <- function(x) {
  x <- as.character(x)
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("[ ]+", " ", x)
  x <- trimws(x)
  x[x == "" | x == "NA"] <- NA_character_
  x
}

normalize_trait_key <- function(x) {
  x <- tolower(clean_text(x))
  x <- gsub("[^a-z0-9]+", " ", x)
  x <- gsub("[ ]+", " ", x)
  trimws(x)
}

split_catalog_field <- function(x) {
  if (length(x) == 0 || is.na(x) || !nzchar(x)) {
    return(character(0))
  }

  y <- unlist(
    strsplit(x, "\\s*,\\s*", perl = TRUE),
    use.names = FALSE
  )

  y <- clean_text(y)
  y <- y[!is.na(y) & nzchar(y)]

  unique(y)
}

min_no_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_integer_)
  }
  min(x, na.rm = TRUE)
}

max_no_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_integer_)
  }
  max(x, na.rm = TRUE)
}

collapse_unique <- function(x, max_n = Inf) {
  x <- sort(unique(clean_text(x)))
  x <- x[!is.na(x) & nzchar(x)]

  if (length(x) == 0) {
    return(NA_character_)
  }

  if (is.finite(max_n) && length(x) > max_n) {
    x <- c(
      x[seq_len(max_n)],
      paste0("... [", length(x) - max_n, " more]")
    )
  }

  paste(x, collapse = " | ")
}

# 支持读取TSV或者ZIP

is_zip <- grepl("\\.zip$", input_file, ignore.case = TRUE)

if (is_zip) {
  zip_info <- unzip(input_file, list = TRUE)

  candidates <- zip_info$Name[
    grepl("\\.tsv$", zip_info$Name, ignore.case = TRUE)
  ]

  if (length(candidates) == 0) {
    stop("ZIP文件中没有找到TSV文件：", input_file)
  }

  preferred <- candidates[
    grepl(
      "associations.*full|associations-alt-full",
      candidates,
      ignore.case = TRUE
    )
  ]

  zip_member <- if (length(preferred) > 0) {
    preferred[1]
  } else {
    candidates[1]
  }

  message("从ZIP中读取：", zip_member)

  zip_path <- normalizePath(input_file, mustWork = TRUE)

  read_catalog <- function(nrows = NULL, select = NULL) {
    cmd <- paste(
      "unzip -p",
      shQuote(zip_path),
      shQuote(zip_member)
    )

    fread_args <- list(
      cmd = cmd,
      sep = "\t",
      quote = "",
      na.strings = c("", "NA"),
      check.names = FALSE,
      colClasses = "character",
      showProgress = is.null(nrows)
    )

    if (!is.null(nrows)) {
      fread_args$nrows <- nrows
    }

    if (!is.null(select)) {
      fread_args$select <- select
    }

    do.call(fread, fread_args)
  }

  catalog_source <- paste0(
    basename(input_file),
    "::",
    zip_member
  )

} else {

  read_catalog <- function(nrows = NULL, select = NULL) {
    fread_args <- list(
      file = input_file,
      sep = "\t",
      quote = "",
      na.strings = c("", "NA"),
      check.names = FALSE,
      colClasses = "character",
      showProgress = is.null(nrows)
    )

    if (!is.null(nrows)) {
      fread_args$nrows <- nrows
    }

    if (!is.null(select)) {
      fread_args$select <- select
    }

    do.call(fread, fread_args)
  }

  catalog_source <- basename(input_file)
}

# 检查表头

catalog_header <- names(read_catalog(nrows = 0))

required_columns <- c(
  "DATE ADDED TO CATALOG",
  "PUBMEDID",
  "DATE",
  "DISEASE/TRAIT",
  "MAPPED_TRAIT",
  "MAPPED_TRAIT_URI",
  "STUDY ACCESSION"
)

missing_columns <- setdiff(required_columns, catalog_header)

if (length(missing_columns) > 0) {
  stop(
    "GWAS Catalog文件缺少以下列：\n",
    paste(missing_columns, collapse = "\n")
  )
}

message("正在读取GWAS Catalog表型相关字段……")

catalog <- read_catalog(select = required_columns)

setnames(
  catalog,
  old = required_columns,
  new = c(
    "date_added",
    "pubmed_id",
    "publication_date",
    "reported_trait",
    "mapped_trait_raw",
    "mapped_trait_uri_raw",
    "study_accession"
  )
)

for (column_name in names(catalog)) {
  set(
    catalog,
    j = column_name,
    value = clean_text(catalog[[column_name]])
  )
}

catalog[, publication_year :=
          suppressWarnings(
            as.integer(substr(publication_date, 1, 4))
          )]

message(
  "共读取 ",
  format(nrow(catalog), big.mark = ","),
  " 条关联记录。"
)

# 1. 原始DISEASE/TRAIT表型汇总

reported_summary <- catalog[
  !is.na(reported_trait),
  .(
    n_associations = .N,
    n_studies = uniqueN(study_accession, na.rm = TRUE),
    n_publications = uniqueN(pubmed_id, na.rm = TRUE),
    first_publication_year = min_no_na(publication_year),
    last_publication_year = max_no_na(publication_year)
  ),
  by = reported_trait
]

reported_summary[
  ,
  trait_key := normalize_trait_key(reported_trait)
]

# 2. 拆分MAPPED_TRAIT及MAPPED_TRAIT_URI
# GWAS Catalog中，一个reported trait可能对应多个mapped traits。
# MAPPED_TRAIT和MAPPED_TRAIT_URI通常按逗号对应排列。

raw_mapping_counts <- catalog[
  !is.na(reported_trait),
  .(n_associations = .N),
  by = .(
    reported_trait,
    mapped_trait_raw,
    mapped_trait_uri_raw
  )
]

mapping_long <- raw_mapping_counts[
  ,
  {
    mapped_names <- split_catalog_field(mapped_trait_raw[1])
    mapped_uris <- split_catalog_field(mapped_trait_uri_raw[1])

    n_elements <- max(
      length(mapped_names),
      length(mapped_uris)
    )

    if (n_elements == 0L) {
      list(
        mapped_trait = NA_character_,
        mapped_trait_uri = NA_character_,
        n_associations = n_associations[1]
      )
    } else {
      length(mapped_names) <- n_elements
      length(mapped_uris) <- n_elements

      list(
        mapped_trait = mapped_names,
        mapped_trait_uri = mapped_uris,
        n_associations = rep(
          n_associations[1],
          n_elements
        )
      )
    }
  },
  by = .(
    reported_trait,
    mapped_trait_raw,
    mapped_trait_uri_raw
  )
]

mapping_pairs <- mapping_long[
  !is.na(reported_trait) & !is.na(mapped_trait),
  .(
    n_associations = sum(
      n_associations,
      na.rm = TRUE
    )
  ),
  by = .(
    reported_trait,
    mapped_trait,
    mapped_trait_uri
  )
]

mapping_pairs[
  ,
  reported_trait_key :=
    normalize_trait_key(reported_trait)
]

mapping_pairs[
  ,
  mapped_trait_key :=
    normalize_trait_key(mapped_trait)
]

setcolorder(
  mapping_pairs,
  c(
    "reported_trait",
    "reported_trait_key",
    "mapped_trait",
    "mapped_trait_key",
    "mapped_trait_uri",
    "n_associations"
  )
)

mapped_summary <- mapping_pairs[
  ,
  .(
    n_associations = sum(
      n_associations,
      na.rm = TRUE
    ),
    n_reported_traits = uniqueN(reported_trait),
    example_reported_traits = collapse_unique(
      reported_trait,
      max_n = 20
    )
  ),
  by = .(
    mapped_trait,
    mapped_trait_uri
  )
]

mapped_summary[
  ,
  trait_key := normalize_trait_key(mapped_trait)
]

setcolorder(
  mapped_summary,
  c(
    "mapped_trait",
    "trait_key",
    "mapped_trait_uri",
    "n_associations",
    "n_reported_traits",
    "example_reported_traits"
  )
)

# 为reported trait补充其mapped traits
mapped_by_reported <- mapping_pairs[
  ,
  .(
    n_mapped_traits = uniqueN(mapped_trait),
    mapped_traits = collapse_unique(mapped_trait),
    mapped_trait_uris = collapse_unique(mapped_trait_uri)
  ),
  by = reported_trait
]

reported_summary <- merge(
  reported_summary,
  mapped_by_reported,
  by = "reported_trait",
  all.x = TRUE,
  sort = FALSE
)

reported_summary[
  is.na(n_mapped_traits),
  n_mapped_traits := 0L
]

setcolorder(
  reported_summary,
  c(
    "reported_trait",
    "trait_key",
    "n_associations",
    "n_studies",
    "n_publications",
    "first_publication_year",
    "last_publication_year",
    "n_mapped_traits",
    "mapped_traits",
    "mapped_trait_uris"
  )
)

setorder(
  reported_summary,
  -n_associations,
  reported_trait
)

setorder(
  mapped_summary,
  -n_associations,
  mapped_trait
)

setorder(
  mapping_pairs,
  reported_trait,
  mapped_trait
)

# 3. 自动识别当前目录中的GWAS文件

vcf_files <- sort(
  list.files(
    path = ".",
    pattern = "\\.anno\\.vcf$",
    full.names = FALSE
  )
)

parse_gwas_filename <- function(filename) {

  if (grepl(
    "^gwas_cont_filt_withpca\\.",
    filename
  )) {

    phenotype_code <- sub(
      "^gwas_cont_filt_withpca\\.(.*?)\\.glm\\.anno\\.vcf$",
      "\\1",
      filename
    )

    analysis_type <- "continuous"

  } else if (grepl(
    "^gwas_disease_bi_withpca\\.",
    filename
  )) {

    phenotype_code <- sub(
      "^gwas_disease_bi_withpca\\.(.*?)\\.glm\\.logistic\\.anno\\.vcf$",
      "\\1",
      filename
    )

    analysis_type <- "disease_binary"

  } else if (grepl(
    "^gwas_pheno_bi_withpca\\.",
    filename
  )) {

    phenotype_code <- sub(
      "^gwas_pheno_bi_withpca\\.(.*?)\\.glm\\.logistic\\.anno\\.vcf$",
      "\\1",
      filename
    )

    analysis_type <- "phenotype_binary"

  } else {

    phenotype_code <- sub(
      "\\.anno\\.vcf$",
      "",
      filename
    )

    analysis_type <- "unknown"
  }

  data.table(
    file_name = filename,
    phenotype_code = phenotype_code,
    analysis_type = analysis_type
  )
}

if (length(vcf_files) > 0) {

  phenotype_template <- rbindlist(
    lapply(
      vcf_files,
      parse_gwas_filename
    ),
    use.names = TRUE,
    fill = TRUE
  )

} else {

  warning(
    "当前目录下没有找到*.anno.vcf文件，",
    "仍会生成疾病编码模板。"
  )

  phenotype_template <- data.table(
    file_name = character(),
    phenotype_code = character(),
    analysis_type = character()
  )
}

# Cdisease疾病代码表

disease_dictionary <- data.table(
  phenotype_code = c(
    "Cdisease_1",
    "Cdisease_2",
    "Cdisease_3",
    "Cdisease_4",
    "Cdisease_5",
    "Cdisease_6",
    "Cdisease_7",
    "Cdisease_8",
    "Cdisease_9",
    "Cdisease_10",
    "Cdisease_11",
    "Cdisease_12_2123",
    "Cdisease_13",
    "Cdisease_14",
    "Cdisease_15",
    "Cdisease_16"
  ),
  display_name = c(
    "Hypertension",
    "Dyslipidemia",
    "Diabetes",
    "Cancer",
    "Lung diseases",
    "Liver diseases",
    "Heart diseases",
    "Stroke",
    "Kidney diseases",
    "Digestive disease",
    "Emotional problems",
    "Memory-related disease",
    "Atrophy",
    "Parkinson disease",
    "Arthritis/rheumatism",
    "Asthma"
  )
)

if (nrow(phenotype_template) > 0) {

  phenotype_template <- merge(
    phenotype_template,
    disease_dictionary,
    by = "phenotype_code",
    all.x = TRUE,
    sort = FALSE
  )

  phenotype_template[
    is.na(display_name),
    display_name := phenotype_code
  ]

} else {

  phenotype_template <- copy(disease_dictionary)

  phenotype_template[
    ,
    `:=`(
      file_name = paste0(
        "gwas_disease_bi_withpca.",
        phenotype_code,
        ".glm.logistic.anno.vcf"
      ),
      analysis_type = "disease_binary"
    )
  ]
}

# 这些列留待下一步建立人工审核后的映射关系
phenotype_template[
  ,
  `:=`(
    strict_reported_trait_terms = NA_character_,
    strict_mapped_trait_terms = NA_character_,
    related_trait_terms = NA_character_,
    exclude_terms = NA_character_,
    mapping_notes = NA_character_,
    review_status = "Pending"
  )
]

setcolorder(
  phenotype_template,
  c(
    "file_name",
    "phenotype_code",
    "display_name",
    "analysis_type",
    "strict_reported_trait_terms",
    "strict_mapped_trait_terms",
    "related_trait_terms",
    "exclude_terms",
    "mapping_notes",
    "review_status"
  )
)

setorder(
  phenotype_template,
  analysis_type,
  phenotype_code
)

setorder(
  disease_dictionary,
  phenotype_code
)

# 4. 总体信息

catalog_overview <- data.table(
  item = c(
    "Catalog source",
    "Total association rows",
    "Unique reported traits",
    "Unique mapped traits",
    "Unique study accessions",
    "Unique PubMed IDs",
    "Earliest publication year",
    "Latest publication year",
    "Number of anno.vcf files detected"
  ),
  value = c(
    catalog_source,
    as.character(nrow(catalog)),
    as.character(nrow(reported_summary)),
    as.character(
      uniqueN(
        mapped_summary$mapped_trait,
        na.rm = TRUE
      )
    ),
    as.character(
      catalog[
        !is.na(study_accession),
        uniqueN(study_accession)
      ]
    ),
    as.character(
      catalog[
        !is.na(pubmed_id),
        uniqueN(pubmed_id)
      ]
    ),
    as.character(
      min_no_na(catalog$publication_year)
    ),
    as.character(
      max_no_na(catalog$publication_year)
    ),
    as.character(length(vcf_files))
  )
)

# 5. 输出TSV

output_files <- c(
  overview = file.path(
    outdir,
    "00_catalog_overview.tsv"
  ),
  reported = file.path(
    outdir,
    "01_catalog_reported_traits.tsv"
  ),
  mapped = file.path(
    outdir,
    "02_catalog_mapped_traits.tsv"
  ),
  pairs = file.path(
    outdir,
    "03_reported_to_mapped_trait_pairs.tsv"
  ),
  template = file.path(
    outdir,
    "04_user_phenotype_mapping_template.tsv"
  ),
  disease_dictionary = file.path(
    outdir,
    "05_Cdisease_dictionary.tsv"
  )
)

fwrite(
  catalog_overview,
  output_files["overview"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  reported_summary,
  output_files["reported"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  mapped_summary,
  output_files["mapped"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  mapping_pairs,
  output_files["pairs"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  phenotype_template,
  output_files["template"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

fwrite(
  disease_dictionary,
  output_files["disease_dictionary"],
  sep = "\t",
  quote = FALSE,
  na = ""
)

# 6. 如果安装了openxlsx，同时输出Excel工作簿

excel_file <- file.path(
  outdir,
  "step1_catalog_trait_dictionary.xlsx"
)

if (requireNamespace("openxlsx", quietly = TRUE)) {

  message("检测到openxlsx，正在生成Excel文件……")

  openxlsx::write.xlsx(
    x = list(
      Catalog_overview = catalog_overview,
      Reported_traits = reported_summary,
      Mapped_traits = mapped_summary,
      Reported_mapped_pairs = mapping_pairs,
      User_trait_template = phenotype_template,
      Cdisease_dictionary = disease_dictionary
    ),
    file = excel_file,
    overwrite = TRUE
  )

} else {

  message(
    "没有安装openxlsx，因此未生成Excel文件。\n",
    "这不影响TSV结果。\n",
    "如需Excel，可运行：\n",
    "install.packages('openxlsx', ",
    "repos='https://cloud.r-project.org')"
  )
}

# 完成

message("\nStep 1完成。")

message(
  "\nGWAS Catalog关联记录数：",
  format(nrow(catalog), big.mark = ",")
)

message(
  "\n原始reported traits数量：",
  format(nrow(reported_summary), big.mark = ",")
)

message(
  "\n标准化mapped traits数量：",
  format(
    uniqueN(
      mapped_summary$mapped_trait,
      na.rm = TRUE
    ),
    big.mark = ","
  )
)

message("\n输出目录：", normalizePath(outdir))

message("\n主要输出文件：")
for (x in output_files) {
  message("  ", x)
}

if (file.exists(excel_file)) {
  message("  ", excel_file)
}
