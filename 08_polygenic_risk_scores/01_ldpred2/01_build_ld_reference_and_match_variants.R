# Build LD reference and match variants

# 01_build_ld_reference_and_match_variants.R
# 目标: 使用一个示例 GWAS 文件来过滤 SNP，然后计算 LD 核心文件。

library(bigsnpr)
library(bigreadr)
library(dplyr)

# 配置
NCORES <- 24
options(bigstatsr.check.parallel.blas = FALSE)
options(bigstatsr.ncores.max = Inf)

# 输入文件
# 使用一个 GWSA 文件作为 SNP 列表的来源
gwas_file_example <- "urate_base_gwas.tsv" # 替换为任意一个 GWAS 文件
plink_prefix <- "ld_reference"             #  LD 参考面板前缀
map_rds <- "map_hm3_plus.rds"               # HapMap3+ SNP 过滤文件
out_rds <- "ld_core_data_gwas_filt.rds"     # 输出的 LD 核心文件
tmp_dir <- "tmp-data-gemini"; dir.create(tmp_dir, FALSE) # 临时文件目录

# 1. 读取 PLINK 文件
rdsfile <- paste0(plink_prefix, ".rds")
if (!file.exists(rdsfile)) snp_readBed(paste0(plink_prefix, ".bed"))
obj.bigSNP <- snp_attach(rdsfile)
G <- obj.bigSNP$genotypes
map <- obj.bigSNP$map

# 修正列名
names(map)[names(map) == "marker.ID"] <- "rsid"

info_snp <- map %>%
  transmute(
    chr = chromosome,
    pos = physical.pos,
    a0 = allele2,
    a1 = allele1,
    rsid = rsid
  ) %>%
  filter(!is.na(chr))
info_snp <- info_snp[order(info_snp$chr, info_snp$pos), ]

# 2. 从 GWAS 示例文件提取 SNP 列表 (rsid)
cat("Extracting rsids from example GWAS file:", gwas_file_example, "\n")

# *** 关键修正：移除 skip=1，让 fread2 自行处理开头的 # 号行 ***
# fread (即 fread2) 默认会忽略文件开头的 # 注释行，并正确识别列名
sumstats_gwas_list <- bigreadr::fread2(gwas_file_example,
                                       header = TRUE,
                                       sep = "\t",
                                       # 移除 skip=1，让它从第一行开始查找标题
                                       check.names = TRUE)

# ... 后续的诊断和提取 rsid 流程 (使用 grep 查找 'rsID|rsid') 保持不变 ...

# *** 关键修正开始：调试和使用实际列名 ***
cat("--- 诊断 GWAS Summary 文件列名 ---\n")
gwas_col_names <- names(sumstats_gwas_list)
print(gwas_col_names)
cat("----------------------------------\n")

# 尝试找到包含 'rsid' 关键词的列名，以防大小写不匹配
rsid_col_name <- gwas_col_names[grep("rsID|rsid", gwas_col_names)]

if (length(rsid_col_name) == 0) {
    stop("致命错误: 无法在 GWAS Summary 文件中找到 rsID 相关的列名。请检查文件格式。")
}
# 假定第一个匹配的列名即为 rsID
actual_rsid_name <- rsid_col_name[1]
cat("实际使用的 rsID 列名是: ", actual_rsid_name, "\n")

# 修复后的处理流程：使用 actual_rsid_name 变量来引用列名
gwas_rsids <- sumstats_gwas_list %>%
    # 使用 .data[[实际列名]] 来避免列名冲突或大小写问题
    filter(.data[[actual_rsid_name]] != ".", .data[[actual_rsid_name]] != "") %>%
    pull(.data[[actual_rsid_name]]) %>%
    unique()

cat("GWAS 文件中唯一 rsid 数量:", length(gwas_rsids), "\n")

# 3. 联合过滤 (HapMap3+ + GWAS rsID)
cat("Applying HapMap3+ and GWAS rsID filtering...\n")
info_hm3_plus <- readRDS(map_rds)

# 3.1. HapMap3+ 过滤
info_snp_filt <- info_snp %>%
  inner_join(info_hm3_plus %>% select(rsid, chr_hm3 = chr, pos_hg38, a0_hm3 = a0, a1_hm3 = a1),
             by = "rsid") %>%
  filter(chr == chr_hm3, abs(pos - pos_hg38) <= 1)

# 3.2. GWAS rsID 过滤
info_snp_filt <- info_snp_filt %>%
    semi_join(data.frame(rsid = gwas_rsids), by = "rsid")

# 3.3. 再次获取 bigsnpr 内部的 SNP 索引 (_NUM_ID_)
df_beta_core <- info_snp_filt %>%
    mutate(`_NUM_ID_` = match(rsid, info_snp$rsid)) %>%
    select(chr, pos, a0, a1, rsid, `_NUM_ID_`)

cat("过滤后用于 LD 矩阵计算的 SNP 数量:", nrow(df_beta_core), "\n")

# 4. MAF > 1% 过滤 (基于 LD 参考面板)
cat("Applying MAF filtering...\n")
maf <- snp_MAF(G, ind.col = df_beta_core$`_NUM_ID_`, ncores = NCORES)
df_beta_core <- df_beta_core[maf > 0.01, ]
df_beta_core <- df_beta_core[order(df_beta_core$chr, df_beta_core$pos), ]

cat("最终用于 LD 矩阵计算的 SNP 数量:", nrow(df_beta_core), "\n")
if (nrow(df_beta_core) == 0) stop("最终 SNP 数量为 0，无法计算 LD 矩阵。")

# 5. LD 矩阵计算 (最耗时部分)
cat("Computing LD matrix (SFBM)...\n")
tmp <- tempfile(tmpdir = tmp_dir)
POS2 <- df_beta_core$pos / 1e6
corr <- NULL
LD_BLOCK_SIZE <- 1 # 使用 1 Mb 来减少内存压力，防止 segfault

for (chr in sort(unique(df_beta_core$chr))) {
  cat("  -> Chr", chr, "\n")
  ind.chr <- which(df_beta_core$chr == chr)
  ind.col <- df_beta_core$`_NUM_ID_`[ind.chr]
  if (length(ind.col) == 0) next

  # 这一步是内存消耗大户，如果继续报错，则需要减少线程数或申请更多内存
  corr0 <- snp_cor(G, ind.col = ind.col,
                   size = LD_BLOCK_SIZE, infos.pos = POS2[ind.chr],
                   ncores = NCORES)

  # 转化为 SFBM 并写入磁盘
  if (is.null(corr)) {
    corr <- as_SFBM(corr0, tmp, compact = TRUE)
  } else {
    corr$add_columns(corr0, nrow(corr))
  }
}

# 6. 保存 LD 核心文件
saveRDS(list(
  df_beta_core = df_beta_core,
  corr = corr
), file = out_rds)

cat("\nLD 核心文件已保存：", out_rds, "\n")
cat("包含：", nrow(df_beta_core), "个可复用 SNP。\n")
