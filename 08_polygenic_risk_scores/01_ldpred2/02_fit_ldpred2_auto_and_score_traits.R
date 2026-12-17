# Fit LDpred2 auto and score traits

# 用法：Rscript 02_fit_ldpred2_auto_and_score_traits.R <trait_name> <gwas_file>

library(bigsnpr)
library(dplyr)
library(data.table)
library(bigreadr)
library(rlang) # 确保加载以支持 .data[[...]] 和 if_else

# 命令行参数获取
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 02_fit_ldpred2_auto_and_score_traits.R <trait_name> <gwas_file>", call. = FALSE)
}
trait <- args[1]
gwas_file <- args[2]

NCORES <- 24
options(bigstatsr.check.parallel.blas = FALSE)
options(bigstatsr.ncores.max = Inf)

cat("=== 开始", trait, "===\n")
cat("GWAS 文件:", gwas_file, "\n")

# 核心文件路径
ld_core_file <- "ld_core_data_gwas_filt.rds"
plink_prefix <- "ld_reference"
out_prs_file <- paste0("PRS_", trait, "_LDpred2_Auto.txt")

# 1. 加载 LD 核心文件、基因型，并计算/缓存 LD Score
cat("Loading LD core data and reference panel...\n")
if (!file.exists(ld_core_file)) {
    stop(paste("LD 核心文件未找到:", ld_core_file, "请先运行 PART 1!"))
}

# 1.1 加载核心文件
obj <- readRDS(ld_core_file)
df_beta_core <- obj$df_beta_core
corr <- obj$corr

# 1.2 检查 LD Score 是否已缓存 (核心优化逻辑)
if (is.null(obj$ld)) {
    cat("LD Score (ld) 未缓存，正在计算 (这可能需要一些时间)...\n")

    # 这一步是耗时瓶颈
    ld <- sapply(seq_len(nrow(df_beta_core)), function(i) sum(corr[i, ]^2))

    # 1.3 缓存结果：更新 obj 列表并写回文件
    obj$ld <- ld
    saveRDS(obj, file = ld_core_file)
    cat("LD Score 计算完成，已缓存到", ld_core_file, "中。\n")
} else {
    ld <- obj$ld
    cat("LD Score (ld) 已从缓存文件加载。\n")
}

# 重新 attach 基因型
rdsfile <- paste0(plink_prefix, ".rds")
obj.bigSNP <- snp_attach(rdsfile)
G <- obj.bigSNP$genotypes
map <- obj.bigSNP$map
names(map)[names(map) == "marker.ID"] <- "rsid"
info_snp_full <- map %>% select(rsid, chr = chromosome, pos = physical.pos, a0 = allele2, a1 = allele1)

# 2. 读取和预处理 GWAS 汇总统计数据
cat("Reading and preprocessing GWAS file...\n")

sumstats_raw <- bigreadr::fread2(gwas_file,
                                 header = TRUE,
                                 sep = "\t",
                                 check.names = TRUE)

# 动态确定 rsID, BETA, SE, N 列名
gwas_col_names <- names(sumstats_raw)
rsid_col_name <- gwas_col_names[grep("rsID|rsid", gwas_col_names)][1]
beta_col_name <- gwas_col_names[grep("BETA|beta", gwas_col_names)][1]
se_col_name <- gwas_col_names[grep("SE|se", gwas_col_names)][1]
n_case_col_name <- gwas_col_names[grep("OBS_CT|N_case", gwas_col_names)][1]

# Filter GWAS variants and align their alleles.
sumstats_proc <- sumstats_raw %>%
    filter(.data[[rsid_col_name]] != ".", .data[[rsid_col_name]] != "") %>%
    transmute(
        chr = as.integer(.data[["X.CHROM"]]),
        rsid = .data[[rsid_col_name]],
        a1 = A1,
        # a0 必须是 REF 或 ALT 中不等于 A1 的那个
        a0 = if_else(A1 == REF, ALT, REF),

        beta = .data[[beta_col_name]],
        beta_se = .data[[se_col_name]],
        n_eff = as.numeric(.data[[n_case_col_name]])
    ) %>%
    filter(!is.na(beta), !is.na(beta_se), beta_se > 0, n_eff > 100)

cat("GWAS Summary 列名和等位基因定义已修正，准备 snp_match...\n")

# 3. SNP 匹配：效应值与 LD 核心 SNP 对齐
cat("Matching GWAS summary stats to LD core SNPs...\n")

# 关键修正 1: 强制只保留 LD 核心文件中的 rsid
sumstats_proc_filt <- sumstats_proc %>%
    semi_join(df_beta_core, by = "rsid")

df_beta <- snp_match(
  sumstats = sumstats_proc_filt,
  info_snp = df_beta_core,
  strand_flip = TRUE,
  join_by_pos = FALSE,
  remove_dups = TRUE
)

# 过滤掉匹配失败的 SNP
df_beta <- df_beta[df_beta$`_NUM_ID_` > 0, ]

# 关键修正 2: 严格排序和检查
df_beta <- df_beta[order(df_beta$chr, df_beta$pos), ]

if (nrow(df_beta) != nrow(df_beta_core)) {
  stop(paste0("FATAL ERROR: snp_match 丢弃了 ", nrow(df_beta_core) - nrow(df_beta),
              " 个 SNP。这表明等位基因定义仍有问题或存在未匹配的低质量 SNP。"))
}
cat("最终用于 LDpred2 的 SNP 数量:", nrow(df_beta), "\n")

# 4. LDSC 估计遗传力 (h2) - 直接使用 ld 变量
cat("Running LDSC using pre-calculated LD scores...\n")

# chi2 必须基于 df_beta 中匹配后的 beta/se
chi2 <- pmax((df_beta$beta / df_beta$beta_se)^2, 1e-6)

ldsc <- snp_ldsc(ld, length(ld), # 使用已加载或已计算的 ld 变量
                 chi2 = chi2,
                 sample_size = df_beta$n_eff,
                 ncores = NCORES)
h2_est <- pmax(ldsc["h2"], 0.001)
cat("h2 estimated:", h2_est, "\n")

# 5. LDpred2-auto 计算权重
cat("Running LDpred2-auto...\n")
set.seed(1)
auto <- snp_ldpred2_auto(
  corr, df_beta, h2_init = h2_est,
  vec_p_init = seq_log(1e-4, 1, 30),
  allow_jump_sign = FALSE,
  shrink_corr = 0.95,
  ncores = 8
)

# 提取稳定链的平均效应值
range_vals <- sapply(auto, function(x) diff(range(x$corr_est)))
keep <- range_vals > (0.95 * quantile(range_vals, 0.95, na.rm = TRUE))
keep[is.na(keep)] <- FALSE
if (sum(keep) == 0) keep <- which.max(range_vals)
cat("Converged chains:", sum(keep), "\n")

beta_auto <- rowMeans(sapply(auto[keep], `[[`, "beta_est"))
beta_auto[is.na(beta_auto)] <- 0

# 6. 计算 PRS
cat("Computing PRS...\n")
prs <- big_prodVec(G, beta_auto, ind.col = df_beta$`_NUM_ID_`, ncores = NCORES)

prs_df <- data.frame(
  FID = obj.bigSNP$fam$family.ID,
  IID = obj.bigSNP$fam$sample.ID,
  PRS = prs,
  PRS_std = scale(prs)
)

write.table(prs_df, out_prs_file, row.names = FALSE, quote = FALSE, sep = "\t")
cat("PART 2 完成！PRS 已保存：", out_prs_file, "\n")
