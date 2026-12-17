# SuSiE RSS binary traits


args <- commandArgs(trailingOnly = TRUE)
parse_args <- function(args) {
  params <- list()
  for (i in seq(1, length(args), by = 2)) {
    key <- gsub("--", "", args[i])
    params[[key]] <- args[i + 1]
  }
  return(params)
}
p <- parse_args(args)

library(data.table)
library(tidyverse)
library(susieR)

cat(paste0("\n[R-Logistic] 正在加载并分析目标区域: ", p$prefix, "\n"))

bim <- fread(p$bim, col.names = c("CHR", "ID", "CM", "POS", "A1", "A2"))
ld_matrix <- as.matrix(fread(p$ld, header = FALSE))

# Use PLINK column names so optional Firth and confidence interval fields can vary.
gwas_region <- fread(p$gwas, na.strings = c(".", "NA")) %>%
  rename(CHROM = '#CHROM') %>%
  filter(TEST == "ADD", CHROM == as.numeric(p$chr),
         POS >= as.numeric(p$start), POS <= as.numeric(p$end)) %>%
  mutate(OR = as.numeric(OR), P = as.numeric(P), SE = as.numeric(`LOG(OR)_SE`)) %>%
  filter(OR > 0) %>%
  mutate(BETA = log(OR)) %>%
  filter(is.finite(BETA), is.finite(SE), SE > 0, is.finite(P))

# Preserve published effect coding. Orient the signed LD matrix to the GWAS effect allele.
stopifnot(!anyDuplicated(bim$ID), !anyDuplicated(gwas_region$ID),
          nrow(bim) == nrow(ld_matrix), nrow(bim) == ncol(ld_matrix))
aligned_data <- left_join(
  bim %>% select(ID, chr_ld = CHR, pos_ld = POS, a1_ld = A1, a2_ld = A2),
  gwas_region, by = "ID"
)
keep <- !is.na(aligned_data$BETA)
aligned_data <- aligned_data[keep, ]
ld_matrix <- ld_matrix[keep, keep, drop = FALSE]
stopifnot(nrow(aligned_data) > 1, all(aligned_data$POS == aligned_data$pos_ld),
          all(aligned_data$CHROM == aligned_data$chr_ld), all(is.finite(ld_matrix)))
orientation <- with(aligned_data, case_when(
  A1 == a1_ld & OMITTED == a2_ld ~ 1,
  A1 == a2_ld & OMITTED == a1_ld ~ -1,
  TRUE ~ NA_real_
))
if (anyNA(orientation)) stop("Incompatible alleles in GWAS and LD reference")
ld_matrix <- ld_matrix * tcrossprod(orientation)

snp_names <- aligned_data$ID
rownames(ld_matrix) <- snp_names
colnames(ld_matrix) <- snp_names

# 投递 SuSiE 模型
susie_fit <- susie_rss(
  bhat = aligned_data$BETA,
  shat = aligned_data$SE,
  R = ld_matrix,
  n = aligned_data$OBS_CT[1],
  L = 10,
  max_iter = 500
)

# 成果输出A：全景 PIP 概率表（保留原始 OR 值方便后续汇报）
pip_df <- data.frame(
  SNP = snp_names,
  BP = aligned_data$POS,
  OR = aligned_data$OR,
  BETA_log = aligned_data$BETA,
  P_Value = aligned_data$P,
  PIP = susie_fit$pip
) %>% arrange(desc(PIP))

write.table(pip_df, file = paste0("finemap_res_", p$prefix, "_all_snps.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 成果输出B：95% 可信集文本摘要
cs_res <- susie_get_cs(susie_fit, X = NULL)
sink(paste0("finemap_res_", p$prefix, "_credible_sets.txt"))
cat(paste("===== SUSIE CREDIBLE SETS FOR LOGISTIC LOCUS:", p$prefix, "=====\n\n"))
print(cs_res$cs)
sink()

# 绘图同步保存
output_plot_name <- paste0("finemap_plot_", p$prefix)
png(paste0(output_plot_name, ".png"), width = 900, height = 500, res = 120)
susie_plot(susie_fit, y = "PIP", bfile = NULL, main = paste("Fine-mapping PIP (Logistic):", p$prefix))
dev.off()

pdf(paste0(output_plot_name, ".pdf"), width = 9, height = 5)
susie_plot(susie_fit, y = "PIP", bfile = NULL, main = paste("Fine-mapping PIP (Logistic):", p$prefix))
dev.off()

cat(paste0("[R-Process] 区域 ", p$prefix, " Logistic SuSiE 运行及绘图成功！\n"))
