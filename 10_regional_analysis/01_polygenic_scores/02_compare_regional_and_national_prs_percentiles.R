# Compare regional and national PRS percentiles
# Regional hypertension and type 2 diabetes scores use TPMI LDpred2 weights. UA_h denotes hyperuricemia.

library(ggplot2)
library(dplyr)
library(tidyr)

cov_cols <- c("Gender", "Smoke_status", "BMI", "Age")
groups <- c("north", "south", "lingnan")
risk_cut <- 0.8

# 1. 读取协变量数据
cov_data <- read.csv("covariates_analysis.tsv", sep="\t", head=T)

# 2. 读取 cohort_metadata.csv 并建立省份到三大区域 (north, south, lingnan) 的映射
sample_info <- read.csv("cohort_metadata.csv", sep=",", header=TRUE, check.names=FALSE)

# 提取第4列(样品名称)和第13列(birthprov)
grp_map <- sample_info[, c(4, 13)]
colnames(grp_map) <- c("IID", "birthprov")

# 定义地理区域映射函数
assign_region <- function(prov) {
  if (is.na(prov)) return(NA)

  # 东北、华北、西北 -> north
  north_provs <- c(
    "黑龙江省", "吉林省", "辽宁省",                        # 东北
    "北京市", "天津市", "河北省", "山西省", "内蒙古自治区", # 华北
    "陕西省", "甘肃省", "青海省", "宁夏回族自治区", "新疆维吾尔自治区" # 西北
  )

  # 两广 -> lingnan
  lingnan_provs <- c("广东省", "广西壮族自治区")

  # 华中、华东、西南 -> south
  south_provs <- c(
    "河南省", "湖北省", "湖南省",                        # 华中
    "上海市", "江苏省", "浙江省", "安徽省", "福建省", "江西省", "山东省", # 华东
    "重庆市", "四川省", "贵州省", "云南省", "西藏自治区",  # 西南
    "海南省"                                             # 华南其他
  )

  if (prov %in% north_provs) {
    return("north")
  } else if (prov %in% lingnan_provs) {
    return("lingnan")
  } else if (prov %in% south_provs) {
    return("south")
  } else {
    return(NA) # 若有未包含的海外/未知省份，设为NA
  }
}

# 应用映射逻辑并过滤掉未能成功映射区域的样本
grp_map$group <- sapply(grp_map$birthprov, assign_region)
grp_map <- grp_map %>% select(IID, group) %>% filter(!is.na(group))

# 3. 疾病列表定义
dis_list <- list(
  list(n="Hyperuricaemia", f="binary_traits.tsv", col ="UA_h", prs="serum_urate_ldpred2_aligned.tsv"),
  list(n="Asthma", f="disease_traits.tsv", col ="Cdisease_16", prs="asthma_prscsx_aligned.tsv"),
  list(n="CAD", f="disease_traits.tsv", col ="Cdisease_7", prs="cad_prscsx_aligned.tsv"),
  list(n="HTN", f="binary_traits.tsv", col ="Hypertension", prs="hypertension_ldpred2_aligned.tsv"),
  list(n="T2D", f="binary_traits.tsv", col ="Diabetes", prs="t2d_ldpred2_aligned.tsv")
)

all_plot1_data <- data.frame()
all_plot2_data <- data.frame()
all_plot3_data <- data.frame()

for (d in dis_list){
  p_df <- read.csv(d$f, sep="\t", head=T)

  # 将表中的 -9 显式替换为 NA
  p_df[p_df == -9] <- NA

  # 统计原始表型数据中非缺失值 (NA) 的样本总数
  pheno_non_na_count <- sum(!is.na(p_df[[d$col]]))

  s_df <- read.csv(d$prs, sep="\t", head=T)

  # 内联结各个数据表
  tmp <- p_df %>%
    inner_join(s_df, by="IID") %>%
    inner_join(cov_data, by="IID") %>%
    inner_join(grp_map, by="IID")

  keep_cols <- c("IID", d$col, "SCORE1_AVG", "group", cov_cols)
  tmp <- na.omit(tmp[, keep_cols])

  # 打印当前疾病匹配到的样本数量以及原始表型非空样本数
  grp_counts <- table(factor(tmp$group, levels = groups))
  cat(sprintf("========================================\n"))
  cat(sprintf("[ Disease: %s (Phenotype column: %s) ]\n", d$n, d$col))
  cat(sprintf("Phenotype Non-NA (Raw) : %d\n", pheno_non_na_count))
  cat(sprintf("Matched & Complete cases:\n"))
  cat(sprintf("  - north   : %d\n", grp_counts["north"]))
  cat(sprintf("  - south   : %d\n", grp_counts["south"]))
  cat(sprintf("  - lingnan : %d\n", grp_counts["lingnan"]))
  cat(sprintf("  - Total   : %d\n", sum(grp_counts)))
  cat(sprintf("========================================\n\n"))

  # 计算百分位数与风险划分
  tmp$pct_national <- ecdf(tmp$SCORE1_AVG)(tmp$SCORE1_AVG)
  tmp <- tmp %>% group_by(group) %>% mutate(pct_regional = ecdf(SCORE1_AVG)(SCORE1_AVG)) %>% ungroup()
  tmp$risk_national <- ifelse(tmp$pct_national > risk_cut, "High", "Non-High")
  tmp$risk_regional <- ifelse(tmp$pct_regional > risk_cut, "High", "Non-High")

  df1 <- tmp %>% select(group, SCORE1_AVG) %>% mutate(Disease = d$n)
  all_plot1_data <- rbind(all_plot1_data, df1)

  df2 <- tmp %>% select(group, pct_regional, pct_national) %>% mutate(Disease = d$n)
  all_plot2_data <- rbind(all_plot2_data, df2)

  for(g in groups){
    sub_grp <- tmp[tmp$group == g, ]
    if(nrow(sub_grp) > 0) {
      reclass_table <- table(National = sub_grp$risk_national, Regional = sub_grp$risk_regional)
      df3 <- as.data.frame(reclass_table) %>% group_by(Regional) %>%
        mutate(Percentage = Freq / sum(Freq) * 100, Disease = d$n, Cohort = g) %>% ungroup()
      all_plot3_data <- rbind(all_plot3_data, df3)
    }
  }
}

# 绘图逻辑
all_plot1_data$group <- factor(all_plot1_data$group, levels=groups)

pdf("Fig1_MultiDisease_PRS_Distribution.pdf", width=13, height=6)
ggplot(all_plot1_data, aes(x=group, y=SCORE1_AVG, fill=group)) +
  geom_violin(alpha=0.5, trim=FALSE) +
  geom_boxplot(width=0.15, fill="white", outlier.shape=NA, color="black") +
  facet_wrap(~Disease, scales="free_y", nrow=1) +
  labs(title="PRS Baseline Distribution across Regions", x="", y="Raw PRS Value") +
  theme_bw(base_size=14) +
  scale_fill_manual(values=c("#E41A1C", "#377EB8", "#4DAF4A")) +
  theme(panel.grid.minor=element_blank(), legend.position="top", axis.text.x=element_text(angle=30, hjust=1))
dev.off()

all_plot2_data$group <- factor(all_plot2_data$group, levels=groups, labels=c("Northern", "Southern", "Lingnan"))
all_plot2_data$Disease <- factor(all_plot2_data$Disease, levels = c("Asthma", "CAD", "Hyperuricaemia", "HTN", "T2D"))

pdf("Fig2_MultiDisease_Percentilt_Shift_allregion.pdf", width=13, height=7.5)
ggplot(all_plot2_data, aes(x=pct_regional, y=pct_national)) +
  geom_point(aes(color=group), alpha=0.3, size=0.8) +
  geom_abline(intercept=0, slope=1, linetype="dashed", color="red", linewidth=0.8) +
  facet_grid(group ~ Disease) +
  scale_color_manual(values=c("Northern"="#377EB8", "Southern"="#4DAF4A", "Lingnan"="#FF7F00")) +
  labs(title="Percentile Shift across Regions", x="Regional Percentile", y="National Percentile") +
  scale_x_continuous(labels=scales::percent, limits=c(0,1), breaks=c(0, 0.5, 1)) +
  scale_y_continuous(labels=scales::percent, limits=c(0,1), breaks=c(0, 0.5, 1)) +
  theme_bw(base_size=14) +
  theme(panel.grid.minor=element_blank(), strip.background=element_rect(fill="gray95", color="gray80"),
        strip.text=element_text(face="bold"), legend.position="none") +
  coord_fixed()
dev.off()

all_plot3_data$Cohort <- factor(all_plot3_data$Cohort, levels = groups)
all_plot3_data$Label <- paste0(all_plot3_data$Freq, "\n(", round(all_plot3_data$Percentage, 1), "%)")
pdf("Fig3_MultiDisease_Reclassification_v2_0.2.pdf", width=14, height=9)
ggplot(all_plot3_data, aes(x=Regional, y=National, fill=Percentage)) +
  geom_tile(color="white", linewidth=0.8) +
  geom_text(aes(label=Label), size=3.5, fontface="bold") +
  facet_grid(Cohort ~ Disease) +
  scale_fill_gradient(low="#F7FCF5", high="#41AB5D") +
  labs(title="Risk Reclassification Matrix (Top 20%)",
       x="Regional Reference Category", y="National Reference Category") +
  theme_minimal(base_size=14) +
  theme(panel.grid = element_blank(), legend.position="right", strip.text=element_text(face="bold"))
dev.off()
