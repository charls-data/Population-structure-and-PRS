# Figure 3b | Estimate and plot hyperuricaemia odds ratios

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. 全局参数设置
cov_cols <- c("Gender", "Smoke_status", "BMI", "Age")

# 2. 数据读取与整合
cov_data <- read.csv("covariates_analysis.tsv", sep = "\t", header = TRUE)

n_iid <- read.table("north_ids.tsv", header = TRUE) %>% mutate(group = "north")
s_iid <- read.table("south_ids.tsv", header = TRUE) %>% mutate(group = "south")
l_iid <- read.table("lingnan_ids.tsv", header = TRUE) %>% mutate(group = "lingnan")
grp_map <- rbind(n_iid, s_iid, l_iid) %>% select(IID, group)

p_df <- read.csv("binary_traits.tsv", sep = "\t", header = TRUE)
s_df <- read.csv("serum_urate_ldpred2_aligned.tsv", sep = "\t", header = TRUE)

tmp <- p_df %>%
  inner_join(s_df, by = "IID") %>%
  inner_join(cov_data, by = "IID") %>%
  inner_join(grp_map, by = "IID")

tmp <- tmp[tmp$UA_h != -9, ]
tmp <- na.omit(tmp[, c("UA_h", "SCORE1_AVG", "group", cov_cols)])

# 修复 scale() 返回矩阵导致 case_when 报错的问题 (强制转成 numeric 向量)
tmp$PRS_nat_std <- as.numeric(scale(tmp$SCORE1_AVG))

# 3. 对称划分 20/20 风险梯队

# A. 全国层面划分：Bottom 20%, Mid 60%, Top 20%
q20_nat <- quantile(tmp$PRS_nat_std, 0.20)
q80_nat <- quantile(tmp$PRS_nat_std, 0.80)

tmp$nat_tier <- case_when(
  tmp$PRS_nat_std <= q20_nat ~ "Low20",
  tmp$PRS_nat_std >= q80_nat ~ "Top20",
  TRUE ~ "Mid60"
)

# B. 区域内部层面划分：按各自区域单独切分 Bottom 20%, Mid 60%, Top 20%
tmp <- tmp %>%
  group_by(group) %>%
  mutate(
    q20_reg = quantile(SCORE1_AVG, 0.20),
    q80_reg = quantile(SCORE1_AVG, 0.80),
    reg_tier = case_when(
      SCORE1_AVG <= q20_reg ~ "Low20",
      SCORE1_AVG >= q80_reg ~ "Top20",
      TRUE ~ "Mid60"
    )
  ) %>%
  ungroup()

# 4. 模型拟合与统计量提取

# 构造全国统一基准的组合变量
tmp$comb_nat <- paste0(tmp$group, "_", tmp$nat_tier)
tmp$is_nat_bottom20 <- ifelse(tmp$nat_tier == "Low20", "National_Bottom20", tmp$comb_nat)

comb_levels <- c("National_Bottom20",
                 "north_Top20", "south_Top20", "lingnan_Low20", "lingnan_Top20")
tmp$is_nat_bottom20 <- factor(tmp$is_nat_bottom20, levels = comb_levels)

# 拟合全国统一基准模型
m_national_neutral <- glm(UA_h ~ is_nat_bottom20 + Gender + Smoke_status + BMI + Age,
                          data = tmp, family = binomial)

# 提取逻辑回归统计量的辅助函数
get_stats_single <- function(model, term, display_name, category) {
  s <- summary(model)$coefficients
  if (term %in% rownames(s)) {
    ci <- exp(suppressMessages(confint.default(model, parm = term, level = 0.95)))
    or_val <- exp(coef(model)[term])
    p_val <- s[term, 4]
    return(data.frame(
      Category = category,
      Model = display_name,
      OR = or_val,
      Lower = ci[1],
      Upper = ci[2],
      P = p_val
    ))
  }
  return(NULL)
}

plot_df <- data.frame()

# 对照视角 1：【黄色线条】区域内部严格 20/20 自比 (Top 20% vs Regional Bottom 20%)
for (g in c("north", "south", "lingnan")) {
  # 严格只保留区域内的 Top 20% 和 Bottom 20% 人群进行 1:1 基准对比
  sub_data <- tmp[tmp$group == g & tmp$reg_tier %in% c("Low20", "Top20"), ]
  sub_data$reg_tier <- factor(sub_data$reg_tier, levels = c("Low20", "Top20"))

  m_reg <- glm(UA_h ~ reg_tier + Gender + Smoke_status + BMI + Age, data = sub_data, family = binomial)
  plot_df <- rbind(plot_df, get_stats_single(m_reg, "reg_tierTop20",
                                            paste0(toupper(g), " (vs Regional Bottom 20%)"),
                                            "1. Regional Internal Ref (Top 20% vs Reg Low 20%)"))
}

# 对照视角 2：【蓝色线条】全国中立统一基准 (vs National Bottom 20%)
plot_df <- rbind(plot_df, get_stats_single(m_national_neutral, "is_nat_bottom20north_Top20",
                                           "NORTH High Risk (vs National Bottom 20%)",
                                           "2. National Neutral Ref (Top 20% vs Nat Low 20%)"))

plot_df <- rbind(plot_df, get_stats_single(m_national_neutral, "is_nat_bottom20south_Top20",
                                           "SOUTH High Risk (vs National Bottom 20%)",
                                           "2. National Neutral Ref (Top 20% vs Nat Low 20%)"))

# Lingnan upper quintile versus the pooled lower quintile.

plot_df <- rbind(plot_df, get_stats_single(m_national_neutral, "is_nat_bottom20lingnan_Top20",
                                           "LINGNAN High Risk (vs National Bottom 20%)",
                                           "2. National Neutral Ref (Top 20% vs Nat Low 20%)"))

# 固定纵轴 Y 轴展现顺序
plot_df$Model <- factor(plot_df$Model, levels = rev(plot_df$Model))

# 5. 绘制出版级森林图
pdf("Aligned_20_20_PRS_Forest.pdf", width = 8, height = 7)

ggplot(plot_df, aes(x = OR, y = Model, color = Category)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.25, linewidth = 0.8) +
  geom_point(size = 3.5) +
  geom_text(aes(x = Upper, label = paste0("  OR=", sprintf("%.2f", OR),
                                          " (P", ifelse(P < 0.001, "<0.001", sprintf("=%.3f", P)), ")")),
            hjust = 0, vjust = 0.4, size = 3.2, show.legend = FALSE) +
  coord_cartesian(clip = "off") +
  scale_x_continuous(limits = c(0.8, max(plot_df$Upper, na.rm = TRUE) * 1.35)) +
  scale_color_manual(values = c("1. Regional Internal Ref (Top 20% vs Reg Low 20%)" = "#E69F00",
                                "2. National Neutral Ref (Top 20% vs Nat Low 20%)" = "#0072B2")) +
  labs(
    title = "Risk Assessment Disclosed by Symmetrically Aligned Benchmarks",
    x = "Odds Ratio (vs. Bottom 20% Reference Group)",
    y = "",
    color = "Evaluation System"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
    axis.text.y = element_text(face = "bold", color = "black"),
    plot.margin = margin(t = 15, r = 140, b = 15, l = 15, unit = "pt")
  )

dev.off()

message("Forest plot saved.")
