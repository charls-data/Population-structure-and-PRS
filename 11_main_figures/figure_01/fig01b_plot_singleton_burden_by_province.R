# Figure 1b | Plot singleton burden by province

# Scientific Publication-Ready Violin + Boxplot + Jitter Plot + Fig.1b summary

library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(patchwork)

# 1. 核心参数与映射表定义

# 1.1 中文到英文全拼的映射
province_map <- c(
  "黑龙江"="Heilongjiang", "吉林"="Jilin", "辽宁"="Liaoning",
  "北京"="Beijing", "天津"="Tianjin", "河北"="Hebei", "山西"="Shanxi", "内蒙古"="Inner Mongolia",
  "陕西"="Shaanxi", "甘肃"="Gansu", "青海"="Qinghai", "宁夏"="Ningxia", "新疆"="Xinjiang",
  "山东"="Shandong", "江苏"="Jiangsu", "安徽"="Anhui", "上海"="Shanghai", "浙江"="Zhejiang", "福建"="Fujian",
  "河南"="Henan", "湖北"="Hubei", "湖南"="Hunan", "江西"="Jiangxi",
  "四川"="Sichuan", "重庆"="Chongqing", "云南"="Yunnan", "贵州"="Guizhou", "西藏"="Tibet",
  "广东"="Guangdong", "广西"="Guangxi", "海南"="Hainan",
  "中国大陆以外"="Overseas"
)

# 1.2 严格按照学术地理区域排序（从左至右）：东北 -> 华北 -> 西北 -> 华东 -> 华中 -> 西南 -> 岭南 (South) -> 境外
region_order <- c(
  # 东北 (Northeast)
  "Heilongjiang", "Jilin", "Liaoning",
  # 华北 (North)
  "Beijing", "Tianjin", "Hebei", "Shanxi", "Inner Mongolia",
  # 西北 (Northwest)
  "Shaanxi", "Gansu", "Qinghai", "Ningxia", "Xinjiang",
  # 华东 (East)
  "Shandong", "Jiangsu", "Anhui", "Shanghai", "Zhejiang", "Fujian",
  # 华中 (Central)
  "Henan", "Hubei", "Hunan", "Jiangxi",
  # 西南 (Southwest)
  "Sichuan", "Chongqing", "Yunnan", "Guizhou", "Tibet",
  # 岭南/华南 (South)
  "Guangdong", "Guangxi", "Hainan",
  # 其他
  "Overseas"
)

# 2. 核心辅助函数

# 2.1 离群值过滤函数 (1.5 * IQR)
remove_outliers_iqr <- function(x, coef = 1.5) {
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR_val <- Q3 - Q1
  lower <- Q1 - coef * IQR_val
  upper <- Q3 + coef * IQR_val
  x >= lower & x <= upper
}

# 2.2 统一的绘图工厂函数 (严肃学术风)
plot_factory <- function(data, y_label, title_label, palette_name = "Set3") {
  # 动态计算当前数据包含的有效省份数量以分配颜色
  n_prov <- length(unique(data$Province))
  prov_colors <- colorRampPalette(brewer.pal(min(12, n_prov), palette_name))(n_prov)

  ggplot(data, aes(x = Province, y = DIPLOID_SINGLETON_CT)) +
    # 1. 底层微型抖动散点 (增加数据颗粒感，大样本下极具质感)
    geom_jitter(width = 0.22, size = 0.3, alpha = 0.12, color = "grey30") +
    # 2. 半透明小提琴图 (展示群体密度分布)
    geom_violin(aes(fill = Province), alpha = 0.5, color = NA, width = 0.85) +
    # 3. 嵌入式窄条箱线图 (展示精细中位数与四分位数，对齐生理年龄图风格)
    geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.5) +
    # 4. 颜色与坐标轴设置
    scale_fill_manual(values = prov_colors, guide = "none") +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0.05, 0.08))) +
    labs(title = title_label, x = NULL, y = y_label) +
    # 5. 严格的纯白学术期刊主题
    theme_minimal(base_size = 12, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.text.x = element_text(angle = 60, hjust = 1, size = 9.5, color = "black"), # 60度角防止长全拼重叠
      axis.text.y = element_text(size = 10, color = "black"),
      axis.title.y = element_text(face = "bold", size = 11),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "grey93", linetype = "dashed"), # 弱化纵向网格做对齐辅助
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5),
      plot.margin = margin(10, 15, 10, 15)
    )
}

# 3. 数据读入与清洗流水线

cat("--> 正在读取原始数据...\n")
snp   <- read_tsv("singleton_snps.scount",   comment = "", col_types = cols())
indel <- read_tsv("singleton_indels.scount", comment = "", col_types = cols())
pheno <- read_csv("cohort_metadata.csv", col_types = cols())

# 3.1 统一表头清洗逻辑函数
clean_pipeline <- function(count_df, type_label) {
  count_df %>%
    select(IID, DIPLOID_SINGLETON_CT) %>%
    inner_join(pheno %>% rename(IID = `样品名称`), by = "IID") %>%
    mutate(Province_ZH = trimws(`birthprov`)) %>%
    filter(!is.na(Province_ZH), !is.na(DIPLOID_SINGLETON_CT)) %>%
    mutate(Province = province_map[Province_ZH], Type = type_label) %>%
    filter(!is.na(Province)) # 剔除不在映射表中的未知地域
}

cat("--> 正在处理并合并单项突变数据...\n")
dat_snp_raw   <- clean_pipeline(snp, "SNP")
dat_indel_raw <- clean_pipeline(indel, "Indel")

# 3.2 生成总突变 (Total = SNP + Indel) 原始样本库
dat_total_raw <- bind_rows(
    snp %>% select(IID, DIPLOID_SINGLETON_CT),
    indel %>% select(IID, DIPLOID_SINGLETON_CT)
  ) %>%
  group_by(IID) %>%
  summarise(DIPLOID_SINGLETON_CT = sum(DIPLOID_SINGLETON_CT), .groups = "drop") %>%
  inner_join(pheno %>% rename(IID = `样品名称`), by = "IID") %>%
  mutate(Province_ZH = trimws(`birthprov`)) %>%
  filter(!is.na(Province_ZH), !is.na(DIPLOID_SINGLETON_CT)) %>%
  mutate(Province = province_map[Province_ZH], Type = "Total") %>%
  filter(!is.na(Province))

# 4. 关键过滤逻辑：样本量过滤与离群值清洗

process_final_data <- function(raw_df) {
  raw_df %>%
    # 步骤一：按省份统计人数，严格剔除少于 50 人的省份
    group_by(Province) %>%
    mutate(sample_n = n()) %>%
    filter(sample_n >= 50) %>%
    # 步骤二：在保留下来的省份内部，独立进行 IQR 离群值移除
    filter(remove_outliers_iqr(DIPLOID_SINGLETON_CT)) %>%
    ungroup() %>%
    # 步骤三：按照设定的地理区域因子顺序进行排序映射
    mutate(Province = factor(Province, levels = intersect(region_order, unique(Province))))
}

cat("--> 正在执行过滤（N >= 50）与离群值清洗...\n")
dat_snp_final   <- process_final_data(dat_snp_raw)
dat_indel_final <- process_final_data(dat_indel_raw)
dat_total_final <- process_final_data(dat_total_raw)

# 4.1 新增：打印与导出 Fig.1b 原图对应的统计量
# 只统计原作图脚本 dat_*_final 中实际保留的样本。
# 原过滤规则不变：各省原始 N >= 50；然后在每个省内做 1.5 x IQR 去离群值。
# 特别注意：不再额外要求 IQR 去离群值之后仍然 N >= 50。

summarise_for_fig1b <- function(raw_df, final_df, type_name) {
  n_before <- raw_df %>%
    group_by(Province) %>%
    summarise(N_before_IQR = n(), .groups = "drop")

  final_df %>%
    group_by(Province) %>%
    summarise(
      N_plotted = n(),
      Mean = mean(DIPLOID_SINGLETON_CT),
      SD = sd(DIPLOID_SINGLETON_CT),
      Median = median(DIPLOID_SINGLETON_CT),
      Q1 = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.25)),
      Q3 = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.75)),
      Min = min(DIPLOID_SINGLETON_CT),
      Max = max(DIPLOID_SINGLETON_CT),
      .groups = "drop"
    ) %>%
    mutate(Province = as.character(Province)) %>%
    left_join(n_before, by = "Province") %>%
    mutate(
      Type = type_name,
      N_removed_IQR = N_before_IQR - N_plotted,
      Plot_order = match(Province, region_order)
    ) %>%
    select(Type, Plot_order, Province, N_before_IQR,
           N_plotted, N_removed_IQR, Mean, SD, Median, Q1, Q3, Min, Max) %>%
    arrange(Plot_order)
}

fig1b_province_stats <- bind_rows(
  summarise_for_fig1b(dat_snp_raw,   dat_snp_final,   "SNP"),
  summarise_for_fig1b(dat_indel_raw, dat_indel_final, "Indel"),
  summarise_for_fig1b(dat_total_raw, dat_total_final, "Total")
)

fig1b_overall_stats <- bind_rows(
  dat_snp_final   %>% mutate(Type = "SNP"),
  dat_indel_final %>% mutate(Type = "Indel"),
  dat_total_final %>% mutate(Type = "Total")
) %>%
  group_by(Type) %>%
  summarise(
    N_plotted = n(),
    N_provinces = n_distinct(Province),
    Mean = mean(DIPLOID_SINGLETON_CT),
    SD = sd(DIPLOID_SINGLETON_CT),
    Median = median(DIPLOID_SINGLETON_CT),
    Q1 = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.25)),
    Q3 = as.numeric(quantile(DIPLOID_SINGLETON_CT, 0.75)),
    Min = min(DIPLOID_SINGLETON_CT),
    Max = max(DIPLOID_SINGLETON_CT),
    .groups = "drop"
  )

write_tsv(fig1b_province_stats, "Fig1b_Province_Statistics.tsv")
write_tsv(fig1b_overall_stats,  "Fig1b_Overall_Statistics.tsv")

cat("\n========== Fig.1b 整体统计（与原图过滤一致）==========\n")
print(as.data.frame(fig1b_overall_stats), row.names = FALSE)
cat("\n========== Fig.1b 各省统计（全部输出见 TSV）==========\n")
print(as.data.frame(fig1b_province_stats), row.names = FALSE)
cat("\n新增统计文件：\n")
cat("  Fig1b_Province_Statistics.tsv\n")
cat("  Fig1b_Overall_Statistics.tsv\n\n")

# 5. 绘图与出图保存

cat("--> 正在渲染图表...\n")

# 版本一：SNP 与 Indel 分离面板图 (使用经典 Paired 学术色系)
p_snp   <- plot_factory(dat_snp_final,   "SNP Singleton Count",   "Distribution of SNP Singletons",   "Paired")
p_indel <- plot_factory(dat_indel_final, "Indel Singleton Count", "Distribution of Indel Singletons", "Paired")
fig_split <- p_snp / p_indel

# 版本二：Total (SNP + Indel 合并) 单图 (使用柔和的 Set3 区分各区域)
fig_total <- plot_factory(dat_total_final, "Total Genomic Singleton Count", "Distribution of Total Genomic Singletons", "Set3")

# 保存为科研出版常用的高清晰度矢量图 PDF 格式
cat("--> 正在保存图表至本地...\n")
ggsave("Genomic_Singletons_Split_Format.pdf", fig_split, width = 14, height = 10, device = "pdf")
ggsave("Genomic_Singletons_Total_Format.pdf", fig_total, width = 14, height = 6.5, device = "pdf")

cat("=== 运行成功完成！ ===\n")
cat("已生成文件：\n1. Genomic_Singletons_Split_Format.pdf (SNP/Indel独立面板)\n2. Genomic_Singletons_Total_Format.pdf (合并总变异面板)\n")
