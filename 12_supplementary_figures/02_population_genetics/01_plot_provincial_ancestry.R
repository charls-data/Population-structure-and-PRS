# Plot provincial ancestry components

library(tidyverse)
library(data.table)

# 1. 数据读取与匹配

# Seven-component ancestry estimates
q_data <- fread("ancestry_panel.7.Q")
K <- ncol(q_data)
stopifnot(K == 7L)
colnames(q_data) <- paste0("K", 1:K)

# 读取 fam 文件以对齐 SampleID
fam_info <- fread("ancestry_panel.fam")
stopifnot(nrow(fam_info) == nrow(q_data))
q_data$SampleID <- fam_info$V2

# 读取省份信息 (population_labels.tsv)
pheno_data <- fread("population_labels.tsv", header = TRUE)
colnames(pheno_data)[c(1, 3)] <- c("SampleID", "birthplace")

# 合并数据
merged_data <- q_data %>%
  inner_join(pheno_data[, .(SampleID, birthplace)], by = "SampleID")

province_mapping <- c(
  "黑龙江" = "Heilongjiang", "吉林" = "Jilin", "辽宁" = "Liaoning",
  "北京"   = "Beijing",      "天津" = "Tianjin", "河北" = "Hebei",
  "山西"   = "Shanxi",       "内蒙古" = "Inner Mongolia",
  "陕西"   = "Shaanxi",      "宁夏" = "Ningxia", "甘肃" = "Gansu", "青海" = "Qinghai",
  "上海"   = "Shanghai",     "江苏" = "Jiangsu", "浙江" = "Zhejiang", "安徽" = "Anhui",
  "福建"   = "Fujian",       "江西" = "Jiangxi", "山东" = "Shandong",
  "河南"   = "Henan",        "湖北" = "Hubei",   "湖南" = "Hunan",
  "广东"   = "Guangdong",    "广西" = "Guangxi", "海南" = "Hainan",
  "重庆"   = "Chongqing",    "四川" = "Sichuan", "贵州" = "Guizhou", "云南" = "Yunnan",
  "西藏"   = "Tibet",        "新疆" = "Xinjiang", "中国大陆以外" = "Outside Mainland"
)

# 【核心修改】转换为拼音，并剔除未能成功映射或空白的无效行
merged_data <- merged_data %>%
  mutate(birthplace = province_mapping[birthplace]) %>%
  filter(!is.na(birthplace) & birthplace != "" & birthplace != "NA")

# 3. 统计、过滤与打印

# 统计每个拼音省份匹配到的样本数
province_stats <- merged_data %>%
  group_by(birthplace) %>%
  summarise(Sample_Count = n()) %>%
  arrange(desc(Sample_Count))

# 打印匹配结果（控制台输出，全英文/拼音）
cat("--- Sample Matching and Filtering Summary ---\n")
print(as.data.frame(province_stats))

# 过滤掉样本数少于 100 的省份
keep_provinces <- province_stats %>%
  filter(Sample_Count >= 100) %>%
  pull(birthplace)

filtered_data <- merged_data %>%
  filter(birthplace %in% keep_provinces)

cat("\nNumber of retained provinces:", length(keep_provinces), "\n")
cat("Total sample size (after filtering):", nrow(filtered_data), "\n")

# 4. 计算均值与排序逻辑

# 按省份计算各祖源成分的平均值
province_means <- filtered_data %>%
  group_by(birthplace) %>%
  summarise(across(starts_with("K"), mean))

# 排序逻辑：
# 1. 找到每个省份中平均占比最大的 K 成分
# 2. 按照该主导成分的名称和比例进行排序，使图表更有规律性
province_order_df <- province_means %>%
  rowwise() %>%
  mutate(
    Max_Val = max(c_across(starts_with("K"))),
    Dominant_K = names(.)[which.max(c_across(starts_with("K"))) + 1] # +1 因为第一列是名字
  ) %>%
  ungroup() %>%
  # 先按主导成分类别排，再按该成分比例降序排
  arrange(Dominant_K, desc(Max_Val))

# 锁定省份顺序，防止 ggplot 默认按字母重排
province_means$birthplace <- factor(province_means$birthplace, levels = province_order_df$birthplace)

# 5. 绘图 (全英文无中文版本)

# 转换为长格式
plot_df <- province_means %>%
  pivot_longer(cols = starts_with("K"), names_to = "Component", values_to = "Mean_Proportion")

p <- ggplot(plot_df, aes(x = birthplace, y = Mean_Proportion, fill = Component)) +
  geom_bar(stat = "identity", width = 0.8) + # 这里的每一根柱子是一个省
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_brewer(palette = "Set3") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    panel.grid = blank_grid <- element_blank(),
    legend.position = "right",
    # 增加图例文字大小
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  labs(
    title = "Population Structure by Province (Mean Ancestry, N >= 100)",
    x = "Province",
    y = "Average Proportion",
    fill = "Component"
  )

# 保存
ggsave("admixture_province_mean7.png", p, width = 12, height = 6, dpi = 300)
ggsave("admixture_province_mean7.pdf", p, width = 12, height = 6)
