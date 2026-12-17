# Figure 2d | Plot ADMIXTURE k07 by province

library(tidyverse)
library(data.table)

# 1. 数据加载
q_data <- fread("ancestry_panel.7.Q")
K <- ncol(q_data)
colnames(q_data) <- paste0("K", 1:K)

fam_info <- fread("ancestry_order.fam")
q_data$样品名称 <- fam_info$V2

pheno_data <- fread("cohort_metadata.csv", header = TRUE)

# 2. 拼音映射表配置
province_mapping <- c(
  "黑龙江省"="Heilongjiang", "吉林省"="Jilin", "辽宁省"="Liaoning", "北京市"="Beijing", "天津市"="Tianjin",
  "河北省"="Hebei", "山西省"="Shanxi", "内蒙古自治区"="Inner Mongolia", "山东省"="Shandong", "江苏省"="Jiangsu",
  "安徽省"="Anhui", "上海市"="Shanghai", "浙江省"="Zhejiang", "福建省"="Fujian", "河南省"="Henan",
  "湖北省"="Hubei", "湖南省"="Hunan", "江西省"="Jiangxi", "广东省"="Guangdong", "广西壮族自治区"="Guangxi",
  "海南省"="Hainan", "四川省"="Sichuan", "重庆市"="Chongqing", "云南省"="Yunnan", "贵州省"="Guizhou",
  "西藏自治区"="Tibet", "陕西省"="Shaanxi", "甘肃省"="Gansu", "青海省"="Qinghai", "宁夏回族自治区"="Ningxia",
  "新疆维吾尔自治区"="Xinjiang", "中国大陆以外"="Overseas"
)

# 3. 大区映射与分面顺序锁定
custom_geo_order <- c(

  # 1. 北方
  "Xinjiang","Qinghai", "Gansu",
  "Shaanxi", "Shanxi", "Inner Mongolia", "Hebei", "Beijing", "Tianjin",
  "Liaoning", "Jilin", "Heilongjiang",
  # 2. 华东
  "Shandong", "Anhui", "Jiangsu", "Shanghai", "Zhejiang", "Jiangxi", "Fujian",
  # 3. 华中
  "Henan", "Hubei", "Hunan",
  # 4. 西南
  "Sichuan", "Chongqing", "Guizhou", "Yunnan",
  # 5. 岭南
  "Guangxi", "Guangdong"
)

# 4. 数据过滤与拼音转换
merged_data <- q_data %>%
  inner_join(pheno_data[, .(样品名称, birthprov)], by = "样品名称") %>%
  mutate(birthprov = province_mapping[birthprov]) %>%
  filter(!is.na(birthprov) & birthprov != "" & birthprov != "NA") %>%
  filter(birthprov %in% custom_geo_order) %>%
  group_by(birthprov) %>%
  filter(n() >= 50) %>%
  ungroup()

ordered_provinces <- custom_geo_order[custom_geo_order %in% unique(merged_data$birthprov)]
merged_data$birthprov <- factor(merged_data$birthprov, levels = ordered_provinces)

# Define geographic regions
region_mapping_df <- tibble(
  Province = c(
    # North
    "Qinghai", "Gansu", "Xinjiang",
    "Shaanxi", "Shanxi", "Inner Mongolia", "Hebei", "Beijing", "Tianjin",
    "Liaoning", "Jilin", "Heilongjiang",
    # East
    "Shandong", "Anhui", "Jiangsu", "Shanghai", "Zhejiang", "Jiangxi", "Fujian",
    # Central
    "Henan", "Hubei", "Hunan",
    # Southwest
    "Sichuan", "Chongqing", "Guizhou", "Yunnan",
    # South
    "Guangxi", "Guangdong"
  ),
  Region = c(
    rep("North", 12),
    rep("East", 7),
    rep("Central", 3),
    rep("Southwest", 4),
    rep("Lingnan", 2)
  )
)

# 5. 组内排序逻辑
sorted_data <- merged_data %>%
  arrange(birthprov) %>%
  group_by(birthprov) %>%
  arrange(desc(K1), .by_group = TRUE) %>%
  ungroup() %>%
  mutate(idx = row_number()) %>%
  left_join(region_mapping_df, by = c("birthprov" = "Province"))

# 计算省份坐标范围
province_ranges <- sorted_data %>%
  group_by(birthprov) %>%
  summarise(xmin = min(idx), xmax = max(idx), xmid = mean(idx), .groups = "drop")

# 计算大区坐标范围
region_ranges <- sorted_data %>%
  group_by(Region) %>%
  summarise(xmin = min(idx), xmax = max(idx), .groups = "drop")

# 6. 转换绘图格式
plot_df <- sorted_data %>%
  pivot_longer(cols = starts_with("K"), names_to = "Component", values_to = "Proportion")

# 7. 绘图与保存
p <- ggplot(plot_df, aes(x = idx, y = Proportion, fill = Component)) +
  geom_bar(stat = "identity", width = 1, color = NA) +

  # 顶部绘制大区横线
  geom_segment(
    data = region_ranges,
    aes(x = xmin, xend = xmax, y = 1.02, yend = 1.02),
    color = "black", size = 0.8, lineend = "butt",
    inherit.aes = FALSE
  ) +

  # 顶部添加大区名称
  geom_text(
    data = region_ranges,
    aes(x = (xmin + xmax) / 2, y = 1.04, label = Region),
    vjust = 0, size = 4.5, fontface = "bold",
    inherit.aes = FALSE
  ) +

  # 底部添加省份名称
  geom_text(
    data = province_ranges,
    aes(x = xmid, y = -0.02, label = birthprov),
    vjust = 1, angle = 90, hjust = 1, size = 3, fontface = "bold",
    inherit.aes = FALSE
  ) +

  scale_y_continuous(expand = c(0, 0), limits = c(-0.1, 1.15)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_brewer(palette = "Set3") +

  coord_cartesian(clip = "off") +

  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    plot.margin = margin(t = 25, r = 10, b = 60, l = 10),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  labs(y = "Ancestry Proportion", fill = "Ancestry")

ggsave("admixture7_filtered_with_region_bar.png", p, width = 16, height = 7, dpi = 300)
ggsave("admixture7_filtered_with_region_bar.pdf", p, width = 16, height = 7)
