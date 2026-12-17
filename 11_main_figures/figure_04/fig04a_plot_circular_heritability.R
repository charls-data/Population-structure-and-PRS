# Figure 4a | Plot circular heritability

# 1. 加载必要的 R 包
library(ggplot2)
library(dplyr)
library(readr)
library(stringr)

# 2. 定义文件路径与正确列名
file_cont    <- "heritability_quantitative.tsv"
file_bi      <- "heritability_binary.tsv"
file_disease <- "heritability_disease.tsv"

correct_colnames <- c("Trait", "V_G", "V_e", "Vp", "VG_Vp", "logL", "logL0", "LRT", "df", "Pval", "n", "SE")

# 3. 读取三份数据并打标签
data_list <- list()

if (file.exists(file_cont)) {
  data_list[["Continuous"]] <- read_table(file_cont, skip = 1, col_names = correct_colnames) %>%
    select(Trait, VG_Vp, SE) %>%
    mutate(Source_Type = "Quantitative")
}

if (file.exists(file_bi)) {
  data_list[["Binary"]] <- read_table(file_bi, skip = 1, col_names = correct_colnames) %>%
    select(Trait, VG_Vp, SE) %>%
    mutate(Source_Type = "Binary")
}

if (file.exists(file_disease)) {
  data_list[["Disease"]] <- read_table(file_disease, skip = 1, col_names = correct_colnames) %>%
    select(Trait, VG_Vp, SE) %>%
    mutate(Source_Type = "Disease")
}

plot_data <- bind_rows(data_list)

# 4. 数据清洗、精准去重与表型分类
remove_traits <- c("VD_l", "UA_h", "UA_h2", "CYSc_h", "CYSc_h2", "HDL_l", "LDL_h", "TG_h")

plot_data_clean <- plot_data %>%
  filter(!(Source_Type %in% c("Binary", "Disease") & Trait %in% remove_traits)) %>%
  mutate(
    Clean_Name = str_remove(Trait, "^bl_"),
    Clean_Name = str_to_title(Clean_Name)
  ) %>%
  distinct(Clean_Name, .keep_all = TRUE) %>%
  mutate(
    Category = case_when(
      Clean_Name %in% c("Hdl", "Ldl", "Tg", "Cho", "Cho_h", "Dyslipidemia") ~ "Lipids",
      Clean_Name %in% c("Alt", "Ast", "Ggt", "Dbil", "Ibil", "Tbil", "Ldh", "Liver_diseases") ~ "Liver Function",
      Clean_Name %in% c("Bun", "Bun_h", "Crea", "Cysc", "Ua", "Ua_h", "Kidney_diseases", "Kidney_gfr_epi") ~ "Renal Function",
      Clean_Name %in% c("Glu", "Hbalc", "Diabetes", "Pre_diabetes", "Metabolic_disease") ~ "Glycemic & Metabolic",
      Clean_Name %in% c("Hct", "Hgb", "Mcv", "Plt", "Wbc", "Crp_h", "Anemia") ~ "Blood & Hematology",
      Clean_Name %in% c("Hypertension", "Stroke", "Heart_diseases", "Cancer", "Arthritis",
                        "Asthma", "Parkinson_disease", "Glaucoma", "Lung_diseases",
                        "Digestive_disease", "Memory_related_disease") ~ "Diseases",
      TRUE ~ "Other Phenotypes"
    )
  )

# 5. 【核心优化】：重排 Category 顺序，使各组高矮错落，形态均衡
# 重新定义 Category 的 Factor level 顺序，让矮柱子靠近顶部坐标轴，高柱子分布在两侧
category_order <- c(
  "Blood & Hematology",
  "Diseases",
  "Glycemic & Metabolic",
  "Lipids",
  "Liver Function",
  "Other Phenotypes",
  "Renal Function"
)

plot_data_clean$Category <- factor(plot_data_clean$Category, levels = category_order)

# 构建组间空隙
empty_bar <- 2
plot_data_ordered <- data.frame()

for (cat in category_order) {
  sub_df <- plot_data_clean %>% filter(Category == cat) %>% arrange(Clean_Name)

  empty_df <- data.frame(matrix(NA, nrow = empty_bar, ncol = ncol(sub_df)))
  colnames(empty_df) <- colnames(sub_df)
  empty_df$Category <- cat

  plot_data_ordered <- bind_rows(plot_data_ordered, sub_df, empty_df)
}

# 正上方 (12点钟) 插入坐标轴留白 (Axis Gap)
axis_gap_size <- 4
axis_gap_df <- data.frame(matrix(NA, nrow = axis_gap_size, ncol = ncol(plot_data_ordered)))
colnames(axis_gap_df) <- colnames(plot_data_ordered)
axis_gap_df$Category <- "Axis_Gap"

plot_data_ordered <- bind_rows(axis_gap_df, plot_data_ordered) %>%
  mutate(id = row_number())

# 6. 极坐标标签角度与对齐计算（保持文字朝外与不倒挂）
number_of_bar <- nrow(plot_data_ordered)

plot_data_ordered <- plot_data_ordered %>%
  mutate(
    angle_raw = 90 - 360 * (id - 0.5) / number_of_bar,
    angle = ifelse(angle_raw < -90, angle_raw + 180, angle_raw),
    hjust = ifelse(angle_raw < -90, 1, 0)
  )

# 7. 构建坐标轴与网格线
max_h2 <- max(plot_data_clean$VG_Vp, na.rm = TRUE)
grid_ticks <- seq(0.1, floor(max_h2 * 10)/10, by = 0.1)

axis_x_pos <- (axis_gap_size / 2) + 0.5

grid_data <- data.frame(
  y = grid_ticks,
  xstart = axis_gap_size + 0.5,
  xend = number_of_bar + 0.5
)

y_axis_line <- data.frame(
  x = axis_x_pos,
  ymin = 0,
  ymax = max(grid_ticks) + 0.02
)

y_axis_ticks <- data.frame(
  x = axis_x_pos,
  xend = axis_x_pos - 0.4,
  y = grid_ticks
)

# 自定义学术配色
category_colors <- c(
  "Blood & Hematology"   = "#984EA3",
  "Diseases"             = "#A65628",
  "Glycemic & Metabolic" = "#FF7F00",
  "Lipids"               = "#4DAF4A",
  "Liver Function"       = "#E41A1C",
  "Other Phenotypes"     = "#888888",
  "Renal Function"       = "#377EB8"
)

# 8. 绘制与渲染
p <- ggplot(plot_data_ordered, aes(x = id, y = VG_Vp, fill = Category)) +
  # 1. 柱状图
  geom_bar(stat = "identity", width = 0.85, alpha = 0.85, show.legend = TRUE) +

  # 2. 实线网格背景
  geom_segment(data = grid_data, aes(x = xstart, xend = xend, y = y, yend = y),
               inherit.aes = FALSE, color = "gray75", linetype = "solid", size = 0.35) +

  # 3. 纵向 Y 轴实线与刻度
  geom_segment(data = y_axis_line, aes(x = x, xend = x, y = ymin, yend = ymax),
               inherit.aes = FALSE, color = "black", size = 0.5) +
  geom_segment(data = y_axis_ticks, aes(x = x, xend = xend, y = y, yend = y),
               inherit.aes = FALSE, color = "black", size = 0.4) +

  # 4. 刻度数值与 h² 标号
  geom_text(data = grid_data, aes(x = axis_x_pos - 0.7, y = y, label = sprintf("%.1f", y)),
            inherit.aes = FALSE, color = "black", size = 3.2, fontface = "bold", hjust = 1) +
  annotate("text", x = axis_x_pos, y = max(grid_ticks) + 0.05,
           label = "h^2", parse = TRUE, size = 4.2, fontface = "bold") +

  # 5. 外围表型标签
  geom_text(data = filter(plot_data_ordered, !is.na(Clean_Name)),
            aes(x = id, y = VG_Vp + 0.015, label = Clean_Name, angle = angle, hjust = hjust),
            size = 2.9, color = "black", fontface = "bold") +

  # 6. 颜色设置
  scale_fill_manual(values = category_colors, na.value = "transparent",
                    breaks = names(category_colors)) +

  # 7. 极坐标转换
  ylim(-0.15, max_h2 + 0.09) +
  coord_polar(start = 0) +

  # 8. 主题
  theme_minimal(base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),

    legend.position = c(0.5, 0.5),
    legend.direction = "vertical",
    legend.title = element_text(face = "bold", size = 11, hjust = 0.5),
    legend.text = element_text(size = 9.5),
    legend.key.size = unit(0.42, "cm"),
    legend.background = element_rect(fill = "transparent", color = NA),

    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(fill = guide_legend(title = "Phenotype Category", override.aes = list(alpha = 1)))

# 9. 保存图片
ggsave("heritability_circular_balanced.png", plot = p, width = 10, height = 10, dpi = 300)
ggsave("heritability_circular_balanced.pdf", plot = p, width = 10, height = 10)
