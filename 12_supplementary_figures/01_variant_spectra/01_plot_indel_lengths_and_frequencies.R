# Plot indel length frequencies

library(ggplot2)
library(dplyr)
library(scales)

# 1. 数据准备
# 假设文件名仍为 v4_ 前缀，如果文件名不同请修改
df_indel_raw <- read.table("v3_indellength_summary_final.txt", header=TRUE, sep="\t")
df_freq_raw <- read.table("v3_freq_summary_final.txt", header=TRUE, sep="\t")

# 2. Figure A: Indel 长度分布 (独立保存)
# 核心修改：强制过滤 0 位数据，让 X 轴在 -1 到 1 之间断开
cat("正在生成 Figure A (Indel 长度分布)...\n")

df_indel_plot <- df_indel_raw %>%
  filter(Length != 0) %>% # --- 核心：强制不画 0 位 ---
  group_by(Region) %>%
  mutate(Proportion = count / sum(count)) %>%
  ungroup()

df_indel_plot$Region <- factor(df_indel_plot$Region, levels = c("Coding", "Noncoding"))

p1 <- ggplot(df_indel_plot, aes(x = Length, y = Proportion, fill = Region)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.8) +
  scale_fill_manual(values = c("Coding" = "#E15759", "Noncoding" = "#4E79A7")) +
  # 坐标轴显式跳过 0
  scale_x_continuous(breaks = c(seq(-20, -5, 5), -1, 1, seq(5, 20, 5))) +
  theme_classic() +
  labs(title = "Indel Length Distribution", x = "Length of indels (bp)", y = "Proportion") +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 11),
    legend.background = element_rect(fill = alpha("white", 0.5)),
    plot.title = element_text(face = "bold", size = 15),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(size = 13)
  )

ggsave("Figure_A_Indel_Length.pdf", p1, width = 10, height = 6)
ggsave("Figure_A_Indel_Length.png", p1, width = 10, height = 6, dpi = 300)

# 3. Figure B: 变异频率分布 (左右排布 + 量级对齐)
# 核心修改：将上下 4 分面改为左右 2 分面，SNP(M) 和 INDEL(K) 并排画
cat("正在生成 Figure B (变异频率分布)...\n")

# 关键预处理：根据 Type 分别缩放数值
df_freq_plot <- df_freq_raw %>%
  mutate(count_scaled = ifelse(Type == "SNP", count / 1e6, count / 1e3)) %>%
  # 修改图例标签，直接体现单位
  mutate(Type_Label = ifelse(Type == "SNP", "SNPs (x1M)", "INDELs (x1K)"))

# 因子排序
df_freq_plot$Freq_Group <- factor(df_freq_plot$Freq_Group,
                                 levels = c("AC = 1", "AC = 2", "AF <= 0.1%", "AF 0.1% - 1%", "AF 1% - 5%", "AF > 5%"))
df_freq_plot$Region <- factor(df_freq_plot$Region, levels = c("Coding", "Noncoding"))
df_freq_plot$Type_Label <- factor(df_freq_plot$Type_Label, levels = c("SNPs (x1M)", "INDELs (x1K)"))

p2 <- ggplot(df_freq_plot, aes(x = Freq_Group, y = count_scaled, fill = Type_Label)) +
# 使用 position_dodge 让 SNP 和 INDEL 在同一个 Region 内并排
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
# 左右排布：只有一列 Region，左右分面
  facet_wrap(~ Region, scales = "free_y") +
  scale_fill_manual(values = c("SNPs (x1M)" = "#1B9E77", "INDELs (x1K)" = "#56B4E9")) + # 颜色参考 image_c6e55f
  theme_classic() +
  labs(title = "Variant Frequency Distribution",
       x = "Non-reference Allele Frequency",
       y = "Number of Variants",
       fill = "") +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    strip.text = element_text(face = "bold", size = 14), # 放大 Coding/Noncoding 标题
    plot.title = element_text(face = "bold", size = 15),
    panel.spacing = unit(2, "lines"), # 增加左右图之间的间距
    axis.line = element_line(size = 0.8)
  )

ggsave("Figure_B_Variant_Frequency.pdf", p2, width = 12, height = 7)
ggsave("Figure_B_Variant_Frequency.png", p2, width = 12, height = 7, dpi = 300)

cat(" 绘图完成！\n")
cat("1. Figure_A_Indel_Length (过滤0位，专业横轴)\n")
cat("2. Figure_B_Variant_Frequency (左右排列，SNP和INDEL并排，单位M/K已对齐)\n")
