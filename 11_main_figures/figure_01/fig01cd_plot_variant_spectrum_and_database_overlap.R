# Figure 1cd | Plot variant spectrum and database overlap

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(scales)

# 读取本地TSV（已预先将ChinaHEART修改为CHARLS）
df <- read.table("summary.tsv",
                 header = TRUE, sep = "\t", check.names = FALSE)

# Band 顺序与显示标签
band_order <- c("AC=1", "AC=2", "AC>2_AF<=0.1%", "AF_0.1%-1%", "AF_1%-5%", "AF>5%")
band_labels <- c(
  "AC=1"            = "AC=1",
  "AC=2"            = "AC=2",
  "AC>2_AF<=0.1%"   = "AF\u22640.1%",
  "AF_0.1%-1%"      = "AF 0.1%-1%",
  "AF_1%-5%"        = "AF 1%-5%",
  "AF>5%"           = "AF>5%"
)

df <- df %>%
  mutate(Band = factor(Band, levels = band_order),
         Band_label = factor(band_labels[Band], levels = band_labels))

# 图 C  ──  Coding / Noncoding 分组柱状图
snp_label   <- "SNPs (\u00d71M)"
indel_label <- "INDELs (\u00d7100K)"
bar_colors  <- c("#1e5c38", "#7ec8e3")
names(bar_colors) <- c(snp_label, indel_label)

make_panel_data <- function(snp_col, indel_col) {
  tmp <- df[, c("Band_label", snp_col, indel_col)]
  tmp[[snp_label]]   <- tmp[[snp_col]]   / 1e6
  tmp[[indel_label]] <- tmp[[indel_col]] / 1e5
  tmp <- tmp[, c("Band_label", snp_label, indel_label)]
  pivot_longer(tmp, -Band_label, names_to = "Type", values_to = "Count") %>%
    mutate(Type = factor(Type, levels = names(bar_colors)))
}

coding_data    <- make_panel_data("codingSNP",     "codingINDEL")
noncoding_data <- make_panel_data("non-codingSNP", "non-codingINDEL")

make_figC <- function(dat, title_text) {
  ggplot(dat, aes(x = Band_label, y = Count, fill = Type)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.68) +
    scale_fill_manual(values = bar_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = title_text,
         x = "Non-reference Allele Frequency",
         y = "Number of variants",
         fill = NULL) +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x     = element_text(angle = 40, hjust = 1, size = 10),
      axis.title      = element_text(size = 11),
      legend.position = "top",
      legend.text     = element_text(size = 10),
      axis.line       = element_line(linewidth = 0.5)
    )
}

p_coding    <- make_figC(coding_data,    "Coding")
p_noncoding <- make_figC(noncoding_data, "Noncoding")

ggsave("figC_coding.png",
       p_coding,    width = 4, height = 5, dpi = 300)
ggsave("figC_noncoding.png",
       p_noncoding, width = 4, height = 5, dpi = 300)

ggsave("figC_coding.pdf",
       p_coding, width = 4, height = 5)
ggsave("figC_noncoding.pdf",
       p_noncoding, width = 4, height = 5)

message(" 图C 已保存（figC_coding.png / figC_noncoding.png）")

# 图 D  ──  水平堆叠柱状图：数据库重叠情况

# 识别所有 CHARLS* 列，统计除 CHARLS 自身以外的数据库数
overlap_cols <- colnames(df)[grepl("^CHARLS", colnames(df))]

count_other_dbs <- function(col_name) {
  parts <- strsplit(col_name, "&")[[1]]
  sum(parts != "CHARLS")
}
db_counts <- setNames(sapply(overlap_cols, count_other_dbs), overlap_cols)

# 将各列按 n_dbs 聚合
db_levels <- c("Known in 5 DBs", "Known in 4 DBs", "Known in 3 DBs",
               "Known in 2 DBs", "Known in 1 DB",  "Novel (0 DBs)")

overlap_data <- df %>%
  select(Band, Band_label, all_of(overlap_cols)) %>%
  pivot_longer(cols = all_of(overlap_cols),
               names_to  = "Overlap_col",
               values_to = "Count") %>%
  mutate(
    n_dbs = db_counts[Overlap_col],
    DB_group = case_when(
      n_dbs == 0 ~ "Novel (0 DBs)",
      n_dbs == 1 ~ "Known in 1 DB",
      n_dbs == 2 ~ "Known in 2 DBs",
      n_dbs == 3 ~ "Known in 3 DBs",
      n_dbs == 4 ~ "Known in 4 DBs",
      n_dbs == 5 ~ "Known in 5 DBs"
    )
  ) %>%
  group_by(Band, Band_label, n_dbs, DB_group) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  mutate(
    DB_group  = factor(DB_group,  levels = db_levels),
    Count_M   = Count / 1e6
  )

# Novel % 标注（放在每行条形右端）
novel_ann <- overlap_data %>%
  group_by(Band, Band_label) %>%
  summarise(
    Total_M   = sum(Count_M),
    Novel_M   = sum(Count_M[n_dbs == 0]),
    Novel_pct = Novel_M / Total_M * 100,
    .groups   = "drop"
  )

# Y 轴：AC=1 在顶部 → 反转显示
y_order <- rev(levels(df$Band_label))

# 颜色（Novel 浅蓝 → 5 DBs 深红）
overlap_colors <- c(
  "Novel (0 DBs)"  = "#aed6f1",
  "Known in 1 DB"  = "#fef08a",
  "Known in 2 DBs" = "#fbbf24",
  "Known in 3 DBs" = "#f97316",
  "Known in 4 DBs" = "#dc2626",
  "Known in 5 DBs" = "#7f1d1d"
)

p_d <- ggplot(overlap_data,
              aes(x    = Count_M,
                  y    = factor(Band_label, levels = y_order),
                  fill = DB_group)) +
  geom_col(width = 0.7) +
  # Novel % 标注（出现在总条形末端右侧）
  geom_text(data = novel_ann,
            aes(x     = Total_M,
                y     = factor(Band_label, levels = y_order),
                label = sprintf("%.2f%%", Novel_pct)),
            inherit.aes = FALSE,
            hjust = -0.1, size = 3.2, color = "grey30") +
  scale_fill_manual(values = overlap_colors,
                    breaks = db_levels,
                    guide  = guide_legend(reverse = FALSE)) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.12)),
    labels = label_number(suffix = "M", accuracy = 1)
  ) +
  labs(
    x       = "Number of Variants (\u00d71M)",
    y       = NULL,
    fill    = "Database Overlap",
    caption = "Note: Databases include dbSNP, 1KGP, gnomAD, ChinaMAP, and WBBC."
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y     = element_text(size = 11),
    axis.title.x    = element_text(size = 11),
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 10),
    legend.text     = element_text(size = 9),
    plot.caption    = element_text(size = 8, color = "grey50"),
    axis.line       = element_line(linewidth = 0.5)
  )

ggsave("figD_db_overlap.png",
       p_d, width = 9, height = 5, dpi = 300)
ggsave("figD_db_overlap.pdf",
       p_d, width = 9, height = 5)
message(" 图D 已保存（figD_db_overlap.png）")
