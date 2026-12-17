# Plot genomic inflation

library(data.table)
library(ggplot2)
library(dplyr)
library(stringr)
library(cowplot)

# 1. 数据加载与清洗去重区
input_file  <- "gwas_lambda_summary.csv"
output_pdf  <- "GWAS_Lambda_Summary_Barplot.pdf"

if (!file.exists(input_file)) {
  stop(sprintf("Error: Cannot find the input file '%s' in the current directory.", input_file))
}

cat("Loading and cleaning GWAS lambda summary data...\n")

lambda_data <- fread(input_file, stringsAsFactors = FALSE) %>%
  # 提取 file 列中 withpca. 和 .glm 之间的核心表型字段
  mutate(
    raw_pheno = str_match(file, "withpca\\.(.*?)\\.glm")[, 2],
    clean_pheno = gsub("^bl_", "", raw_pheno),
    clean_pheno = gsub("_[hl]$", "", clean_pheno),
    clean_pheno = toupper(clean_pheno) # 统一转大写以确保精准匹配
  ) %>%
  # 根据去重后的核心表型名称，只保留首次出现的记录（避免同表型重复画柱子）
  distinct(clean_pheno, .keep_all = TRUE)

# 2. 纯英文学术医学术语对照字典 (Journal-Ready)
pheno_dict <- c(
  # Chronic Diseases (CHARLS Standard Mappings)
  "CDISEASE_1"  = "Hypertension",
  "CDISEASE_2"  = "Dyslipidemia",
  "CDISEASE_3"  = "Diabetes Mellitus",
  "CDISEASE_4"  = "Malignant Neoplasm",
  "CDISEASE_5"  = "Chronic Lung Disease (COPD)",
  "CDISEASE_6"  = "Liver Disease",
  "CDISEASE_7"  = "Heart Disease",
  "CDISEASE_8"  = "Stroke",
  "CDISEASE_9"  = "Kidney Disease",
  "CDISEASE_10" = "Stomach/Digestive Disease",
  "CDISEASE_11" = "Emotional/Psychiatric Disease",
  "CDISEASE_12" = "Arthritis/Rheumatism",
  "CDISEASE_13" = "Hematological Disease",
  "CDISEASE_14" = "ADL Disability",
  "CDISEASE_15" = "Memory Impairment",
  "CDISEASE_16" = "Cognitive Decline",

  # Blood & Quantitative Metrics
  "CHO"         = "Total Cholesterol",
  "TG"          = "Triglycerides",
  "HDL"         = "HDL Cholesterol",
  "LDL"         = "LDL Cholesterol",
  "CREA"        = "Creatinine",
  "BUN"         = "Blood Urea Nitrogen",
  "HGB"         = "Hemoglobin",
  "GLU"         = "Fasting Glucose",
  "CYSC"        = "Cystatin C",
  "UA"          = "Uric Acid",
  "DIABETES"    = "Clinical Diabetes"
)

# 3. 标签映射与顺序锁定
lambda_data <- lambda_data %>%
  mutate(
    # 字典中存在的字段自动翻译为标准英文，不存在的则保留清晰化后的英文大写缩写
    final_label = ifelse(clean_pheno %in% names(pheno_dict), pheno_dict[clean_pheno], clean_pheno),
    # 严格锁死原始文件的“从左往右”相对顺序（对应条形图里从上到下的渲染顺序）
    final_label = factor(final_label, levels = rev(final_label))
  )

# 4. 绘制符合顶级期刊标准的横向条形图
cat("Generating publication-quality plot...\n")

lambda_plot <- ggplot(lambda_data, aes(x = lambda, y = final_label, fill = type)) +
  # 优化柱子宽度 (width=0.6) 带来呼吸感，黑色细边框确保打印分辨率下的锐利度
  geom_bar(stat = "identity", width = 0.6, color = "black", size = 0.15, alpha = 0.9) +
  # 添加基因组膨胀系数理论参考线 Lambda = 1
  geom_vline(xintercept = 1, color = "#D95F02", linetype = "dashed", size = 0.6) +
  # Nature Publishing Group (NPG) 经典学术期刊调色盘
  scale_fill_manual(values = c(
    "Continuous (Blood metrics)" = "#3C5488FF",
    "Binary (Phenotypes)"        = "#4DBBD5FF",
    "Binary (Disease status)"    = "#E64B35FF"
  )) +
  # 去除 Y 轴柱子与标签间的尴尬留白，右侧预留 5% 呼吸空间
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = expression(paste("Genomic Inflation Factor (", lambda, ")")),
    y = "Phenotypes / Traits",
    fill = "Trait Category"
  ) +
  # 切换为 cowplot 学术主题，自动处理半框线和标准文字比例
  theme_cowplot(font_size = 10) +
  theme(
    axis.line          = element_line(color = "black", size = 0.4),
    axis.ticks         = element_line(color = "black", size = 0.4),
    axis.text.y        = element_text(size = 9, color = "black", hjust = 1),
    axis.text.x        = element_text(size = 9, color = "black"),
    axis.title         = element_text(size = 10, face = "bold"),
    # Vertical grid for the inflation factor
    panel.grid.major.x = element_line(color = "#EAEAEA", size = 0.3),
    legend.position    = "top",
    legend.justification = "left",
    legend.title       = element_text(size = 9, face = "bold"),
    legend.text        = element_text(size = 8.5),
    plot.margin        = margin(15, 15, 15, 15)
  )

# 5. 高分辨率矢量 PDF 导出
ggsave(output_pdf, plot = lambda_plot, width = 11, height = 14, device = "pdf")

cat(sprintf("Success! Standard publication-style PDF saved to: %s\n", output_pdf))
