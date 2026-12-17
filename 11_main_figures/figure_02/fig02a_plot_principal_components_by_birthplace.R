# Figure 2a | Plot principal components by birthplace

library(ggplot2)
library(dplyr)

# 1. 读取并清理数据
pca_data <- read.table("population_plot.eigenvec", header=FALSE, stringsAsFactors=FALSE)
colnames(pca_data) <- c("FID", "IID", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10")

phenotype_data <- read.csv("cohort_metadata.csv", header=TRUE, stringsAsFactors=FALSE, fileEncoding="UTF-8")

# 处理方言，选择所需列
phenotype_data <- phenotype_data %>%
  mutate(dialect = sub("[-(].*", "", dialect)) %>%
  select(sample_name, ethnicity, birthprov, dialect)

# 合并数据
merged_data <- merge(pca_data, phenotype_data, by.x="IID", by.y="sample_name")
colnames(merged_data) <- make.names(colnames(merged_data), unique=TRUE)

# 数据清洗与拼音映射
# 建立省份到英文/拼音的映射表（严格区分山西 Shanxi 和 陕西 Shaanxi）
province_mapping <- c(
  "黑龙江省" = "Heilongjiang", "吉林省" = "Jilin", "辽宁省" = "Liaoning",
  "北京市" = "Beijing", "天津市" = "Tianjin", "河北省" = "Hebei",
  "山西省" = "Shanxi", "内蒙古自治区" = "Inner Mongolia",
  "陕西省" = "Shaanxi", "宁夏回族自治区" = "Ningxia", "甘肃省" = "Gansu", "青海省" = "Qinghai",
  "上海市" = "Shanghai", "江苏省" = "Jiangsu", "浙江省" = "Zhejiang", "安徽省" = "Anhui",
  "福建省" = "Fujian", "江西省" = "Jiangxi", "山东省" = "Shandong",
  "河南省" = "Henan", "湖北省" = "Hubei", "湖南省" = "Hunan",
  "广东省" = "Guangdong", "广西壮族自治区" = "Guangxi", "海南省" = "Hainan",
  "重庆市" = "Chongqing", "四川省" = "Sichuan", "贵州省" = "Guizhou", "云南省" = "Yunnan",
  "西藏自治区" = "Tibet", "新疆维吾尔自治区" = "Xinjiang", "中国大陆以外" = "Outside Mainland"
)

ethnicity_mapping <- c(
  "汉族" = "Han", "回族" = "Hui", "土家族" = "Tujia", "壮族" = "Zhuang",
  "彝族" = "Yi", "满族" = "Manchu", "维吾尔族" = "Uyghur", "苗族" = "Miao", "藏族" = "zang",
  "蒙古族" = "Mongol", "其他少数民族" = "Other Minorities"
)

# 转换名称，并剔除无效值、空值、NA值
merged_data <- merged_data %>%
  mutate(
    birthprov = province_mapping[birthprov],
    ethnicity = ifelse(ethnicity %in% names(ethnicity_mapping), ethnicity_mapping[ethnicity], ethnicity)
  ) %>%
  filter(!is.na(birthprov) & birthprov != "" & birthprov != "NA") %>%
  filter(!is.na(ethnicity) & ethnicity != "" & ethnicity != "NA")

# 颜色与形状基础配置
# 重新定义转换后的英文省份颜色映射
province_colors <- c (
  "Heilongjiang" = "#1E90FF", "Jilin" = "#20B2AA", "Liaoning" = "#00CED1",
  "Beijing" = "#3CB371", "Tianjin" = "#32CD32", "Hebei" = "#9ACD32", "Shanxi" = "#ADFF2F", "Inner Mongolia" = "#98FB98",
  "Shaanxi" = "#9AFF9A", "Ningxia" = "#90EE90", "Gansu" = "#7CFC00", "Qinghai" = "#7FFF00",
  "Shanghai" = "#DAA520", "Jiangsu" = "#D4A017", "Zhejiang" = "#C68E17", "Anhui" = "#B8860B", "Fujian" = "#CD853F",
  "Jiangxi" = "#F4A460", "Shandong" = "#FFA500",
  "Henan" = "#FF8C00", "Hubei" = "#FF4500", "Hunan" = "#FF6347",
  "Guangdong" = "#FF4040", "Guangxi" = "#FF3030", "Hainan" = "#FF1A1A",
  "Chongqing" = "#DC143C", "Sichuan" = "#C71585", "Guizhou" = "#B22222", "Yunnan" = "#8B0000",
  "Tibet" = "#800000", "Xinjiang" = "#6A5ACD", "Outside Mainland" = "#D3D3D3"
)

unique_ethnicities <- unique(merged_data$ethnicity)
shape_values <- 0:(length(unique_ethnicities) - 1)
names(shape_values) <- unique_ethnicities

# 绘图逻辑

### 1. PCA Plot by Ethnicity
pca_plot_ethnicity <- ggplot(merged_data, aes(x=PC2, y=PC1, color = ethnicity, shape= ethnicity)) +
  geom_point(size = 1.5, stroke = 0.8) +
  labs(title ="PCA Plot by Ethnicity", x="Principal Component 2", y="Principal Component 1") +
  theme_minimal() +
  scale_shape_manual(values = shape_values)

pdf("pca_by_Ethnicity21_h.pdf", width=12, height=9)
print(pca_plot_ethnicity)
dev.off()

### 2. PCA Plot by Province (核心修改图)
pca_plot_province <- ggplot(merged_data, aes(x=PC2, y=PC1, color = birthprov, shape= ethnicity)) +
  geom_point(size = 1.5, stroke = 0.8) +
  labs(title ="PCA Plot by Province", x="Principal Component 2", y="Principal Component 1", color = "Birth Province", shape = "Ethnicity") +
  theme_minimal() +
  scale_color_manual(values = province_colors, na.value ="#D3D3D3") +
  scale_shape_manual(values = shape_values) +
  theme(
    legend.title = element_text(size=8, face="bold"),
    legend.text = element_text(size=6),
    legend.key.size = unit(0.5, "cm"),
    legend.box = "horizontal",                      # 让省份和民族两个图例横向并排，防止纵向拉得太长
    legend.position = "right"
  ) +
  # 限制图例每列展示的数量（比如省份最多一列排20个，超出换列），并放大图例图标
  guides(
    color = guide_legend(ncol = 2, override.aes = list(size = 1.5)),
    shape = guide_legend(ncol = 1, override.aes = list(size = 1.5))
  )

pdf("pca_by_Province21_h.pdf", width=12, height=9)
print(pca_plot_province)
dev.off()

### 3. PCA Plot by Dialect
# 如果方言也含中文，可以在这步前类似地过滤或转换，这里仅保持英文清洗逻辑
pca_plot_dialect <- ggplot(merged_data %>% filter(!is.na(dialect) & dialect != ""), aes(x=PC2, y=PC1, color = dialect, shape= ethnicity)) +
  geom_point(size = 1.5, stroke = 0.8) +
  labs(title ="PCA Plot by Dialect", x="Principal Component 2", y="Principal Component 1") +
  theme_minimal() +
  scale_shape_manual(values = shape_values)

pdf("pca_by_dialect21_h.pdf", width=12, height=9)
print(pca_plot_dialect)
dev.off()
png("pca_by_dialect21_h.png", width=12, height=9,unit="in", res=300)
print(pca_plot_dialect)
dev.off()
