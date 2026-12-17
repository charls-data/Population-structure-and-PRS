# Figure 3acd | Map regional standardized scores

# 加载必要的包
library(ggplot2)
library(dplyr)
library(sf)
library(patchwork)   # 用于组合主图与南海小图

# 全局设置与数据加载

# 1. 加载中国省份地图数据
china <- st_read("provinces.geojson")

# 2. 定义省份到大区的映射表
REGION_MAP <- data.frame(
  Province = c("安徽省", "北京市", "重庆市", "福建省", "广东省", "甘肃省",
               "广西壮族自治区", "贵州省", "河北省", "河南省", "黑龙江省", "湖北省",
               "湖南省", "吉林省", "江苏省", "江西省", "辽宁省", "内蒙古自治区",
               "青海省", "陕西省", "四川省", "山东省", "上海市", "山西省",
               "天津市", "新疆维吾尔自治区", "云南省", "浙江省", "台湾省", "海南省",
               "香港特别行政区", "澳门特别行政区", "西藏自治区", "宁夏回族自治区"),
  Region = c("华东", "华北", "西南", "华东", "岭南", "西北",
             "岭南", "西南", "华北", "华中", "东北", "华中",
             "华中", "东北", "华东", "华东", "东北", "华北",
             "西北", "西北", "西南", "华东", "华东", "华北",
             "华北", "西北", "西南", "华东", "华东", "岭南",
             "华南", "华南", "西北", "西北")
)

# 3. 定义输入文件列表（当前目录下的 zmean 文件）
input_files <- c(
  "region_v2_prs_zmean_alt.txt",
  "region_v2_prs_zmean_ast.txt",
  "region_v2_prs_zmean_gout.txt",
  "region_v2_prs_zmean_hdl.txt",
  "region_v2_prs_zmean_hypertension.txt",
  "region_v2_prs_zmean_ldl.txt",
  "region_v2_prs_zmean_t2d.txt",
  "region_v2_prs_zmean_tbil.txt",
  "region_v2_prs_zmean_tc.txt",
  "region_v2_prs_zmean_ua.txt",
  "region_v2_prs_zmean_wbc.txt"
)

# 循环处理数据与绘图

for (input_file in input_files) {

  print(paste("正在处理文件:", input_file))

# Step 1: 解析文件名，生成特征名
  base_name <- gsub("\\.txt$", "", input_file)
  trait_name <- gsub("^region_v2_prs_zmean_", "", base_name)
  output_pdf <- paste0("china_region_", trait_name, "_PRS_zmean.pdf")

# Step 2: 读取并处理数据
  if (!file.exists(input_file)) {
    warning(paste("文件未找到，跳过:", input_file))
    next
  }

  data <- read.table(
    input_file,
    header = FALSE,
    sep = "\t",
    col.names = c("Region", "Mean_Z")
  )

  # 合并数据
  china_with_region <- merge(china, REGION_MAP, by.x = "name", by.y = "Province", all.x = TRUE)
  china_data <- merge(china_with_region, data, by = "Region", all.x = TRUE)

  # 确保分数为数值型
  china_data$Mean_Z <- as.numeric(china_data$Mean_Z)

  # 特殊省份填色处理
  special_provinces <- c("新疆维吾尔自治区", "西藏自治区", "宁夏回族自治区", "海南省", "台湾省")
  # special_provinces <- c("西藏自治区", "宁夏回族自治区", "海南省", "台湾省")
  china_data$Mean_Z[china_data$name %in% special_provinces] <- NA

  plot_title <- paste0(trait_name, " PRS Distribution in Different Regions of China")

# Step 3: 绘制主图 (包含大陆与主要岛屿)
  p_main <- ggplot(data = china_data) +
    geom_sf(aes(fill = Mean_Z),
            color = "gray70",
            linewidth = 0.15) +
    scale_fill_gradientn(
      colors = c("#FFFFCC", "#FED976", "#FEB24C", "#FD8D3C", "#E31A1C", "#B10026"),
      na.value = "#E0E0E0",
      limits = c(
        min(china_data$Mean_Z, na.rm = TRUE),
        max(china_data$Mean_Z, na.rm = TRUE)
      )
    ) +
    coord_sf(xlim = c(73, 136), ylim = c(18, 54), expand = FALSE, datum = NA) +
    labs(title = plot_title, fill = "Mean standardized PRS") +
    theme_void() +
    theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5, vjust = 1),
    legend.position = c(0.12, 0.18),
    legend.direction = "vertical",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.margin = margin(t = 10, r = 0, b = 20, l = 0, unit = "pt")
   ) +
  guides(fill = guide_colorbar(
  title.position = "top",
  title.hjust = 0.5,
  barwidth = 1.1,
  barheight = 6
))

# Step 4: 绘制右下角南海诸岛小图
  p_sub <- ggplot(data = china_data) +
    geom_sf(aes(fill = Mean_Z),
            color = "gray70",
            linewidth = 0.1) +
    scale_fill_gradientn(
      colors = c("#FFFFCC", "#FED976", "#FEB24C", "#FD8D3C", "#E31A1C", "#B10026"),
      na.value = "#E0E0E0",
      limits = c(
        min(china_data$Mean_Z, na.rm = TRUE),
        max(china_data$Mean_Z, na.rm = TRUE)
      )
    ) +
    coord_sf(xlim = c(105, 123), ylim = c(3, 23), expand = FALSE, datum = NA) +
    theme_void() +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "gray60", fill = NA, linewidth = 0.5),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(0, 0, 0, 0)
    )

# Step 5: 组合主图与小图（通过负数控制继续下移）
  p_final <- p_main +
    inset_element(
      p_sub,
      left = 0.81,
      bottom = -0.04,   # 小图下移位置
      right = 1.00,
      top = 0.28,       # 小图高度比例
      align_to = "full",
      clip = FALSE
    )

# Step 6: 保存文件
  ggsave(output_pdf, plot = p_final, width = 8, height = 7, dpi = 300)

  print(paste("已完成，结果已保存至:", output_pdf))
}

print("所有文件处理完毕。")
