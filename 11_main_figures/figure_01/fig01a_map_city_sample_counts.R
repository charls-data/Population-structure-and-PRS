# Figure 1a | Map city sample counts
# City names use the first match. See the module README for known geographic ambiguities.

library(ggplot2)
library(sf)
library(dplyr)
library(stringr)
library(cowplot)

# 关闭 S2 几何引擎
sf_use_s2(FALSE)

# 1. 路径与数据读取
input_tsv_path <- "city_counts.tsv"
map_json_path  <- "cities.geojson"

city_counts <- read.table(input_tsv_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
map_sf <- st_read(map_json_path, quiet = TRUE) %>% st_transform(crs = 4326)

# 2. 映射省份与七大地理大区
map_sf <- map_sf %>%
  mutate(
    prov_code = substr(adcode, 1, 2),
    Region = case_when(
      prov_code %in% c("21", "22", "23") ~ "Northeast",         # 东北
      prov_code %in% c("11", "12", "13", "14", "15") ~ "North", # 华北
      prov_code %in% c("61", "62", "63", "64", "65") ~ "Northwest", # 西北
      prov_code %in% c("31", "32", "33", "34", "35", "36", "37") ~ "East", # 华东
      prov_code %in% c("41", "42", "43") ~ "Central",          # 华中
      prov_code %in% c("50", "51", "52", "53", "54") ~ "Southwest", # 西南
      prov_code %in% c("44", "45", "46", "71", "81", "82") ~ "South", # 华南/岭南
      TRUE ~ "Other"
    )
  )

china_outline <- st_union(st_make_valid(map_sf))

# 3. 提取城市中心坐标与匹配
get_feature_coord <- function(sf_row) {
  if ("center" %in% names(sf_row) && !is.null(sf_row$center[[1]])) {
    c_val <- sf_row$center[[1]]
    if (is.numeric(c_val) && length(c_val) >= 2) return(c(lon = c_val[1], lat = c_val[2]))
  }
  pt <- st_coordinates(st_centroid(st_geometry(sf_row)))
  return(c(lon = pt[1, 1], lat = pt[1, 2]))
}

coords_list <- lapply(seq_len(nrow(map_sf)), function(i) get_feature_coord(map_sf[i, ]))
coords_df <- as.data.frame(do.call(rbind, coords_list))

map_centroids <- data.frame(
  raw_name = map_sf$name,
  prov_code = map_sf$prov_code,
  lon = coords_df$lon,
  lat = coords_df$lat,
  stringsAsFactors = FALSE
)

find_city_coords <- function(full_city_name, centroids_df) {
  target_name <- full_city_name
  if (full_city_name == "襄樊市") target_name <- "襄阳市"
  if (full_city_name == "海东地区") target_name <- "海东市"
  if (full_city_name == "毕节地区") target_name <- "毕节市"
  if (full_city_name == "铜仁地区") target_name <- "铜仁市"
  if (full_city_name == "吐鲁番地区") target_name <- "吐鲁番市"

  clean_target <- str_remove_all(
    target_name,
    "特别行政区|壮族自治区|维吾尔自治区|回族自治区|蒙古族|藏族|苗族|彝族|壮族|布依族|侗族|白族|哈尼族|傣族|傈僳族|土家族|回族|哈萨克|自治州|自治县|地区|盟|市|县"
  )

  match_idx <- which(
    sapply(centroids_df$raw_name, function(x) {
      clean_raw <- str_remove_all(x, "市|自治州|地区|盟|特别行政区|自治县|县")
      grepl(clean_target, x, fixed = TRUE) ||
      grepl(x, clean_target, fixed = TRUE) ||
      (nchar(clean_target) >= 2 && grepl(clean_target, clean_raw, fixed = TRUE))
    })
  )

  if (length(match_idx) > 0) {
    return(data.frame(
      lon = centroids_df$lon[match_idx[1]],
      lat = centroids_df$lat[match_idx[1]],
      prov_code = centroids_df$prov_code[match_idx[1]]
    ))
  } else {
    return(data.frame(lon = NA_real_, lat = NA_real_, prov_code = NA_character_))
  }
}

geo_list <- lapply(city_counts$full_city_name, find_city_coords, centroids_df = map_centroids)
geo_df <- do.call(rbind, geo_list)

# 过滤西藏(54)、宁夏(64)、海南(46)
final_plot_df <- cbind(city_counts, geo_df) %>%
  filter(!is.na(lon) & !is.na(lat)) %>%
  filter(!prov_code %in% c("54", "64", "46"))

# 4. 配色方案
region_colors <- c(
  "Northeast" = "#E5ECF4", # 灰蓝淡影
  "North"     = "#F8F3E6", # 暖暖奶米
  "Northwest" = "#D5E3E8", # 冰风冷蓝灰
  "East"      = "#FAF0E6", # 暖浅杏香
  "Central"   = "#F1E5D1", # 淡茶棕
  "Southwest" = "#E2E9DB", # 清爽柔绿
  "South"     = "#ECEBE4"  # 灰米淡调
)

# 4.5 纯原生定义黑白全箭头指北针坐标 (正上方中间)
# 以 104°E, 51.5°N 为中心绘制黑白双色拼接的全箭头指南针
arrow_center_lon <- 104
arrow_center_lat <- 51.5

# 左半边 (白色三角形)
arrow_left <- data.frame(
  x = c(arrow_center_lon, arrow_center_lon - 0.9, arrow_center_lon),
  y = c(arrow_center_lat + 2.0, arrow_center_lat - 0.8, arrow_center_lat)
)

# 右半边 (深色三角形)
arrow_right <- data.frame(
  x = c(arrow_center_lon, arrow_center_lon + 0.9, arrow_center_lon),
  y = c(arrow_center_lat + 2.0, arrow_center_lat - 0.8, arrow_center_lat)
)

# 5. 绘制主图 (Main Map)
p_main <- ggplot() +
  # 1. 区域彩色底图
  geom_sf(data = map_sf, aes(fill = Region), color = NA, show.legend = FALSE) +
  scale_fill_manual(values = region_colors) +

  # 2. 市级界线
  geom_sf(data = map_sf, fill = NA, color = "#FFFFFF", linewidth = 0.2, alpha = 0.85) +

  # 3. 外框国境线描边
  geom_sf(data = china_outline, fill = NA, color = "#6C7A89", linewidth = 0.45) +

  # 4. 采样气泡
  geom_point(
    data = final_plot_df,
    aes(x = lon, y = lat, size = count),
    color = "#C0392B", alpha = 0.55, shape = 16
  ) +
  geom_point(
    data = final_plot_df,
    aes(x = lon, y = lat, size = count),
    color = "#7B241C", shape = 1, stroke = 0.25
  ) +

  # 5. 原生绘制黑白全箭头指北针 (位于正上方中间，保证不报错)
  geom_polygon(data = arrow_left, aes(x = x, y = y), fill = "white", color = "#2D3748", linewidth = 0.4) +
  geom_polygon(data = arrow_right, aes(x = x, y = y), fill = "#2D3748", color = "#2D3748", linewidth = 0.4) +
  annotate("text", x = arrow_center_lon, y = arrow_center_lat + 2.6, label = "N", fontface = "bold", size = 3.8, color = "#2D3748") +

  # 6. 图例与尺度设置
  scale_size_continuous(
    name = "Sample Size",
    range = c(1.5, 9.0),
    breaks = c(100, 200, 300)
  ) +

  # 7. 主图裁剪范围
  coord_sf(xlim = c(73, 135), ylim = c(17, 55), expand = FALSE) +

  # 8. 学术主题风格
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major = element_line(color = "#E2E8F0", linewidth = 0.15, linetype = "dashed"),
    panel.background = element_rect(fill = "#F8FAFC", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.border     = element_rect(color = "#2D3748", fill = NA, linewidth = 0.6),
    legend.position  = c(0.13, 0.22),
    legend.title     = element_text(face = "bold", size = 9.5, color = "#2D3748"),
    legend.text      = element_text(size = 8.5, color = "#4A5568"),
    legend.background = element_rect(fill = alpha("white", 0.85), color = "#CBD5E0", linewidth = 0.3),
    axis.title       = element_blank(),
    axis.text        = element_text(size = 8, color = "#718096")
  )

# 6. 南海诸岛附图 (Sub Map)
p_sub <- ggplot() +
  geom_sf(data = map_sf, aes(fill = Region), color = NA, show.legend = FALSE) +
  scale_fill_manual(values = region_colors) +
  geom_sf(data = china_outline, fill = NA, color = "#6C7A89", linewidth = 0.35) +
  coord_sf(xlim = c(106, 123), ylim = c(3, 23), expand = FALSE) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "#F8FAFC", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.border     = element_rect(color = "#4A5568", fill = NA, linewidth = 0.5),
    axis.text        = element_blank(),
    axis.ticks       = element_blank(),
    axis.title       = element_blank(),
    panel.grid       = element_blank(),
    plot.margin      = margin(0, 0, 0, 0, "pt")
  )

# 7. 组合主副图
final_map <- ggdraw() +
  draw_plot(p_main, 0, 0, 1, 1) +
  draw_plot(p_sub, x = 0.805, y = 0.08, width = 0.16, height = 0.25)

# 8. 导出文件
tryCatch({
  ggsave("Sample_Distribution_Publication_Map.pdf", plot = final_map, width = 8, height = 6, device = cairo_pdf)
}, error = function(e) {
  ggsave("Sample_Distribution_Publication_Map.pdf", plot = final_map, width = 8, height = 6)
})

ggsave("Sample_Distribution_Publication_Map.png", plot = final_map, width = 8, height = 6, dpi = 300)

cat(" 搞定！已改用 ggplot2 纯原生多边形绘制标准的左白右黑全箭头指北针，保证绝对不报错。\n")
