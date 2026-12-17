# Tabulate city sample counts

library(dplyr)
library(stringr)

# 1. 文件路径设置
sample_csv_path <- "cohort_metadata.csv"
output_tsv_path <- "city_counts.tsv"

# 2. 读取与清洗样本数据
message("--> 正在读取 sample_info.csv...")
sample_df <- read.csv(sample_csv_path, stringsAsFactors = FALSE)

# 清洗省市文本
df_clean <- sample_df %>%
  select(birthprov, birthcity) %>%
  filter(!is.na(birthprov) & birthprov != "" & birthprov != "中国大陆以外") %>%
  mutate(
    birthprov = str_trim(birthprov),
    birthcity = str_trim(birthcity)
  )

# 处理直辖市与缺省城市逻辑
df_clean <- df_clean %>%
  mutate(
    full_city_name = case_when(
      birthprov %in% c("北京市", "上海市", "天津市", "重庆市") ~ birthprov,
      birthcity == "市辖区" | birthcity == "" | is.na(birthcity) ~ NA_character_,
      TRUE ~ birthcity
    )
  ) %>%
  filter(!is.na(full_city_name))

# 3. 统计省市样本数并输出
city_counts <- df_clean %>%
  group_by(birthprov, full_city_name) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count))

# 保存为 TSV 文件 (方便下载并在本地读取)
write.table(city_counts, file = output_tsv_path, sep = "\t", row.names = FALSE, quote = FALSE)

message(paste0(" 统计完成！已导出：", output_tsv_path))
message(paste0("共有 ", nrow(city_counts), " 个有效城市/节点。"))
