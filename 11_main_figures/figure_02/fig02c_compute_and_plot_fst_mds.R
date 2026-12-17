# Figure 2c | Compute and plot FST MDS

# 加载必要的库
library(data.table)
library(ggplot2)
library(ggrepel)
library(reshape2)

# 1. 数据读取与清理
# 读取 PLINK2 输出文件
fst_res <- fread("CHARLS_Han_Fst_Result.fst.summary")

# 统一列名（适配文件表头）
setnames(fst_res, c("#POP1", "POP2", "HUDSON_FST"), c("ID1", "ID2", "FST"), skip_absent=TRUE)

# 2. 构建完整的 Fst 距离矩阵 (fst_mat)
# 定义所有人群的排序
han_pops <- c("North", "Southwest", "Central", "East", "Lingnan")
##ref_pops <- c("JPT", "KHV", "PJL", "CEU")
ref_pops <- c("JPT", "KHV")
all_ordered_pops <- c(han_pops, ref_pops)

# 筛选当前数据中实际存在的人群
present_pops <- unique(c(fst_res$ID1, fst_res$ID2))
final_order <- all_ordered_pops[all_ordered_pops %in% present_pops]

# 初始化矩阵
fst_mat <- matrix(0, nrow=length(final_order), ncol=length(final_order),
                  dimnames=list(final_order, final_order))

# 填充矩阵
for(i in 1:nrow(fst_res)){
  p1 <- as.character(fst_res$ID1[i])
  p2 <- as.character(fst_res$ID2[i])

  if(p1 %in% final_order && p2 %in% final_order){
    val <- max(0, fst_res$FST[i]) # Fst 负值按 0 处理
    fst_mat[p1, p2] <- val
    fst_mat[p2, p1] <- val
  }
}

# 3. 执行 MDS 分析 (Multidimensional Scaling)
# 将 Fst 矩阵转换为距离对象并运行 MDS
mds_res <- cmdscale(as.dist(fst_mat), k = 2)
mds_df <- as.data.frame(mds_res)
colnames(mds_df) <- c("Dim1", "Dim2")
mds_df$Dim1 <- -mds_df$Dim1
mds_df$Dim2 <- -mds_df$Dim2

mds_df$Population <- rownames(mds_df)

# 为人群分类标签（用于上色）
mds_df$Group <- ifelse(mds_df$Population %in% han_pops, "CHARLS_Han", "1kGP_Ref")

# 4. 绘图与保存
p_mds <- ggplot(mds_df, aes(x = Dim1, y = Dim2, color = Group, label = Population)) +
  geom_point(size = 4, alpha = 0.8) +
  # 使用 ggrepel 自动调整标签位置，避免重叠
  geom_text_repel(
    box.padding = 0.5,
    segment.color = 'grey50',
    fontface = "bold",
    size = 4,
    show.legend = FALSE
  ) +
  # 设定颜色：红色代表研究样本，蓝色代表全球参考样本
  scale_color_manual(values = c("CHARLS_Han" = "#e41a1c", "1kGP_Ref" = "#377eb8")) +
  labs(
    title = "MDS Plot based on Pairwise Fst Distances",
    subtitle = "Dimensionality reduction of Hudson Fst Matrix",
    x = "MDS Coordinate 1",
    y = "MDS Coordinate 2"
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold")
  )

# 保存为 PDF 和 PNG
ggsave("Fst_MDS_Final.pdf", p_mds, width = 8, height = 6)
ggsave("Fst_MDS_Final.png", p_mds, width = 8, height = 6, dpi = 300)

message("Success: MDS plot generated and saved.")
