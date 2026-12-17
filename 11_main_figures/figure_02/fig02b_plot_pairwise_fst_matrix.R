# Figure 2b | Plot pairwise FST matrix

library(data.table)
library(ggplot2)
library(reshape2)

# 1. 读取并对齐列名
fst_res <- fread("CHARLS_Han_Fst_Result.fst.summary")
setnames(fst_res, c("#POP1", "POP2", "HUDSON_FST"), c("ID1", "ID2", "FST"), skip_absent=TRUE)

# 2. 定义严格排序 (从北到南)
han_pops <- c("North", "Southwest","Central", "East", "Lingnan")
ref_pops <- c("JPT", "KHV", "CDX", "PJL", "CEU")
all_ordered_pops <- c(han_pops, ref_pops)

present_pops <- unique(c(fst_res$ID1, fst_res$ID2))
final_order <- all_ordered_pops[all_ordered_pops %in% present_pops]

# 3. 构建完整对称矩阵
fst_mat <- matrix(NA, nrow=length(final_order), ncol=length(final_order),
                  dimnames=list(final_order, final_order))

for(i in 1:nrow(fst_res)){
  p1 <- as.character(fst_res$ID1[i])
  p2 <- as.character(fst_res$ID2[i])
  if(p1 %in% final_order && p2 %in% final_order){
    val <- max(0, fst_res$FST[i])
    fst_mat[p1, p2] <- val; fst_mat[p2, p1] <- val
  }
}

melted_full <- reshape2::melt(fst_mat, na.rm = TRUE)

# 获取 Var1 和 Var2 在标准排序中的位置索引
melted_full$Var1_idx <- match(melted_full$Var1, final_order)
melted_full$Var2_idx <- match(melted_full$Var2, final_order)

# 【核心1：去除对角线及右上角】
melted_lower <- melted_full[melted_full$Var2_idx > melted_full$Var1_idx, ]

# 5. 绘图
p <- ggplot(melted_lower, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", size = 0.5) +

  scale_fill_gradientn(
    colors = c(
      "#4A74B4",  # 0.00 附近的饱满冷蓝色
      "#A2C6E4",  # 浅蓝过渡色
      "#F7F7BD",
      "#FDBA6B",  # 柔和明亮的橙色
      "#E25636",  # 砖红过渡色
      "#A51A1A"   # 0.15 附近浓郁的深红/深赭石色
    ),
    name = expression(F[ST])
  ) +

  geom_text(aes(label = sprintf("%.4f", value)), size = 3, color = "black") + # 保持数字清晰

  # 【核心2：死锁坐标轴】
  scale_x_discrete(limits = final_order[-length(final_order)], expand = c(0,0)) +
  scale_y_discrete(limits = rev(final_order[-1]), expand = c(0,0)) +

  labs(title = "Pairwise Fst Matrix", x = "", y = "") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(face = "bold", size = 10),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    # 稍微拉宽图例，使其更易读
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 9)
  )

# 6. 保存
ggsave("Fst_Perfect_Lower_Left_v2.pdf", p, width = 7, height = 6, device = cairo_pdf)
ggsave("Fst_Perfect_Lower_Left_v2.png", p, width = 7, height = 6, dpi = 300)
