# Plot trait specific regional associations

library(data.table)
library(ggplot2)
library(ggrepel)
library(cowplot)

# 1. 全局配置区
PLINK_PREFIX <- "unrelated"
REFSEQ_FILE  <- "ncbiRefSeq.txt"
OUTPUT_IMAGE <- "GWAS_Final_Scheme_Clean_Tracks.png"

DIR_CONT       <- "gwas_result_cont_pca"
DIR_BI_PHENO   <- "result_bi_pheno"
DIR_BI_DISEASE <- "result_bi_pheno"

# Nine loci and the corresponding GWAS files
target_loci <- data.frame(
  gene      = c("APOE", "APOA5", "HLA-DRB1", "ABCG2", "SLC2A9", "CD163", "GCKR", "UGT1A1", "CDKAL1"),
  chr       = c(19,     11,      6,          4,        4,        12,      2,        2,        6),
  dir_type  = c("bi_pheno", "bi_pheno", "cont", "cont", "cont", "cont", "cont", "cont", "bi_pheno"),
  file_name = c(
    "gwas_pheno_bi_withpca.CHO_h.glm.logistic.hybrid",
    "gwas_pheno_bi_withpca.Dyslipidemia.glm.logistic.hybrid",
    "gwas_cont_filt_withpca.bl_hgb.glm.linear",
    "gwas_cont_filt_withpca.bl_ua.glm.linear",
    "gwas_cont_filt_withpca.bl_ua.glm.linear",
    "gwas_cont_filt_withpca.bl_ck.glm.linear",
    "gwas_cont_filt_withpca.bl_ggt.glm.linear",
    "gwas_cont_filt_withpca.bl_tbil.glm.linear",
    "gwas_pheno_bi_withpca.Diabetes.glm.logistic.hybrid"
  ),
  stringsAsFactors = FALSE
)

# 2. 核心 LocusZoom 绘图引擎（加入 Top 10 基因高净度过滤）
locuszoom_plot <- function(plot_data, genes_sub, chr, center_pos, current_gene_name, lead_snp_id) {

  if (nrow(plot_data) == 0) return(NULL)

  plot_start <- center_pos - 500000
  plot_end   <- center_pos + 500000

  r2_levels <- c("0.0 - 0.2", "0.2 - 0.4", "0.4 - 0.6", "0.6 - 0.8", "0.8 - 1.0")
  plot_data$r2_bin <- cut(plot_data$r2, breaks = c(-0.1, 0.2, 0.4, 0.6, 0.8, 1.1), labels = r2_levels)
  plot_data$r2_bin <- factor(plot_data$r2_bin, levels = r2_levels)

  lead_data  <- plot_data[plot_data$ID == lead_snp_id, ]
  other_data <- plot_data[plot_data$ID != lead_snp_id, ]

  p_gwas <- ggplot() +
    geom_point(data = other_data, aes(x = POS / 1e6, y = log10P, color = r2_bin), size = 1.2) +
    geom_point(data = lead_data, aes(x = POS / 1e6, y = log10P),
               color = "purple", fill = "purple", shape = 23, size = 3, stroke = 1.2) +
    geom_text_repel(data = lead_data, aes(x = POS / 1e6, y = log10P, label = ID),
                    vjust = -1.5, fontface = "bold", size = 2.2, box.padding = 0.3) +
    scale_color_manual(
      name = expression(r^2),
      values = c("0.0 - 0.2" = "navy", "0.2 - 0.4" = "cyan", "0.4 - 0.6" = "green3", "0.6 - 0.8" = "orange", "0.8 - 1.0" = "red"),
      limits = r2_levels,
      drop = FALSE
    ) +
    labs(y = expression(-log[10](italic(P))), x = NULL,
         title = paste0(current_gene_name, " (Chr", chr, ")")) +
    coord_cartesian(xlim = c(plot_start / 1e6, plot_end / 1e6), ylim = c(0, max(plot_data$log10P) * 1.15)) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0, face = "bold", size = 10),
      panel.grid = element_blank(),
      axis.title.y = element_text(size = 8),
      axis.text.y  = element_text(size = 7),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "none"
    )

  # 底部基因展示优化区
  if (!is.null(genes_sub) && nrow(genes_sub) > 0) {

    genes_sub[, gene_mid := (txStart + txEnd) / 2]
    genes_sub[, dist_to_center := abs(gene_mid - center_pos)]

    genes_sub[, is_target := (name2 == current_gene_name)]

    # 根据距离排序，优先保留目标基因，其余按距离升序取最近的，凑满最多 10 个
    genes_sub <- genes_sub[order(-is_target, dist_to_center)]
    if (nrow(genes_sub) > 10) {
      genes_sub <- genes_sub[1:10]
    }

    # 重新按物理起始位置排序以正确绘制 Track
    genes_sub <- genes_sub[order(txStart)]

    # 动态构建不重叠的音轨层级
    genes_sub$track <- 1
    if (nrow(genes_sub) > 1) {
      for (i in 2:nrow(genes_sub)) {
        current_start <- genes_sub$txStart[i]
        buffer <- (plot_end - plot_start) * 0.05

        for (t in 1:max(genes_sub$track)) {
          same_track_genes <- genes_sub[1:(i-1), ][track == t]
          if (nrow(same_track_genes) > 0) {
            if (any(!(current_start > (same_track_genes$txEnd + buffer) |
                      (genes_sub$txEnd[i] + buffer) < same_track_genes$txStart))) {
              genes_sub$track[i] <- t + 1
            }
          }
        }
      }
    }

    max_track <- max(genes_sub$track)

    p_genes <- ggplot(genes_sub) +
      geom_segment(aes(x = txStart / 1e6, xend = txEnd / 1e6, y = track, yend = track),
                   color = "navy", linewidth = 0.8) +
      geom_text(aes(x = (txStart + txEnd) / 2 / 1e6, y = track + 0.15, label = name2),
                size = 2.0, fontface = "italic", check_overlap = FALSE) +
      labs(x = "Position (Mb)", y = NULL) +
      coord_cartesian(xlim = c(plot_start / 1e6, plot_end / 1e6), ylim = c(0.4, max_track + 0.5)) +
      theme_bw() +
      theme(
        panel.grid   = element_blank(),
        axis.text.x  = element_text(size = 7),
        axis.title.x = element_text(size = 8),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank()
      )
  } else {
    p_genes <- ggplot() +
      labs(x = "Position (Mb)", y = NULL) +
      coord_cartesian(xlim = c(plot_start / 1e6, plot_end / 1e6)) +
      theme_bw() +
      theme(panel.grid = element_blank(), axis.text.x = element_text(size = 7), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }

  plot_grid(p_gwas, p_genes, ncol = 1, align = "v", rel_heights = c(2.0, 1))
}

# 3. 数据加载与合并中心
genes_clean <- NULL
if (file.exists(REFSEQ_FILE)) {
  cat("正在加载 UCSC 基因注释数据并合并同一基因的转录本记录 ...\n")
  genes_raw <- fread(REFSEQ_FILE, header = FALSE, stringsAsFactors = FALSE)

  # 使用可靠的模糊列名识别或强行指定标准UCSC结构
  if (ncol(genes_raw) >= 15) {
    genes_raw_select <- genes_raw[, .(chrom = V3, txStart = V5, txEnd = V6, name2 = V13)]
  } else {
    stop("错误: ncbiRefSeq.txt 文件列数异常，请检查其是否为标准的UCSC格式。")
  }

  # 取物理区间并集合并同名基因的不同 NM 号记录
  genes_clean <- genes_raw_select[, .(txStart = min(txStart), txEnd = max(txEnd)), by = .(chrom, name2)]
} else {
  stop("错误：必须在当前路径放置 ncbiRefSeq.txt 基因注释文件。")
}

plot_list <- vector("list", nrow(target_loci))
names(plot_list) <- target_loci$gene

# 4. 主循环：精准提取与 LD 计算
for (idx in 1:nrow(target_loci)) {
  current_gene <- target_loci$gene[idx]
  region_chr   <- target_loci$chr[idx]
  dir_type     <- target_loci$dir_type[idx]
  file_name    <- target_loci$file_name[idx]

  cat(sprintf("[%d/%d] 正在处理目标基因区: %s (Chr%d)...\n", idx, nrow(target_loci), current_gene, region_chr))

  base_dir <- switch(dir_type,
                     "cont"       = DIR_CONT,
                     "bi_pheno"   = DIR_BI_PHENO,
                     "bi_disease" = DIR_BI_DISEASE)

  gwas_path <- file.path(base_dir, file_name)
  if (!file.exists(gwas_path)) {
    stop(sprintf("【中断报错】: 找不到该基因对应的 GWAS 结果文件: %s", gwas_path))
  }

  gwas_res <- fread(gwas_path, stringsAsFactors = FALSE)
  if ("#CHROM" %in% colnames(gwas_res)) setnames(gwas_res, "#CHROM", "CHROM")

  p_col <- intersect(c("P", "p"), colnames(gwas_res))[1]

  gwas_chr <- gwas_res[gwas_res$CHROM == region_chr, ]
  gwas_chr$log10P <- -log10(as.numeric(gwas_chr[[p_col]]))
  gwas_chr <- gwas_chr[!is.na(gwas_chr$log10P) & !is.infinite(gwas_chr$log10P), ]

  target_gene_info <- genes_clean[genes_clean$chrom == paste0("chr", region_chr) & genes_clean$name2 == current_gene, ]

  if (nrow(target_gene_info) == 0) {
    stop(sprintf("【中断报错】: 在 chr%d 上依然无法匹配到基因名为 '%s' 的物理边界，请核对基因名。", region_chr, current_gene))
  }

  g_start <- target_gene_info$txStart[1]
  g_end   <- target_gene_info$txEnd[1]

  gwas_in_gene <- gwas_chr[gwas_chr$POS >= g_start & gwas_chr$POS <= g_end, ]

  if (nrow(gwas_in_gene) == 0) {
    cat(sprintf("  --> 提示: '%s' 内部区域无突变信号，将自动扩展提取染色体该区段最强突变信号点。\n", current_gene))
    gwas_in_gene <- gwas_chr[gwas_chr$POS >= (g_start - 100000) & gwas_chr$POS <= (g_end + 100000), ]
    if(nrow(gwas_in_gene) == 0) gwas_in_gene <- gwas_chr
  }

  lead_snp    <- gwas_in_gene[which.max(gwas_in_gene$log10P), ]
  lead_snp_id <- lead_snp$ID
  lead_pos    <- lead_snp$POS

  region_start <- as.integer(lead_pos - 500000)
  region_end   <- as.integer(lead_pos + 500000)
  gwas_sub     <- gwas_chr[gwas_chr$POS >= region_start & gwas_chr$POS <= region_end, ]

  # 调用 PLINK 精准计算局部 LD
  ld_file_prefix <- paste0("tmp_ld_", current_gene)
  fwrite(data.frame(gwas_sub$ID), "tmp_snps.txt", col.names = FALSE)

  cmd <- sprintf("plink --bed %s.bed --bim %s.bim --fam %s.fam --r2 --ld-snp %s --ld-window-r2 0 --extract tmp_snps.txt --out %s",
                 PLINK_PREFIX, PLINK_PREFIX, PLINK_PREFIX, lead_snp_id, ld_file_prefix)
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)

  ld_res_file <- paste0(ld_file_prefix, ".ld")
  if (file.exists(ld_res_file)) {
    ld_data <- fread(ld_res_file, stringsAsFactors = FALSE)
    gwas_sub <- merge(gwas_sub, ld_data[, .(SNP_B, R2)], by.x = "ID", by.y = "SNP_B", all.x = TRUE)
    setnames(gwas_sub, "R2", "r2")
    gwas_sub$r2[is.na(gwas_sub$r2)] <- 0
    gwas_sub$r2[gwas_sub$ID == lead_snp_id] <- 1.0
    file.remove(ld_res_file, paste0(ld_file_prefix, ".nosex"), paste0(ld_file_prefix, ".log"), "tmp_snps.txt")
  } else {
    gwas_sub$r2 <- 0
    gwas_sub$r2[gwas_sub$ID == lead_snp_id] <- 1.0
  }

  # 获取当前展示区内的所有候选周边基因
  genes_sub <- genes_clean[genes_clean$chrom == paste0("chr", region_chr) &
                           genes_clean$txEnd >= region_start &
                           genes_clean$txStart <= region_end, ]

  # 投递绘图
  plot_list[[current_gene]] <- locuszoom_plot(plot_data = gwas_sub,
                                              genes_sub = genes_sub,
                                              chr = region_chr,
                                              center_pos = lead_pos,
                                              current_gene_name = current_gene,
                                              lead_snp_id = lead_snp_id)
}

# 5. 九宫格拼图装配
cat("\n所有靶区分析完成，正在拼接高分辨率学术大图...\n")

r2_levels <- c("0.0 - 0.2", "0.2 - 0.4", "0.4 - 0.6", "0.6 - 0.8", "0.8 - 1.0")
dummy_df <- data.frame(x=1:5, y=1:5, r2_bin=factor(r2_levels, levels=r2_levels))
p_dummy <- ggplot(dummy_df, aes(x=x, y=y, color=r2_bin)) +
  geom_point(size=2.5) +
  scale_color_manual(
    name = expression(r^2),
    values = c("0.0 - 0.2" = "navy", "0.2 - 0.4" = "cyan", "0.4 - 0.6" = "green3", "0.6 - 0.8" = "orange", "0.8 - 1.0" = "red"),
    limits = r2_levels, drop = FALSE
  ) +
  theme_bw() + theme(legend.title=element_text(face="bold", size=10), legend.text=element_text(size=9))
shared_legend <- get_legend(p_dummy)

grid_panel <- plot_grid(plotlist = plot_list, ncol = 3, align = "hv")
final_panel <- plot_grid(grid_panel, shared_legend, rel_widths = c(10, 0.8), ncol = 2)

ggsave(OUTPUT_IMAGE, plot = final_panel, width = 15, height = 12, dpi = 300)
ggsave("GWAS_Final_Scheme_Clean_Tracks.pdf", plot = final_panel, width = 15, height = 12)
cat(sprintf("Regional panels saved to: %s\n", OUTPUT_IMAGE))
