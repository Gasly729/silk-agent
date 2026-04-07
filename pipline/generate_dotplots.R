#!/usr/bin/env Rscript
# =============================================================
# SpidroinRepeatAgent Phase 1 MVP - Dotplot 可视化 (v2)
# =============================================================
# 高分辨率局部截取版：严禁降采样，超长序列取中央连续 1500 aa，
# 1:1 分辨率构建自相似矩阵，确保短周期 Motif 条纹清晰可见。
#
# 用法：Rscript generate_dotplots.R
# =============================================================

library(ggplot2)

# ------ 配置参数 ------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  return(getwd())
}
script_dir <- get_script_dir()

csv_path   <- file.path(script_dir, "repeat_sequences", "top5_repeat_regions.csv")
output_dir <- file.path(script_dir, "output_plots")
WINDOW     <- 10   # 对角线方向局部平滑窗口
MAX_LEN    <- 1500 # 最大绘图区域长度 (aa)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("==========================================================\n")
cat("SpidroinRepeatAgent - 高分辨率 Dotplot 生成器 (v2)\n")
cat("==========================================================\n")

# ------ 读取数据 ------
if (!file.exists(csv_path)) {
  stop(paste0("错误：找不到输入文件 ", csv_path,
              "\n请先运行 python spidroin_agent_mvp.py"))
}

data <- read.csv(csv_path, stringsAsFactors = FALSE)
cat(sprintf("读取到 %d 条中央重复区序列\n\n", nrow(data)))

# ------ 步骤 2：高分辨率局部截取（严禁降采样） ------
crop_central_region <- function(seq_str, max_len = MAX_LEN) {
  n <- nchar(seq_str)
  if (n <= max_len) {
    cat(sprintf("    序列长度 %d <= %d, 保留全长\n", n, max_len))
    return(list(seq = seq_str, offset = 0L, crop_len = n, total_len = n))
  }
  # 定位中点，截取中央连续 max_len 个氨基酸
  mid    <- n %/% 2
  start  <- mid - max_len %/% 2 + 1L
  end    <- start + max_len - 1L
  # 边界安全
  if (start < 1L)  { start <- 1L; end <- max_len }
  if (end > n)      { end <- n; start <- end - max_len + 1L }
  cropped <- substr(seq_str, start, end)
  cat(sprintf("    序列长度 %d > %d, 截取中央区 [%d:%d] (1:1 分辨率)\n",
              n, max_len, start, end))
  return(list(seq = cropped, offset = start - 1L, crop_len = nchar(cropped), total_len = n))
}

# ------ 步骤 3+4：构建自相似矩阵 + 向量化对角线平滑 ------
build_dotplot_matrix <- function(seq_str, window = WINDOW) {
  aa <- strsplit(seq_str, "")[[1]]
  n  <- length(aa)

  # 精确匹配矩阵 (1=匹配, 0=不匹配)
  match_mat <- outer(aa, aa, FUN = "==") * 1L

  if (n < window) {
    return(match_mat)
  }

  # 向量化对角线平滑：累加 window 个偏移子矩阵
  n_smooth   <- n - window + 1L
  smooth_mat <- matrix(0L, nrow = n_smooth, ncol = n_smooth)
  for (k in seq_len(window) - 1L) {
    smooth_mat <- smooth_mat + match_mat[(1L + k):(n_smooth + k),
                                          (1L + k):(n_smooth + k)]
  }
  return(smooth_mat / window)
}

# ------ 步骤 5：ggplot2 高密度点阵渲染 ------
plot_dotplot <- function(mat, seq_id, species, crop_info, output_path, threshold = 0.5) {
  cat(sprintf("  绘制 Dotplot: %s, 矩阵 %dx%d\n", seq_id, nrow(mat), ncol(mat)))

  # 筛选高于阈值的点
  idx <- which(mat >= threshold, arr.ind = TRUE)
  if (nrow(idx) == 0) {
    cat("    警告：阈值 0.5 无匹配点，降至 0.3\n")
    threshold <- 0.3
    idx <- which(mat >= threshold, arr.ind = TRUE)
  }

  # 坐标偏移到原始序列位置
  offset <- crop_info$offset
  df <- data.frame(
    x     = idx[, 2] + offset,
    y     = idx[, 1] + offset,
    score = mat[idx]
  )

  # 标题
  if (crop_info$total_len > crop_info$crop_len) {
    subtitle <- sprintf("%s | 全长 %d aa, 绘制中央 %d aa [%d:%d]",
                        species, crop_info$total_len, crop_info$crop_len,
                        offset + 1L, offset + crop_info$crop_len)
  } else {
    subtitle <- sprintf("%s | 全长 %d aa (完整绘制)", species, crop_info$total_len)
  }

  p <- ggplot(df, aes(x = x, y = y, color = score)) +
    geom_point(size = 0.05, shape = 15, alpha = 0.7) +
    scale_color_gradient(low = "gold", high = "navy", name = "局部匹配得分") +
    scale_y_reverse() +
    coord_fixed(ratio = 1) +
    labs(
      title    = seq_id,
      subtitle = subtitle,
      x = "序列位置 (aa)",
      y = "序列位置 (aa)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title       = element_text(size = 10, face = "bold", hjust = 0.5),
      plot.subtitle    = element_text(size = 8, hjust = 0.5, color = "grey40"),
      axis.title       = element_text(size = 8),
      legend.key.width = unit(0.4, "cm"),
      panel.grid.minor = element_blank()
    )

  ggsave(output_path, plot = p, width = 9, height = 8.5, dpi = 300,
         limitsize = FALSE)
  cat(sprintf("    已保存: %s\n", output_path))
}

# ------ 主流程 ------
cat("\n开始生成高分辨率 Dotplot...\n\n")

for (i in seq_len(nrow(data))) {
  seq_id  <- data$seq_id[i]
  species <- data$species[i]
  seq_str <- data$sequence[i]

  cat(sprintf("[%d/%d] %s (%s) - 原始长度 %d aa\n",
              i, nrow(data), seq_id, species, nchar(seq_str)))

  # 步骤 2: 高分辨率局部截取
  crop_info <- crop_central_region(seq_str, max_len = MAX_LEN)

  # 步骤 3+4: 矩阵构建 + 对角线平滑
  mat <- build_dotplot_matrix(crop_info$seq, window = WINDOW)

  # 步骤 5: 渲染
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", seq_id)
  pdf_path  <- file.path(output_dir, paste0("dotplot_", safe_name, ".pdf"))
  plot_dotplot(mat, seq_id, species, crop_info, pdf_path)
  cat("\n")
}

cat("==========================================================\n")
cat(sprintf("所有高分辨率 Dotplot 已生成至: %s\n", output_dir))
cat("==========================================================")
