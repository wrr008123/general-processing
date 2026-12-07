library(terra)
library(modifiedmk)

base_dir <- "E:/phd/01-第二篇论文-01/数据计算/05-模型推理结果/混合深度均值_去除沙漠"
out_dir <- 'E:/phd/01-第二篇论文-01/数据计算/06-分析结果/01-趋势分析/多情景/CUEst_Hamed–Rao校正'
prefix <- 'HR-CUEst'

# 并行运行线程数
cores <- 4

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

flnames <- list.files(path = file.path(base_dir), pattern = '.tif$')
fl <- file.path(base_dir, flnames)
print(fl)

firs <- rast(fl)
n_total_years <- length(fl)  # 总年份数

cat("总年份数:", n_total_years, "\n")

# ============ 关键参数：最小有效样本 ============
min_valid_frac <- 0.7                      # 至少 70% 年份有效
min_valid_n    <- ceiling(n_total_years * min_valid_frac)
# 也可以直接写绝对年数，例如 min_valid_n <- 30
cat("最小有效年份:", min_valid_n, "/", n_total_years, "\n")

# Theil-sen+MK趋势分析并进行Hamed–Rao 校正
fun_sen <- function(x, min_valid_n) {
  
  # 去除栅格图层名称属性
  x <- unname(x)
  
  # ---------- 1. 判断有效数据比例 ----------
  valid_idx <- which(is.finite(x))
  n_valid <- length(valid_idx)
  n_total <- length(x)
  
  if (n_valid < max(min_valid_n, 3)) {
    return(rep(NA_real_, 5))
  }
  
  # ---------- 2. 缺失年份插值 ----------
  if (n_valid == n_total) {
    valid_data <- x
  } else {
    valid_data <- stats::approx(
      x = valid_idx,
      y = x[valid_idx],
      xout = seq_len(n_total),
      method = "linear",
      rule = 2
    )$y
  }
  
  # ---------- 3. 恒定时间序列 ----------
  if (length(unique(valid_data)) == 1) {
    return(c(0, 0, 1, 0, 1))
  }
  
  # ---------- 4. Sen + MK + Hamed-Rao ----------
  result <- tryCatch(
    modifiedmk::mmkh(valid_data, ci = 0.95),
    error = function(e) NULL
  )
  
  if (is.null(result)) {
    return(rep(NA_real_, 5))
  }
  
  # ---------- 5. 提取结果 ----------
  Z <- result[["Original Z"]]
  slope <- result[["Sen's slope"]]
  pvalue <- result[["old P.value"]]
  
  HR_Z <- result[["Corrected Zc"]]
  HR_pvalue <- result[["new P-value"]]
  
  # 校正后方差异常处理
  HR_var <- result[["new.variance"]]
  
  if (!is.finite(HR_var) || HR_var <= 0) {
    HR_Z <- NA_real_
    HR_pvalue <- NA_real_
  }
  
  return(c(Z, slope, pvalue, HR_Z, HR_pvalue))
}

firs_sen <- app(firs, fun_sen, min_valid_n=min_valid_n,cores=cores)
names(firs_sen) <- c(  "Z", "slope", "pvalue", "HR_Z", "HR_pvalue")

# 保存结果
writeRaster(firs_sen[["Z"]],         file.path(out_dir, paste0(prefix, "_Z.tif")),         overwrite = TRUE)
writeRaster(firs_sen[["slope"]],     file.path(out_dir, paste0(prefix, "_slope.tif")),     overwrite = TRUE)
writeRaster(firs_sen[["pvalue"]],    file.path(out_dir, paste0(prefix, "_pvalue.tif")),    overwrite = TRUE)
writeRaster(firs_sen[["HR_Z"]],      file.path(out_dir, paste0(prefix, "_HR_Z.tif")),      overwrite = TRUE)
writeRaster(firs_sen[["HR_pvalue"]], file.path(out_dir, paste0(prefix, "_HR_pvalue.tif")), overwrite = TRUE)

print('完成！')
