# chapter-20.R —— 第 20 章 敏感性分析：专家意见的提炼与使用（Ian R. White）
#
# 说明：
# 1. 本脚本是「教学实现，不是原书代码」。原书两项试验的受试者级数据均未公开；
#    本脚本只用书中表 20.1、表 20.3、表 20.4、表 20.5、表 20.6、表 20.7 的
#    汇总数字做算术复算，所有数字均标注来源。
# 2. 第 1 节用 (20.10)-(20.12) 复算表 20.3 的 Approx 行：点估计修正 B、
#    先验方差 V1、抽样修正 V2 与 95% 可信区间。
# 3. 第 2 节从表 20.5 的权重重构四分位数（单元格内均匀插值），并复算
#    表 20.6 的加权相关；同时核对书中「ICC≈0.76」的算术。
# 4. 第 3 节用 (20.2)、(20.4)、(20.5)、(20.7) 复算表 20.7 的全部十行。
# 5. 第 4 节展示 V1 的分解与「r 何时重要」：同行评审两比较 + 均衡两臂
#    的教学构造对照；并核对 V2 相对 V1 的量级。
# 6. 运行：Rscript code/chapter-20.R > /tmp/out20.txt 2>&1

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2001)

cat("== 1. 表 20.3 的 Approx 行：由 (20.10)-(20.12) 复算 ==\n")
m <- -0.21; s <- 0.46
nC <- 162 + 11; nI1 <- 120 + 46; nI2 <- 158 + 25
piC <- 11 / nC; piI1 <- 46 / nI1; piI2 <- 25 / nI2
cat(sprintf("n：对照 %d（缺失 %d），自学 %d（缺失 %d），面授 %d（缺失 %d）\n",
            nC, 11, nI1, 46, nI2, 25))
cat(sprintf("缺失比例：对照 %.4f，自学 %.4f，面授 %.4f\n", piC, piI1, piI2))
cat("先验：m = -0.21，s = 0.46，r 取 0、0.5、1。\n")
cat("比较          r     B       V1        SD      95% CI\n")
cmp <- list(
  list(name = "自学 vs 对照", nI = nI1, piI = piI1, cc = 0.291, se = 0.077,
       book_sd = c(0.153, 0.140, 0.126),
       book_ci = list(c(-0.053, 0.545), c(-0.028, 0.520), c(-0.001, 0.493))),
  list(name = "面授 vs 对照", nI = nI2, piI = piI2, cc = 0.160, se = 0.071,
       book_sd = c(0.100, 0.091, 0.080),
       book_ci = list(c(-0.052, 0.341), c(-0.033, 0.322), c(-0.013, 0.301)))
)
for (cmp_i in cmp) {
  V2 <- (m^2 + s^2) * (cmp_i$piI * (1 - cmp_i$piI) / cmp_i$nI +
                        piC * (1 - piC) / nC)
  cat(sprintf("%s：V2 = %.6f\n", cmp_i$name, V2))
  for (j in 1:3) {
    r <- c(0, 0.5, 1)[j]
    B <- m * (cmp_i$piI - piC)
    V1 <- s^2 * cmp_i$piI^2 - 2 * r * s * s * cmp_i$piI * piC + s^2 * piC^2
    sd <- sqrt(cmp_i$se^2 + V1 + V2)
    est <- cmp_i$cc + B
    lo <- est - 1.96 * sd; hi <- est + 1.96 * sd
    cat(sprintf("  r=%.1f  B=%+.4f  V1=%.6f  SD=%.4f  CI=(%+.3f, %+.3f)  书中 %.3f\n",
                r, B, V1, sd, lo, hi, cmp_i$book_sd[j]))
  }
  cat(sprintf("  书中 CI：r=0 (%+.3f, %+.3f)；r=0.5 (%+.3f, %+.3f)；r=1 (%+.3f, %+.3f)\n",
              cmp_i$book_ci[[1]][1], cmp_i$book_ci[[1]][2],
              cmp_i$book_ci[[2]][1], cmp_i$book_ci[[2]][2],
              cmp_i$book_ci[[3]][1], cmp_i$book_ci[[3]][2]))
}
cat("读法：V2 在自学 r=0 时约为 V1 的 2%，面授 r=1 时占比约 22%，但绝对量仍小，\n")
cat("      与书中「V2 常可忽略」一致；\n")
cat("      B 只依赖 m 与两臂缺失比例之差，不依赖 r；r 只改变 V1。\n")

cat("\n== 2. 表 20.5 的四分位数与表 20.6 的加权相关 ==\n")
w <- c(2, 5, 10, 20, 40, 20, 15, 10, 5)
lo_edge <- c(-70, -50, -30, -10, 10, 30, 50, 70)
# 类别：< -70, [-70,-50), ..., [50,70), > 70；中点用于均值
mid <- c(-80, -60, -40, -20, 0, 20, 40, 60, 80)
cumw <- cumsum(w); tot <- sum(w)
cat("权重：", paste(w, collapse = " "), "；合计 ", tot, "（书中注明只比值要紧）\n", sep = "")
cat(sprintf("按中点计算的先验均值：%.2f%%\n", sum(w * mid) / tot))
quant <- function(q) {
  target <- q * tot
  k <- which(cumw >= target)[1]
  before <- if (k == 1) 0 else cumw[k - 1]
  frac <- (target - before) / w[k]
  if (k == 1) return(-70 - 20 * (1 - target / w[1]))  # 尾类按同宽外推
  if (k == 9) return(70 + 20 * frac)
  lo_edge[k - 1] + 20 * frac                            # 第 k 类下沿 = lo_edge[k-1]
}
cat(sprintf("单元格内均匀插值：Q1 = %.2f%%，中位数 = %.2f%%，Q3 = %.2f%%（书中 -15、3、28）\n",
            quant(0.25), quant(0.50), quant(0.75)))
W <- matrix(c(5, 2, 5,
              2, 10, 2,
              2, 5, 10), 3, 3, byrow = TRUE)
iv <- c(-15, 3, 28); cv <- c(-19, 0, 19)
Ex <- sum(rowSums(W) * iv) / sum(W); Ey <- sum(colSums(W) * cv) / sum(W)
Ex2 <- sum(rowSums(W) * iv^2) / sum(W); Ey2 <- sum(colSums(W) * cv^2) / sum(W)
Exy <- sum(W * outer(iv, cv)) / sum(W)
rhat <- (Exy - Ex * Ey) / sqrt((Ex2 - Ex^2) * (Ey2 - Ey^2))
cat(sprintf("表 20.6 权重合计 %d；加权相关 = %.3f（书中 +0.27）\n", sum(W), rhat))
icc_between <- s^2 - 0.4^2
cat(sprintf("ICC 核算：合并 SD 0.46、组内 SD 0.4 -> 组间方差 %.4f，ICC = %.3f；\n",
            icc_between, icc_between / s^2))
cat(sprintf("          而 0.4^2/0.46^2 = %.3f，恰是组内方差占比 1-ICC。书中的 0.76 与\n",
            0.4^2 / s^2))
cat("          「ICC」一词不能同时成立（详见讲义原书问题记录第 1 条）。\n")

cat("\n== 3. 表 20.7 的复算：log 尺度上的 (20.2)/(20.4)/(20.5)/(20.7) ==\n")
nI <- 1880; nC2 <- 1866; pI <- 0.62; pC2 <- 0.54
cc_ratio <- 1.073
se_log <- (log(1.203) - log(0.956)) / (2 * 1.96)
cat(sprintf("DYD：应答率 38%% / 46%%，故 pi_I = %.2f、pi_C = %.2f；MAR 比值 %.3f，log-SE %.5f\n",
            pI, pC2, cc_ratio, se_log))
rows <- data.frame(
  structure = c("same", "same", "same", "Ionly", "Ionly", "Ionly", "Conly", "Conly", "Conly"),
  expd = c(0.5, 1.5, 1.75, 0.5, 1.25, 1.5, 0.5, 1.25, 1.5),
  type = c("Extreme", "Moderate", "Extreme", "Extreme", "Moderate", "Extreme",
           "Extreme", "Moderate", "Extreme"),
  book = c(1.017, 1.107, 1.120, 0.698, 1.232, 1.379, 1.562, 0.951, 0.861))
cat("结构            exp(d)  类型      估计    95% CI            书中估计\n")
for (i in 1:nrow(rows)) {
  d <- log(rows$expd[i])
  if (rows$structure[i] == "same") {
    B <- d * (pI - pC2)
    V <- d^2 * (pI * (1 - pI) / nI + pC2 * (1 - pC2) / nC2)
  } else if (rows$structure[i] == "Ionly") {
    B <- d * pI
    V <- d^2 * pI * (1 - pI) / nI
  } else {
    B <- -d * pC2
    V <- d^2 * pC2 * (1 - pC2) / nC2
  }
  est <- cc_ratio * exp(B)
  se <- sqrt(se_log^2 + V)
  lo <- est * exp(-1.96 * se); hi <- est * exp(1.96 * se)
  cat(sprintf("%-14s %.2f    %-8s  %.3f   (%.3f, %.3f)      %.3f\n",
              rows$structure[i], rows$expd[i], rows$type[i], est, lo, hi, rows$book[i]))
}
cat("读法：九行全部落在书中数值的千分位附近；其余差异来自 38%/46% 的四舍五入。\n")
cat("      同一 exp(d)=0.5：三结构给出 1.015、0.698、1.560——方向与杠杆完全不同。\n")

cat("\n== 4. V1 的分解：r 何时重要 ==\n")
cat("V1 = (s*pi_I - s*pi_C)^2 + 2(1-r)*s*pi_I*s*pi_C\n")
for (nm in c("自学 vs 对照", "面授 vs 对照")) {
  if (nm == "自学 vs 对照") { pIx <- piI1; nIx <- nI1; sex <- 0.077 } else { pIx <- piI2; nIx <- nI2; sex <- 0.071 }
  a <- (s * pIx - s * piC)^2
  b0 <- 2 * s^2 * pIx * piC
  cat(sprintf("%s：平衡项 (s piI - s piC)^2 = %.6f，r 项 2 s^2 piI piC = %.6f\n", nm, a, b0))
  cat(sprintf("  V1(r=0)/V1(r=1) = %.3f；SD 从 %.4f 降到 %.4f（比值 %.3f）\n",
              (a + b0) / a,
              sqrt(sex^2 + a + b0), sqrt(sex^2 + a), sqrt(sex^2 + a) / sqrt(sex^2 + a + b0)))
}
pbal <- (piI1 + piC) / 2
V1bal0 <- 2 * s^2 * pbal^2; V1bal1 <- 0
cat(sprintf("均衡对照（两臂均 %.4f 缺失、CC 方差仍取 0.077^2）：\n", pbal))
cat(sprintf("  V1(r=0) = %.6f，V1(r=1) = 0；SD 从 %.4f 降到 %.4f（比值 %.3f）\n",
            V1bal0, sqrt(0.077^2 + V1bal0), 0.077, 0.077 / sqrt(0.077^2 + V1bal0)))
cat("读法：仅当 s*pi_I 与 s*pi_C 接近时，r 才强烈影响 V1；同行评审两臂缺失\n")
cat("      比例差 4 倍以上，故 r 从 0 到 1 只让 SD 降约 17-20%，这就是表 20.3 的形态。\n")
cat("V2 与 V1 的量级：自学 r=0 时 V2/V1 = ",
    sprintf("%.4f", ((m^2 + s^2) * (piI1 * (1 - piI1) / nI1 + piC * (1 - piC) / nC)) /
              (s^2 * piI1^2 - 2 * 0 * s * s * piI1 * piC + s^2 * piC^2)), "\n", sep = "")

cat("\n全部完成。本次运行只使用 base R；所有复算输入均来自原书表格。\n")
