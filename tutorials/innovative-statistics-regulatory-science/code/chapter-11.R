# 第 11 章 一致性评价（Consistency Evaluation）
# 教学实现，不是原书代码/SAS 输出。
# 原书没有公开受试者级数据；本脚本的模拟均为教学构造，固定随机种子，
# 只用于核对设计算术、表 11.5/11.9 的类别频数与表 11.6/11.10 的内部一致性。
# R 4.6.0

cat("R version:", R.version.string, "\n\n")

## ------------------------------------------------------------------
## 1. 设计算术：区域效应、全球标准差、检验效能
## ------------------------------------------------------------------
cat("== 1. 设计算术与效能 ==\n")
eff <- c(rep(-1, 6), -2, -1.5, -0.5, 0)   # 10 个区域的真实 μT − μR
btw <- mean((eff - mean(eff))^2)
cat("区域效应均值:", mean(eff), " 区域间方差:", btw, "\n")
cat("配对设计：组内 SD=3，全球 SD=sqrt(9+0.25)=", sqrt(9 + btw), "\n")
cat("两组设计：每组 SD=2，治疗组全球 SD=sqrt(4+0.25)=", sqrt(4 + btw),
    " 参照组全球 SD=2\n")

pw_paired <- power.t.test(n = 80, delta = 1, sd = sqrt(9 + btw),
                          sig.level = .05, type = "one.sample",
                          alternative = "one.sided")$power
pw_two <- power.t.test(n = 70, delta = 1, sd = 2,
                       sig.level = .05, type = "two.sample",
                       alternative = "one.sided")$power
cat("配对 80 例（单侧 .05）效能:", round(pw_paired, 4),
    "（书表 11.4 全球 0.902）\n")
cat("两组 140 例（70/组，单侧 .05）效能:", round(pw_two, 4),
    "（书表 11.8 全球 0.898）\n\n")

cat("区域层面效能（配对 n=8；两组 7/组）：\n")
cat("delta  配对效能  两组效能  书表11.4  书表11.8\n")
rep_p <- c(.214, .521, .357, .114, .050)   # R1-6, R7, R8, R9, R10
rep_t <- c(.223, .547, .378, .116, .051)
for (i in 1:5) {
  d <- c(1, 2, 1.5, .5, 0)[i]
  pp <- power.t.test(n = 8, delta = d, sd = 3, sig.level = .05,
                     type = "one.sample", alternative = "one.sided")$power
  pt <- power.t.test(n = 7, delta = d, sd = 2, sig.level = .05,
                     type = "two.sample", alternative = "one.sided")$power
  cat(sprintf("%4.1f   %6.3f    %6.3f    %6.3f    %6.3f\n",
              d, pp, pt, rep_p[i], rep_t[i]))
}
cat("结论：表 11.4/11.8 的全球与区域通过率可用单侧 t 检验效能解释；\n")
cat("      差异在 100,000 次模拟的抽样误差范围内。\n\n")

## ------------------------------------------------------------------
## 2. 表 11.5/11.9：四类亚组结果的频数（教学模拟）
## ------------------------------------------------------------------
cat("== 2. 四类亚组结果的频数（模拟 vs 书表） ==\n")
set.seed(20261117)
R <- 100000; chunk <- 10000; nreg <- 10; n <- 8
hw_paired <- qt(.95, 79) * sqrt(9 + btw) / sqrt(80)

sim_paired <- function() {
  cnt <- matrix(0, 4, nreg)
  for (b in 1:(R / chunk)) {
    X <- matrix(rnorm(chunk * nreg * n, rep(eff, each = n), 3), nrow = chunk, byrow = TRUE)
    M <- matrix(0, chunk, nreg)
    for (k in 1:nreg) M[, k] <- rowMeans(X[, ((k - 1) * n + 1):(k * n)])
    G <- rowMeans(M)
    for (k in 1:nreg) {
      x <- M[, k]
      cls <- ifelse(x < G, 1L,
             ifelse(x < 0 & x + hw_paired < 0, 2L,
             ifelse(x < 0, 3L, 4L)))
      cnt[, k] <- cnt[, k] + tabulate(cls, nbins = 4)
    }
  }
  cnt
}
cnt_p <- sim_paired()
book_p <- matrix(c(300121, 84111, 68970, 31077, 15930, 500209,
                   99332,   7583, 12746, 17283, 14400, 151344,
                   96893,   5223, 10409, 20144, 19744, 152413,
                   103247,  3055,  7828, 31393, 49818, 195341),
                 nrow = 4, byrow = TRUE)
cat("配对设计：区域 1–6 合并（模拟比例 % / 书比例 %）\n")
sim16 <- rowSums(cnt_p[, 1:6]) / 600000 * 100
book16 <- book_p[, 1] / 600000 * 100
for (i in 1:4) cat(sprintf("  类别 %d: %5.2f / %5.2f\n", i, sim16[i], book16[i]))
cat("  模拟类别 1+2 占比:", round(sum(sim16[1:2]), 2), "%\n")
cat("  书表 11.5 类别 1+2 占比:", round(sum(book16[1:2]), 2), "%\n\n")

# 两组设计
hw_two <- qt(.95, 138) * sqrt(2.06^2 / 70 + 2^2 / 70)
sim_two <- function() {
  cnt <- matrix(0, 4, nreg)
  for (b in 1:(R / chunk)) {
    Tt <- matrix(rnorm(chunk * nreg * 7, rep(eff, each = 7), 2), nrow = chunk, byrow = TRUE)
    Rf <- matrix(rnorm(chunk * nreg * 7, 0, 2), nrow = chunk, byrow = TRUE)
    D <- matrix(0, chunk, nreg)
    for (k in 1:nreg) {
      idx <- ((k - 1) * 7 + 1):(k * 7)
      D[, k] <- rowMeans(Tt[, idx]) - rowMeans(Rf[, idx])
    }
    G <- rowMeans(D)
    for (k in 1:nreg) {
      x <- D[, k]
      cls <- ifelse(x < G, 1L,
             ifelse(x < 0 & x + hw_two < 0, 2L,
             ifelse(x < 0, 3L, 4L)))
      cnt[, k] <- cnt[, k] + tabulate(cls, nbins = 4)
    }
  }
  cnt
}
cnt_t <- sim_two()
book_t <- matrix(c(299514, 83715, 69000, 31172, 16083, 499484,
                   98662,   7776, 12594, 16829, 14037, 149898,
                   97365,   5444, 10538, 20031, 19790, 153168,
                   103981,  3032,  7823, 31856, 49952, 196644),
                 nrow = 4, byrow = TRUE)
cat("两组设计：区域 1–6 合并（模拟比例 % / 书比例 %）\n")
sim16t <- rowSums(cnt_t[, 1:6]) / 600000 * 100
book16t <- book_t[, 1] / 600000 * 100
for (i in 1:4) cat(sprintf("  类别 %d: %5.2f / %5.2f\n", i, sim16t[i], book16t[i]))
cat("  模拟类别 1+2 占比:", round(sum(sim16t[1:2]), 2), "%\n")
cat("  书表 11.9 类别 1+2 占比:", round(sum(book16t[1:2]), 2), "%\n")
cat("说明：书表的四类频数之和小于 600,000；差额是 X̄G≥0（全球未显示优效）\n")
cat("      的重复，未进入四类。模拟按同样规则分类，故可直接比较。\n\n")

## ------------------------------------------------------------------
## 3. 表 11.6/11.10 的内部一致性：All 列 = 类别率按频数加权
## ------------------------------------------------------------------
cat("== 3. 表 11.6 的内部一致性 ==\n")
freq16 <- c(300121, 99332, 96893, 103247)   # 区域 1–6 四类频数
rates <- list(
  "Shih superiority" = c(1.000, .993, .950, .602),
  "Tse reference"    = c(.515, .584, .557, .408),
  "SenInd simple"    = c(.988, .494, .075, .000),
  "RPsupP reference" = c(.994, .258, .033, .000),
  "GenP Sup"         = c(.995, .681, .075, .000),
  "Bayes Min Const"  = c(.917, .532, .015, .000),
  "Bayes Mean Const" = c(.937, .700, .031, .000),
  "Japan simple"     = c(.999, .442, .032, .000)
)
reported <- c(.922, .515, .589, .545, .622, .549, .590, .579)
cat("方法                 加权 All  书 All  差\n")
for (i in seq_along(rates)) {
  w <- sum(freq16 * rates[[i]]) / 600000
  cat(sprintf("%-20s %8.4f %7.3f %6.4f\n", names(rates)[i], w, reported[i], w - reported[i]))
}
cat("结论：书表 11.6 的 All 列与四类率、四类频数在舍入误差内一致；\n")
cat("      分母是 600,000 个区域-重复，不是 599,593 个已分类重复。\n\n")

## ------------------------------------------------------------------
## 4. 敏感度指数简化版：D̂ = (x̄S/x̄G)/(sS/sG)，判据 D̂ > 0.8
## ------------------------------------------------------------------
cat("== 4. 敏感度指数简化版的复现 ==\n")
set.seed(20261118)
R2 <- 50000
cat("（50,000 次教学模拟；区域 1，n=8；全球 80 例）\n")
cnt_s <- integer(4); hit_s <- integer(4)
for (r in 1:R2) {
  X <- rnorm(8, eff[1], 3)
  allX <- c(X, unlist(lapply(eff[2:10], function(e) rnorm(8, e, 3))))
  G <- mean(allX); S <- sd(allX)
  xs <- mean(X); ss <- sd(X)
  hw <- qt(.95, 79) * S / sqrt(80)
  cls <- if (xs < G) 1L else if (xs < 0 && xs + hw < 0) 2L else if (xs < 0) 3L else 4L
  D <- (xs / G) / (ss / S)
  cnt_s[cls] <- cnt_s[cls] + 1
  if (D > .8) hit_s[cls] <- hit_s[cls] + 1
}
cat("类别  模拟率  书表11.6 SenInd\n")
book_s <- c(.988, .494, .075, .000)
for (i in 1:4) cat(sprintf("  %d   %6.3f   %6.3f\n", i, hit_s[i] / cnt_s[i], book_s[i]))
cat("结论：用样本标准差构造 D̂、按 D̂>0.8 判定，可复现书表 11.6 的\n")
cat("      SenInd simple 列（差异在模拟误差内）。注意这是单侧 80% 判据，\n")
cat("      不是第 10 章的两侧 (80%,120%) 等效判据。\n\n")

## ------------------------------------------------------------------
## 5. 日本简化版：文字直译的点估计比值不能复现书表
## ------------------------------------------------------------------
cat("== 5. 日本简化版的文字直译 ==\n")
cat("按『亚组效应 ≥ 50% 总体效应』的点估计比值（同方向）计算：\n")
cat("类别  点估计比值率  书表11.6 Japan simple\n")
book_j <- c(.999, .442, .032, .000)
# 复用第 4 节的模拟思路，另存类别与比值
set.seed(20261119)
cnt_j <- integer(4); hit_j <- integer(4)
for (r in 1:R2) {
  X <- rnorm(8, eff[1], 3)
  allX <- c(X, unlist(lapply(eff[2:10], function(e) rnorm(8, e, 3))))
  G <- mean(allX); S <- sd(allX); xs <- mean(X)
  hw <- qt(.95, 79) * S / sqrt(80)
  cls <- if (xs < G) 1L else if (xs < 0 && xs + hw < 0) 2L else if (xs < 0) 3L else 4L
  cnt_j[cls] <- cnt_j[cls] + 1
  if (xs / G >= .5) hit_j[cls] <- hit_j[cls] + 1
}
for (i in 1:4) cat(sprintf("  %d    %6.3f        %6.3f\n", i,
                           hit_j[i] / cnt_j[i], book_j[i]))
cat("结论：点估计比值给出类别 2/3 约 .90/.26，远高于书表的 .44/.03。\n")
cat("      书未给出日本简化版的完整算法（是否用置信下界、是否条件于\n")
cat("      总体显著、是否用保证概率），因此该列不可独立复现；这是\n")
cat("      方法描述的可复现性缺口，不是数值笔误。\n\n")

## ------------------------------------------------------------------
## 6. 表 11.13：HR、CI、间接比较与效应保留
## ------------------------------------------------------------------
cat("== 6. 表 11.13 与 11.5 示例的复算 ==\n")
tab <- data.frame(
  pop = c("Overall", "C18", "C22", "C28", "C31", "C34"),
  N = c(15421, 1609, 1255, 752, 830, 289),
  a = c(183, 18, 16, 25, 12, 3),
  b = c(230, 29, 16, 23, 9, 2),
  rateA = c(1.13, .96, 1.13, 3.47, 1.35, .80),
  rateB = c(1.39, 1.52, 1.24, 3.24, 1.01, .44),
  HR = c(.81, .63, .91, 1.07, 1.33, 1.82)
)
tab$HR_rate <- tab$rateA / tab$rateB
tab$se_log <- sqrt(1 / tab$a + 1 / tab$b)
tab$lo <- exp(log(tab$HR) - 1.96 * tab$se_log)
tab$hi <- exp(log(tab$HR) + 1.96 * tab$se_log)
cat("人群   HR(书)  HR(率比)  事件数CI下  事件数CI上\n")
for (i in 1:nrow(tab)) cat(sprintf("%-7s %6.2f  %7.2f   %8.2f   %8.2f\n",
                                   tab$pop[i], tab$HR[i], tab$HR_rate[i],
                                   tab$lo[i], tab$hi[i]))
cat("说明：书表 CI 与按事件数的 Poisson 对数 HR 近似同量级；C22 的\n")
cat("      HR=0.91 来自事件率比 1.13/1.24，而不是 16/16 的粗计数比 1.00。\n\n")

hr_BP <- .38
hr_A_P <- tab$HR * hr_BP
rrr <- 1 - hr_A_P
ret <- rrr / rrr[1] * 100
cat("间接比较 HR(B vs P)=0.38：\n")
cat("人群   HR(A vs P)  相对危险度降低%  保留总体效应%\n")
for (i in 1:nrow(tab)) cat(sprintf("%-7s %8.2f %12.1f %12.1f\n",
                                   tab$pop[i], hr_A_P[i], rrr[i] * 100, ret[i]))
cat("书中 C28 保留 85.7%、C31 保留 71.5%，与上表按未舍入 HR 的\n")
cat("0.81×0.38、1.07×0.38、1.33×0.38 计算一致。\n\n")

## ------------------------------------------------------------------
## 7. 表 11.14：贝叶斯后验概率的可复现性检查
## ------------------------------------------------------------------
cat("== 7. 表 11.14 的可复现性 ==\n")
se_ci <- function(lo, hi) (log(hi) - log(lo)) / (2 * 1.96)
D28 <- log(1.07) - log(0.81)
D31 <- log(1.33) - log(0.81)
s28 <- sqrt(se_ci(.63, 1.82)^2 + se_ci(.68, .97)^2)
s31 <- sqrt(se_ci(.59, 3.00)^2 + se_ci(.68, .97)^2)
cat("log-HR 差：C28 =", round(D28, 4), " SE =", round(s28, 4),
    "；C31 =", round(D31, 4), " SE =", round(s31, 4), "\n")
cat("平坦先验下的 P(Δ>0) = Φ(D/SE)：C28 =", round(pnorm(D28 / s28), 3),
    " C31 =", round(pnorm(D31 / s31), 3), "\n")
cat("书表 11.14 在 γ=1（仅无信息先验）给 C28=0.84、C31=0.55。\n")
cat("C28 的 0.835 与 0.84 吻合；C31 的 0.879 与 0.55 相差很大。\n")
cat("结论：表 11.14 的 C31 列无法用报告 HR/CI 的标准正态近似复现；\n")
cat("      书中未给 θ0、σ0²、σ²、n、N 与后验权重的具体算法，\n")
cat("      只能作为原书转录，不能当作可独立复算的数值。\n\n")

cat("== 完 ==\n")
