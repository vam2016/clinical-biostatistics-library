# 第 15 章 教学实现：仿制药与生物类似药
# 这不是原书代码或 SAS 输出；所有构造数据与模拟均为教学构造。

cat("R version:", R.version.string, "\n\n")

## 1. 平均生物等效：90% CI 与 TOST 的数值对照
cat("== 1. ABE：90% CI 与 TOST ==\n")
abe <- function(gmr, cv, n) {
  sw <- sqrt(log(1 + cv^2))          # 个体内 SD（对数尺度）
  se <- sw / sqrt(n)                 # 2x2 交叉、每组 n 的差值 SE
  est <- log(gmr)
  lo <- exp(est - qnorm(0.95) * se)
  hi <- exp(est + qnorm(0.95) * se)
  p_low  <- 1 - pnorm((est - log(0.8)) / se)
  p_high <- 1 - pnorm((log(1.25) - est) / se)
  c(lo = lo, hi = hi, p = max(p_low, p_high))
}
for (g in c(0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15)) {
  r <- abe(g, 0.30, 24)
  cat(sprintf("GMR=%.2f, CV=.30, n=24/组：90%% CI (%.4f, %.4f)，TOST p=%.5f，%s\n",
              g, r[1], r[2], r[3],
              ifelse(r[3] <= 0.05, "通过", "不通过")))
}
cat("结论：90% CI 完全落入 (0.80, 1.25) 与 max(p1,p2)<=.05 是同一判定的两种写法。\n\n")

cat("== 1b. CV 与样本量的影响（GMR=.95） ==\n")
for (cv in c(0.15, 0.25, 0.35, 0.50)) {
  for (n in c(12, 24, 48)) {
    r <- abe(0.95, cv, n)
    cat(sprintf("CV=%.2f, n=%2d：CI (%.4f, %.4f)，p=%.4f\n",
                cv, n, r[1], r[2], r[3]))
  }
}
cat("\n")

## 2. (15.2) 个体生物等效判据的算术
cat("== 2. IBE 判据 (15.2) ==\n")
ibe <- function(delta, sD2, sWT2, sWR2, sW02, theta) {
  (delta^2 + sD2 + (sWT2 - sWR2)) / max(sWR2, sW02)
}
args <- list(delta = 0.05, sWT2 = 0.06, sWR2 = 0.04, sW02 = 0.05, theta = 2.5)
for (sD2 in c(0, 0.05, 0.10, 0.15)) {
  lhs <- ibe(args$delta, sD2, args$sWT2, args$sWR2, args$sW02, args$theta)
  cat(sprintf("σD²=%.2f：LHS=%.4f，θI=%.1f，%s\n", sD2, lhs, args$theta,
              ifelse(lhs <= args$theta, "通过", "不通过")))
}
cat("SABE 是 (15.2) 在 σD²=0 时的特例：")
cat(sprintf("σD²=0 时 LHS=%.4f\n", ibe(args$delta, 0, args$sWT2, args$sWR2, args$sW02, args$theta)))
cat("书里没有写出这个退化条件（问题 207）。\n\n")

## 3. SCDI：恒等式与“近似”的核对
cat("== 3. SCDI 第 3 步：恒等式与近似 ==\n")
scdi_exact <- function(delta, sD, sW) (delta^2 + sD^2) / sW^2
scdi_rhs   <- function(delta, sD, sW) (2 * delta * sD) / sW^2
cat("(δ+σD)²/σW² − 2δσD/σW² = (δ²+σD²)/σW² 恒成立；\n")
cat("书里的做法是把 (δ+σD)²/σW² 近似成 2δσD/σW²，等价于把 (δ+σD)² 近似成 2δσD。\n")
for (d in c(0, 0.1, 0.2)) {
  for (sD in c(0.01, 0.1, 0.3)) {
    cat(sprintf("δ=%.2f, σD=%.2f：精确 %.6f，书里 RHS %.6f，差 %.6f\n",
                d, sD, scdi_exact(d, sD, 0.3), scdi_rhs(d, sD, 0.3),
                scdi_exact(d, sD, 0.3) - scdi_rhs(d, sD, 0.3)))
  }
}
cat("δ=0 时精确值是 σD²/σW²>0，RHS 恒为 0；近似在 δ=0 处最差（问题 208）。\n\n")

cat("== 3b. 书里 SCDI 的最终界值方向 ==\n")
for (sD in c(0.01, 0.05, 0.10, 0.30)) {
  lim <- log(1.25) * 0.3^2 / (2 * sD)
  cat(sprintf("σW=.30, σD=%.2f：允许的 |μT−μR| 上限=%.4f\n", sD, lim))
}
cat("σD 越大，允许的均值差反而越小；σD→0 时界值→∞。\n")
cat("这与 IBE 判据“σD 增大更难通过”的直觉方向相反（问题 209）。\n\n")

## 4. 假设 H01/H02 的字面形式
cat("== 4. SCDI 前的两个假设 ==\n")
cat("书里：H01: σWR ≤ σW0 vs Ha1: σWR ≤ σW0；H02: σD ≤ σD0 vs Ha2: σD ≤ σD0。\n")
cat("零假设与备择假设完全相同，检验没有定义；Ha 应为 >（问题 210）。\n\n")

## 5. 复现概率/功效曲线：教学模型
cat("== 5. 原书图 15.1 的教学重算（不能逐点对齐） ==\n")
tost_power <- function(r, sdd, n) {
  se <- sdd / sqrt(2 * n)            # n 为每组序列数
  est <- log(r)
  pnorm((est - log(0.8)) / se - qnorm(0.95)) +
    pnorm((log(1.25) - est) / se - qnorm(0.95)) - 1
}
for (sdd in c(0.2, 0.3)) {
  cat(sprintf("σd=%.1f：\n", sdd))
  for (n in c(10, 20, 30, 60)) {
    cat(sprintf("  n=%2d：r=.90 %.3f；r=1.00 %.3f；r=1.10 %.3f\n",
                n, tost_power(0.90, sdd, n), tost_power(1.00, sdd, n),
                tost_power(1.10, sdd, n)))
  }
}
cat("按这个模型，r=1 时功效接近 1，曲线峰值不随 n 下降；原书图 15.1 的峰值\n")
cat("在 n=10 时约 .55（左）/0.47（右），说明书里用的是另一种复现概率定义，\n")
cat("但书没有给计算细节（问题 214–215）。\n\n")

## 6. R-R 基线与 p0
cat("== 6. R-R 基线与 p0 ==\n")
for (prr in c(0.85, 0.90, 0.95)) {
  cat(sprintf("P_RR=%.2f：p0=80%%×P_RR=%.2f\n", prr, 0.8 * prr))
}
cat("书里的例子：P_RR=90%，p0=72%。80% 这个折扣因子没有给出依据（问题 213）。\n\n")

## 7. 全局生物类似性指数的加权
cat("== 7. 全局指数 P=Σw_iP_i ==\n")
Pi <- c(0.88, 0.92, 0.85, 0.90)
wi <- c(0.30, 0.20, 0.30, 0.20)
sei <- c(0.030, 0.020, 0.040, 0.030)
P <- sum(wi * Pi)
seP <- sqrt(sum((wi * sei)^2))
cat("P_i =", Pi, "；w_i =", wi, "\n")
cat(sprintf("P=%.4f；SE=%.4f；单侧 95%% 下界=%.4f；p0=.72 → %s\n",
            P, seP, P - 1.645 * seP,
            ifelse(P - 1.645 * seP > 0.72, "通过", "不通过")))
cat("权重、域间相关与多重性都没有在书里规定（问题 227）。\n\n")

## 8. QR 方法的覆盖率算术
cat("== 8. QR 方法：均值±kσ 的覆盖率 ==\n")
qr_cov <- function(k, shift, ratio) {
  pnorm(k / ratio - shift) - pnorm(-k / ratio - shift)
}
for (k in c(2, 3)) {
  cat(sprintf("k=%d：同分布 %.4f；均值移 .5σ %.4f；SD 比 1.5 %.4f\n",
              k, qr_cov(k, 0, 1), qr_cov(k, 0.5, 1), qr_cov(k, 0, 1.5)))
}
cat("同分布时 k=2 覆盖 95.45%、k=3 覆盖 99.73%；均值移 .5σ 或 SD 放大 1.5 倍\n")
cat("都会让覆盖率低于 95%/99%，而 QR 方法恰恰假设两者相似（问题 222）。\n\n")

## 9. 表 15.1 的行数
cat("== 9. 表 15.1 的两列行数 ==\n")
chem <- c("Made by chemical synthesis", "Defined structure", "Easy to characterize",
          "Relatively stable", "No issue of immunogenicity", "Usually taken orally",
          "Often prescribed by a general practitioner")
bio <- c("Made by living cells", "Heterogeneous structure",
         "Mixtures of related molecules", "Difficult to characterize", "Variable",
         "Sensitive to environmental conditions such as light and temperature",
         "Issue of immunogenicity", "Usually injected",
         "Usually prescribed by specialists")
cat("化学列", length(chem), "项；生物列", length(bio), "项；差", length(bio) - length(chem),
    "项。\n")
cat("多出的 “Mixtures of related molecules” 在化学列没有对应项（问题 206）。\n\n")

cat("== 完 ==\n")
