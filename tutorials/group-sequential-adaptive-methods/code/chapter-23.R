# 第 23 章复算：自适应组合检验
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 方法：精确正态/卡方积分、Simpson 网格；不使用模拟。
# 依赖：仅 base R。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

cat("== 23.1 合并 P 值 ==\n")
p1 <- 0.060; p2 <- 0.055
prod_p <- p1 * p2
cut <- exp(-qchisq(0.975, df = 4) / 2)
stat <- -2 * log(prod_p)
p_fisher <- pchisq(stat, df = 4, lower.tail = FALSE)
z1 <- qnorm(1 - p1); z2 <- qnorm(1 - p2)
z_comb <- (z1 + z2) / sqrt(2)
p_invnorm <- pnorm(z_comb, lower.tail = FALSE)
p_max <- max(p1, p2)^2
cat(sprintf("p1=%.3f p2=%.3f, product=%.6f, cutoff=%.6f\n", p1, p2, prod_p, cut))
cat(sprintf("Fisher stat=%.4f, overall p=%.4f\n", stat, p_fisher))
cat(sprintf("Z1=%.4f Z2=%.4f, combined Z=%.4f, p=%.4f\n", z1, z2, z_comb, p_invnorm))
cat(sprintf("max-P: max=%.3f, overall p=%.6f, alpha^(1/2)=%.6f\n",
            max(p1, p2), p_max, sqrt(0.025)))

cat("\n== 23.4 截断两阶段设计的常数 ==\n")
trunc_chi <- function(alpha, c1, d1) {
  c2 <- (alpha - c1) / log(d1 / c1)
  c(c1 = c1, d1 = d1, c2 = c2,
    area = c1 + c2 * log(d1 / c1),
    c_alpha = exp(-qchisq(1 - alpha, df = 4) / 2))
}
cat("alpha=.2, c1=.4a, d1=.7:\n"); print(round(trunc_chi(.2, .08, .7), 6))
cat("alpha=.025, c1=.4a, d1=.45:\n"); print(round(trunc_chi(.025, .01, .45), 6))

# 截断反正态设计的总体 I 类错误
trunc_norm_type1 <- function(alpha, a1, b1, b2, w1 = 1/sqrt(2)) {
  w2 <- sqrt(1 - w1^2)
  f <- function(z) (1 - pnorm((b2 - w1 * z) / w2)) * dnorm(z)
  (1 - pnorm(b1)) + integrate(f, a1, b1, rel.tol = 1e-10)$value
}
# alpha=.2：c1=.25α、d1=.66，等价于 b1=Φ^-1(1-c1)、a1=Φ^-1(1-d1)
a1_20 <- qnorm(1 - 0.66)
b1_20 <- qnorm(1 - 0.25 * 0.2)
b2_20 <- uniroot(function(b) trunc_norm_type1(.2, a1_20, b1_20, b) - .2,
                 c(-5, 5), tol = 1e-10)$root
# alpha=.025：书中给定 a1=Φ^-1(.65)、b1=Φ^-1(1-.25α)、b2=Φ^-1(1-.0218)
# 书中的 a1 应为负值：a1=Φ^-1(.35)=-Φ^-1(.65)，否则 d1=1-Φ(a1)=.35 与图不符
a1_025 <- qnorm(0.35)
b1_025 <- qnorm(1 - 0.25 * 0.025)
b2_book <- qnorm(1 - 0.0218)
b2_025 <- uniroot(function(b) trunc_norm_type1(.025, a1_025, b1_025, b) - .025,
                  c(-5, 5), tol = 1e-10)$root
cat(sprintf("alpha=.2: a1=%.4f b1=%.4f exact b2=%.4f, type I=%.6f\n",
            a1_20, b1_20, b2_20, trunc_norm_type1(.2, a1_20, b1_20, b2_20)))
cat(sprintf("alpha=.025: a1=%.4f b1=%.4f exact b2=%.4f, type I=%.6f\n",
            a1_025, b1_025, b2_025, trunc_norm_type1(.025, a1_025, b1_025, b2_025)))
cat(sprintf("book b2=%.4f gives type I=%.6f\n",
            b2_book, trunc_norm_type1(.025, a1_025, b1_025, b2_book)))

cat("\n== 23.6 CRP 固定样本例子 ==\n")
N <- 200; n1 <- 120
A_crp <- function(z1) pnorm((z1 * sqrt(n1) - 1.96 * sqrt(N)) / sqrt(N - n1))
for (p in c(.01, .025, .05, .10, .20, .50)) {
  cat(sprintf("p1=%.3f: z1=%.4f, A=%.6f\n", p, qnorm(1 - p), A_crp(qnorm(1 - p))))
}

cat("\n== 23.7 自适应下的 I 类错误：naive vs LW ==\n")
# 计划 I1=1, I2=2；若 Z1>=1 则实际 I2=1.5，否则 I2=4
naive_tail <- function(z1) {
  I2 <- ifelse(z1 >= 1, 1.5, 4)
  pnorm((1.96 - z1 / sqrt(I2)) / sqrt(1 - 1 / I2), lower.tail = FALSE)
}
t1_naive <- integrate(function(z) naive_tail(z) * dnorm(z), -Inf, Inf,
                      rel.tol = 1e-10)$value
# LW: w1=w2=1/sqrt(2)，组合统计量在零下恒为 N(0,1)
t1_lw <- pnorm(1.96, lower.tail = FALSE)
cat(sprintf("naive type I=%.6f; LW type I=%.6f\n", t1_naive, t1_lw))

cat("\n== 23.8.3 MLE 偏倚：两阶段自适应样本量例子 ==\n")
sigma2 <- 9; n1 <- 70; sd1 <- sqrt(2 * sigma2 / n1)
n2_of <- function(x) ifelse(x < 0.5, 210, 70)
bias_fun <- function(theta) {
  integrate(function(x) n1 * (x - theta) / (n1 + n2_of(x)) *
              dnorm(x, mean = theta, sd = sd1), -Inf, Inf, rel.tol = 1e-10)$value
}
th <- seq(-1, 2.5, by = 0.5)
bias <- sapply(th, bias_fun)
cat(sprintf("sd of stage-1 estimate=%.4f, bound=%.4f\n", sd1, 0.4 * sd1))
print(data.frame(theta = th, bias = round(bias, 4)), row.names = FALSE)
th_grid <- seq(-1.5, 3, length.out = 91)
bias_grid <- sapply(th_grid, bias_fun)
cat(sprintf("max abs bias on grid=%.4f at theta=%.3f\n",
            max(abs(bias_grid)), th_grid[which.max(abs(bias_grid))]))

# 无偏凸组合在若干 theta 处的方差（u=1/2）
var_unb <- function(theta) {
  # 数值积分 E[(u(x-theta)+(1-u)(y-theta))^2]，y 与 x 独立，n2 依赖 x
  u <- 0.5
  integrate(function(x) {
    v2 <- 2 * sigma2 / n2_of(x)
    ((u * (x - theta))^2 + (1 - u)^2 * v2) * dnorm(x, theta, sd1)
  }, -Inf, Inf, rel.tol = 1e-10)$value
}
cat(sprintf("Var(unbiased, u=.5) at theta=0: %.4f\n", var_unb(0)))

cat("\n== 23.9 RCI 数值例子 ==\n")
w <- 1 / sqrt(2); I1 <- 1; I2 <- 2
th1 <- 1.0; th2 <- 1.2; ck <- 1.96
center <- (w * sqrt(I1) * th1 + w * sqrt(I2) * th2) / (w * sqrt(I1) + w * sqrt(I2))
half <- sqrt(w^2 + w^2) / (w * sqrt(I1) + w * sqrt(I2)) * ck
cat(sprintf("center=%.4f, half-width=%.4f, CI=(%.4f, %.4f)\n",
            center, half, center - half, center + half))

# ---------- 导出图数据 ----------
dir.create("data", showWarnings = FALSE)
write.csv(data.frame(theta = th_grid, bias = bias_grid),
          "data/ch23-bias.csv", row.names = FALSE)

fmt <- function(x, d = 6) paste(sprintf(paste0("%.", d, "f"), x), collapse = ",")
js <- c(
  "window.CH23 = {",
  sprintf("  example: {p1:%.6f, p2:%.6f, product:%.8f, cutoff:%.8f, fisherP:%.8f, z1:%.6f, z2:%.6f, zComb:%.6f, invNormP:%.8f, maxP:%.8f},",
          p1, p2, prod_p, cut, p_fisher, z1, z2, z_comb, p_invnorm, p_max),
  sprintf("  truncated: {a20:%.6f, b120:%.6f, b220:%.6f, type120:%.8f, a025:%.6f, b1025:%.6f, b2025:%.6f, b2book:%.6f, type1025:%.8f, typeBook:%.8f, c20:%.6f, c2025:%.6f},",
          a1_20, b1_20, b2_20, trunc_norm_type1(.2, a1_20, b1_20, b2_20),
          a1_025, b1_025, b2_025, b2_book, trunc_norm_type1(.025, a1_025, b1_025, b2_025),
          trunc_norm_type1(.025, a1_025, b1_025, b2_book),
          trunc_chi(.2, .08, .7)["c2"], trunc_chi(.025, .01, .45)["c2"]),
  sprintf("  crp: {N:%d, n1:%d, zCrit:%.6f},", N, n1, 1.96),
  sprintf("  adapt: {naiveType1:%.8f, lwType1:%.8f},", t1_naive, t1_lw),
  sprintf("  bias: {theta:[%s], bias:[%s], sd1:%.6f, bound:%.6f, maxBias:%.6f},",
          fmt(th_grid, 4), fmt(bias_grid), sd1, 0.4 * sd1, max(abs(bias_grid))),
  sprintf("  rci: {center:%.6f, half:%.6f},", center, half),
  "  notes: {bookFisherP:0.022, bookInvNormP:0.013}",
  "};"
)
writeLines(js, "assets/ch23-data.js")
cat("\n已写出 data/ch23-bias.csv 与 assets/ch23-data.js\n")
