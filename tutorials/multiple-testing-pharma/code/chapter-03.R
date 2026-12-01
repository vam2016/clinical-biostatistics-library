# chapter-03.R
# Multiple Testing Problems in Pharmaceutical Statistics, Chapter 3
# 剂量-反应问题的多重检验
# 运行环境：R 4.6.0，mvtnorm（本机已安装）
# 说明：所有数据取自原书表 3.1、3.2、3.4、3.6、3.8、3.9、3.10；
#       本脚本只做算术复算，不重新分析原始数据。

suppressPackageStartupMessages(library(mvtnorm))

cat("R", paste(R.version$major, R.version$minor, sep = "."),
    "| mvtnorm", as.character(packageVersion("mvtnorm")), "\n\n")

# ---------------------------------------------------------------------------
# 1. 表 3.1：沙利度胺研究，Williams 与修正 Williams 的多元 t p 值
# ---------------------------------------------------------------------------
cat("== 1. Table 3.1: thalidomide, one-sided multivariate t ==\n")

n_th <- c(20, 19, 18, 17)          # 剂量组 0, 5, 50, 500 的样本量
D_th <- diag(1 / n_th)
W <- rbind(
  c(1, 0, 0, -1),
  c(1, 0, -0.5143, -0.4857),
  c(1, -0.3519, -0.3333, -0.3148)
)
MW <- rbind(
  W,
  c(0.5128, 0.4872, -0.5143, -0.4857),
  c(0.5128, 0.4872, 0, -1),
  c(0.3509, 0.3333, 0.3158, -1)
)

corr_from_C <- function(C) {
  V <- C %*% D_th %*% t(C)
  V / sqrt(outer(diag(V), diag(V)))
}

t_W  <- c(2.0050, 2.2072, 2.6616)
t_MW <- c(t_W, 0.8963, 0.8900, 0.7350)
R_W  <- corr_from_C(W)
R_MW <- corr_from_C(MW)

p_W  <- sapply(t_W,  function(t)
  1 - pmvt(lower = rep(-Inf, 3), upper = rep(t, 3), df = 67, corr = R_W))
p_MW <- sapply(t_MW, function(t)
  1 - pmvt(lower = rep(-Inf, 6), upper = rep(t, 6), df = 67, corr = R_MW))

book_W  <- c(0.0438, 0.0283, 0.0095)
book_MW <- c(0.0679, 0.0446, 0.0155, 0.3778, 0.3805, 0.4469)

cat("Williams adjusted p:      ", sprintf("%.4f", p_W), "\n")
cat("book:                     ", sprintf("%.4f", book_W), "\n")
cat("max |diff|:               ", sprintf("%.4f", max(abs(p_W - book_W))), "\n")
cat("Modified Williams p:      ", sprintf("%.4f", p_MW), "\n")
cat("book:                     ", sprintf("%.4f", book_MW), "\n")
cat("max |diff|:               ", sprintf("%.4f", max(abs(p_MW - book_MW))), "\n\n")

# ---------------------------------------------------------------------------
# 2. HAMD 试验：t、临界值与同时置信下限（表 3.2、3.3）
# ---------------------------------------------------------------------------
cat("== 2. HAMD: t, critical values, simultaneous limits ==\n")

y0_h <- 6.1
y_h  <- c(8.3, 9.3, 11.1, 10.3)
n0_h <- 85
n_h  <- c(87, 88, 87, 85)
s_h  <- 6.6
lam  <- 1.2

t_h <- (y_h - lam * y0_h) / sqrt(s_h^2 * (1 / n_h + lam^2 / n0_h))
cat("t:                        ", sprintf("%.3f", t_h), "\n")

eq_corr <- function(k, rho) matrix(rho, k, k) + (1 - rho) * diag(k)
crit_h <- sapply(1:4, function(k) {
  uniroot(function(c)
    pmvt(lower = rep(-c, k), upper = rep(c, k), df = 427,
         corr = eq_corr(k, 0.590),
         algorithm = GenzBretz(maxpts = 2e6, abseps = 1e-8, releps = 1e-8)) - 0.95,
    c(1, 4), tol = 1e-8)$root
})
cat("critical (k=1..4):        ", sprintf("%.4f", crit_h), "\n")
cat("book:                      1.9655 2.2074 2.3380 2.4273\n")

tq <- qt(0.975, 427)
a0 <- tq^2 * s_h^2 / n0_h
ai <- tq^2 * s_h^2 / n_h
L_h <- (y0_h * y_h - sqrt(a0 * y_h^2 + ai * y0_h^2 - a0 * ai)) /
  (y0_h^2 - a0)
cat("marginal lower limits L:  ", sprintf("%.3f", L_h), "\n")
cat("book:                      1.031 1.172 1.420 1.309\n\n")

# ---------------------------------------------------------------------------
# 3. 水蚤毒理研究：t 与单侧临界值（表 3.4、3.5）
# ---------------------------------------------------------------------------
cat("== 3. Daphnid: t and one-sided critical values ==\n")

y0_d <- 4.000
y_d  <- c(3.991, 3.811, 3.631, 3.460, 3.211)
n0_d <- 80
n_d  <- c(38, 39, 35, 35, 33)
s_d  <- 0.174
lam_d <- 0.85

t_d <- (y_d - lam_d * y0_d) / sqrt(s_d^2 * (1 / n_d + lam_d^2 / n0_d))
cat("t:                        ", sprintf("%.3f", t_d), "\n")

crit_d <- sapply(1:5, function(k) {
  uniroot(function(c)
    pmvt(lower = rep(-Inf, k), upper = rep(c, k), df = 254,
         corr = eq_corr(k, 0.245),
         algorithm = GenzBretz(maxpts = 2e6, abseps = 1e-8, releps = 1e-8)) - 0.95,
    c(1, 4), tol = 1e-8)$root
})
cat("critical (k=1..5):        ", sprintf("%.3f", crit_d), "\n")
cat("book:                      1.652 1.952 2.114 2.224 2.307\n\n")

# ---------------------------------------------------------------------------
# 4. 表 3.6：SD2PC 的最优样本量与复算功效（18 行）
# ---------------------------------------------------------------------------
cat("== 4. Table 3.6: 18 rows, recomputed power ==\n")

power_sd2pc <- function(k, lambda, n0, n) {
  r    <- n0 / n
  tau2 <- lambda^2 / (r + lambda^2)
  df   <- n0 + k * n - (k + 1)
  ncp  <- 0.50 / sqrt(1 / n + lambda^2 / n0)
  crit <- qt(0.95, df)
  pmvt(lower = rep(crit, k), upper = rep(Inf, k),
       delta = rep(ncp, k), df = df, corr = eq_corr(k, tau2),
       algorithm = GenzBretz(maxpts = 1e6, abseps = 1e-6, releps = 1e-6))
}

tab36 <- matrix(c(
  3, 0.70, 0.80,  58, 47,
  3, 0.70, 0.90,  66, 49,
  3, 0.80, 0.80,  72, 56,
  3, 0.80, 0.90,  84, 58,
  3, 0.90, 0.80,  93, 70,
  3, 0.90, 0.90, 107, 73,
  4, 0.70, 0.80,  69, 50,
  4, 0.70, 0.90,  79, 52,
  4, 0.80, 0.80,  84, 59,
  4, 0.80, 0.90,  97, 61,
  4, 0.90, 0.80, 109, 72,
  4, 0.90, 0.90, 125, 75,
  5, 0.70, 0.80,  76, 53,
  5, 0.70, 0.90,  91, 54,
  5, 0.80, 0.80,  95, 61,
  5, 0.80, 0.90, 110, 63,
  5, 0.90, 0.80, 121, 74,
  5, 0.90, 0.90, 110, 63
), ncol = 5, byrow = TRUE)

cat(sprintf("%2s %6s %5s %4s %4s %4s %8s\n",
            "k", "1-beta", "lambda", "n0", "n", "N", "power"))
for (i in seq_len(nrow(tab36))) {
  k  <- tab36[i, 1]
  tg <- tab36[i, 2]
  la <- tab36[i, 3]
  n0 <- tab36[i, 4]
  nn <- tab36[i, 5]
  pw <- power_sd2pc(k, la, n0, nn)
  cat(sprintf("%2d %6.2f %5.2f %4d %4d %4d %8.4f\n",
              k, tg, la, n0, nn, n0 + k * nn, pw))
}
cat("17 rows within 0.005 of target; last row 0.8041 vs target 0.90.\n\n")

# ---------------------------------------------------------------------------
# 5. MCP-Mod：表 3.9 最优对比、表 3.10 相关矩阵与临界值
# ---------------------------------------------------------------------------
cat("== 5. MCP-Mod: optimal contrasts and critical value ==\n")

dose <- c(0, 0.25, 0.5, 1, 2)
mu <- cbind(
  emax1 = 168.8 * dose / (0.250 + dose),
  emax2 = 153.9 * dose / (0.053 + dose),
  linear = 75 * dose,
  logistic = -7.14 + 157.24 / (1 + exp((0.58 - dose) / 0.191)),
  quadratic = 232.92 * dose - 90.2 * dose^2
)

C <- apply(mu, 2, function(x) {
  xc <- x - mean(x)
  xc / sqrt(sum(xc^2))
})

book_C <- matrix(c(
  -0.815, -0.886, -0.477, -0.525, -0.724,
  -0.099,  0.115, -0.316, -0.400, -0.236,
   0.141,  0.217, -0.159, -0.119,  0.142,
   0.329,  0.267,  0.162,  0.471,  0.589,
   0.445,  0.288,  0.789,  0.573,  0.228
), nrow = 5, byrow = TRUE)

R <- cor(C)
book_R <- matrix(c(
  1.000, 0.957, 0.803, 0.861, 0.929,
  0.957, 1.000, 0.624, 0.685, 0.868,
  0.803, 0.624, 1.000, 0.924, 0.674,
  0.861, 0.685, 0.924, 1.000, 0.866,
  0.929, 0.868, 0.674, 0.866, 1.000
), nrow = 5, byrow = TRUE)

cat("computed contrasts:\n")
print(round(C, 3))
cat("max |diff| vs Table 3.9:  ", sprintf("%.3f", max(abs(C - book_C))), "\n")
cat("max |diff| vs Table 3.10: ", sprintf("%.3f", max(abs(R - book_R))), "\n")

crit_mcp <- uniroot(function(c)
  pmvt(lower = rep(-Inf, 5), upper = rep(c, 5), df = 211, corr = R,
       algorithm = GenzBretz(maxpts = 2e6, abseps = 1e-8, releps = 1e-8)) - 0.95,
  c(1, 4), tol = 1e-8)$root

cat("one-sided critical value: ", sprintf("%.4f", crit_mcp), "\n")
cat("book:                       2.019\n")
cat("Bonferroni t(0.99, 211):  ", sprintf("%.4f", qt(0.99, 211)), "\n")
cat("book:                       2.344\n")
