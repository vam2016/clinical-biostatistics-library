# chapter-09.R — 第 9 章 药物联合试验
# 复算 Loewe 交互指数、Clayton 型联合毒性、表 9.1/9.2/9.3 的合计、
# 潜在 2×2 表、序贯设计的搜索空间收缩。仅使用 base R。
# 运行：Rscript code/chapter-09.R

t0 <- Sys.time()
cat("R version:", R.version.string, "\n")
cat("Start:", format(t0, "%Y-%m-%d %H:%M:%S"), "\n\n")
set.seed(20260901)

## ------------------------------------------------------------------
## 1. Loewe 交互指数
## ------------------------------------------------------------------
cat("== 9.1 Loewe 交互指数：DA=100, DB=50 ==\n")
DA <- 100; DB <- 50
cases <- data.frame(
  dA = c(40, 60, 80),
  dB = c(10, 20, 15)
)
cases$tau <- cases$dA / DA + cases$dB / DB
cases$class <- ifelse(cases$tau < 1, "synergy",
               ifelse(cases$tau > 1, "antagonism", "additivity"))
print(cases, row.names = FALSE)
cat("relative potency rho = DA/DB =", DA / DB, "\n\n")

## ------------------------------------------------------------------
## 2. Clayton 型联合毒性：pi_jk = 1 - {(1-p^a)^-g + (1-q^b)^-g - 1}^(-1/g)
## ------------------------------------------------------------------
clayton <- function(p, q, alpha, beta, gamma) {
  u <- p^alpha; v <- q^beta
  if (gamma < 1e-8) return(1 - (1 - u) * (1 - v))
  1 - ((1 - u)^(-gamma) + (1 - v)^(-gamma) - 1)^(-1 / gamma)
}

cat("== 9.4 Clayton 型模型：p_j 与 q_k 的联合毒性 ==\n")
p <- c(.08, .16, .24, .32, .40)
q <- c(.075, .15, .225, .30)
alpha <- 2; beta <- 2; gamma <- 1.5
pi_mat <- outer(p, q, function(pp, qq) clayton(pp, qq, alpha, beta, gamma))
dimnames(pi_mat) <- list(paste0("A", 1:5), paste0("B", 1:4))
cat("alpha =", alpha, ", beta =", beta, ", gamma =", gamma, "\n")
print(round(pi_mat, 3))

cat("\n三条模型条件：\n")
cat("p=0, q=0.3 ->", round(clayton(0, .3, alpha, beta, gamma), 4),
    "(应等于 q^beta =", round(.3^beta, 4), ")\n")
cat("p=0.3, q=0 ->", round(clayton(.3, 0, alpha, beta, gamma), 4),
    "(应等于 p^alpha =", round(.3^alpha, 4), ")\n")
cat("p=1, q=0.3 ->", round(clayton(1, .3, alpha, beta, gamma), 4), "\n")

cat("\n独立情形 gamma=0：p=0.3, q=0.4 ->",
    round(clayton(.3, .4, 1, 1, 0), 4),
    "(应等于 1-(1-p)(1-q) =", round(1 - .7 * .6, 4), ")\n")

# 目标等值线：在 p,q 网格上找 pi 接近 0.4 的点
grid <- seq(.01, .99, by = .01)
near <- 0
pairs <- character(0)
for (pp in grid) for (qq in grid) {
  if (abs(clayton(pp, qq, 2, 2, 1.5) - .4) < .005) {
    near <- near + 1
    if (length(pairs) < 5) pairs <- c(pairs, sprintf("(%.2f, %.2f)", pp, qq))
  }
}
cat("\nalpha=beta=2, gamma=1.5, phi_T=0.40：网格上 |pi-0.4|<0.005 的点数 =",
    near, "\n")
cat("前几个点：", paste(pairs, collapse = " "), "\n\n")

## ------------------------------------------------------------------
## 3. 表 9.1：Copula 设计的 MTD 选中率合计
## ------------------------------------------------------------------
cat("== 表 9.1：四种情形的 MTD 选中率合计 ==\n")
# 每行是一个情形；4 行 × 5 列，行对应药物 B，列对应药物 A
sel1 <- matrix(c( .9,  .1, 0.0, 0.0, 0.0,
                 10.2, 1.7, 0.1, 0.0, 0.0,
                 24.9,11.6, 1.7, 0.0, 0.0,
                  3.1,19.1, 6.2, 0.3, 0.0), nrow = 4, byrow = TRUE)
sel2 <- matrix(c( 5.0, 1.5, 0.0, 0.0, 0.0,
                 17.6,11.6, 1.4, 0.1, 0.0,
                  7.3,19.2, 9.3, 1.7, 0.1,
                  0.1, 5.1,11.2, 5.0, 0.3), nrow = 4, byrow = TRUE)
sel3 <- matrix(c( 3.8,11.7, 8.5, 1.3, 0.1,
                  0.7, 5.9,12.7, 8.0, 1.2,
                  0.0, 0.7, 3.5,12.0,10.3,
                  0.0, 0.0, 0.3, 3.5,15.8), nrow = 4, byrow = TRUE)
sel4 <- matrix(c(10.2, 8.7, 0.9, 0.0, 0.0,
                  5.3,16.7, 5.9, 0.5, 0.0,
                  0.4, 4.7,14.1, 8.3, 1.0,
                  0.1, 0.2, 5.8,11.5, 5.3), nrow = 4, byrow = TRUE)
mt1 <- rbind(c(3,1), c(4,2))
mt2 <- rbind(c(2,1), c(3,2), c(4,3))
mt3 <- rbind(c(1,2), c(2,3), c(3,4), c(4,5))
mt4 <- rbind(c(1,1), c(2,2), c(3,3), c(4,4))
sels <- list(sel1, sel2, sel3, sel4)
mts  <- list(mt1, mt2, mt3, mt4)
for (s in 1:4) {
  m <- sels[[s]]; ix <- mts[[s]]
  total <- sum(m[ix])
  mx <- which(m == max(m), arr.ind = TRUE)[1, ]
  cat(sprintf("情形 %d：MTD 合计 = %.1f%%；最大单元格 = (B%d,A%d) %.1f%%\n",
              s, total, 5 - mx[1], mx[2], max(m)))
}
cat("\n")

## ------------------------------------------------------------------
## 4. 表 9.2：潜在 2×2 表设计的 MTD 选中率合计
## ------------------------------------------------------------------
cat("== 表 9.2：四种情形的 MTD 选中率合计 ==\n")
t2s1 <- matrix(c(19.9, 8.8, 0.1, 0.0,
                  5.6,21.5, 4.6, 0.2,
                  0.3, 5.3,13.3, 3.7,
                  0.0, 0.3, 5.7,10.3), nrow = 4, byrow = TRUE)
t2s2 <- matrix(c(20.0, 9.4, 0.8, 0.1,
                  3.9,19.9, 6.2, 1.2,
                  0.1, 3.8,13.1, 9.9,
                  0.0, 0.0, 2.6, 8.6), nrow = 4, byrow = TRUE)
t2s3 <- matrix(c( 2.5, 0.3, 0.0, 0.0,
                 27.3, 7.3, 0.2, 0.0,
                  5.5,22.9, 6.8, 0.2,
                  0.0, 5.6,17.5, 2.6), nrow = 4, byrow = TRUE)
t2s4 <- matrix(c( 0.5, 0.1, 0.0, 0.0,
                  7.9, 1.0, 0.2, 0.0,
                 27.1, 8.1, 1.2, 0.1,
                  4.7,22.7, 7.3, 0.6), nrow = 4, byrow = TRUE)
t2mts <- list(rbind(c(1,1), c(2,2), c(3,3), c(4,4)),
              rbind(c(1,1), c(2,2), c(3,3)),
              rbind(c(2,1), c(3,2), c(4,3)),
              rbind(c(3,1), c(4,2)))
t2list <- list(t2s1, t2s2, t2s3, t2s4)
for (s in 1:4) {
  m <- t2list[[s]]; ix <- t2mts[[s]]
  cat(sprintf("情形 %d：MTD 合计 = %.1f%%\n", s, sum(m[ix])))
}
cat("\n")

## ------------------------------------------------------------------
## 5. 表 9.3：I/II 期无缝设计的目标组合选中率与患者份额
## ------------------------------------------------------------------
cat("== 表 9.3：目标剂量组合的选中率与患者份额（n=80） ==\n")
targets <- data.frame(
  scenario = 1:4,
  sel = c(44.5, 67.1, 46.2, 41.8 + 29.8),
  pat = c(21.2, 31.3, 22.3, 20.3 + 15.0)
)
targets$pat_share <- targets$pat / 80 * 100
print(transform(targets,
  sel = sprintf("%.1f%%", sel),
  pat = sprintf("%.1f", pat),
  pat_share = sprintf("%.1f%%", pat_share)), row.names = FALSE)
cat("情形的目标组合数：1, 1, 1, 2。表 9.4 的 mbar =",
    paste(c(4.9, 5.9, 4.2, 5.3), collapse = ", "),
    "；平均 =", round(mean(c(4.9, 5.9, 4.2, 5.3)), 3), "\n\n")

## ------------------------------------------------------------------
## 6. 潜在 2×2 表：四个格子与合并后的“任何毒性”
## ------------------------------------------------------------------
cat("== 9.5 潜在 2×2 表：p=0.3, q=0.4, alpha=beta=1, gamma=1 ==\n")
latent <- function(p, q, alpha, beta, gamma) {
  a <- p^alpha; b <- q^beta
  delta <- (exp(gamma) - 1) / (exp(gamma) + 1)
  p11 <- a * b + a * (1 - a) * b * (1 - b) * delta
  p10 <- a * (1 - b) - a * (1 - a) * b * (1 - b) * delta
  p01 <- (1 - a) * b - a * (1 - a) * b * (1 - b) * delta
  p00 <- (1 - a) * (1 - b) + a * (1 - a) * b * (1 - b) * delta
  c(p11 = p11, p10 = p10, p01 = p01, p00 = p00)
}
cells <- latent(.3, .4, 1, 1, 1)
print(round(cells, 4))
cat("合计 =", round(sum(cells), 6),
    "；任何毒性 = 1 - pi00 =", round(1 - cells["p00"], 4), "\n")
n <- 30; n00 <- 13
cat("若 n=30, n00=13：二项对数似然 =",
    round(dbinom(n00, n, cells["p00"], log = TRUE), 3), "\n")
cat("对比 gamma=0 的独立情形：任何毒性 =",
    round(1 - (1 - .3) * (1 - .4), 4), "\n\n")

## ------------------------------------------------------------------
## 7. 序贯设计：6×3 网格的搜索空间收缩
## ------------------------------------------------------------------
cat("== 9.3 序贯设计：J=6, K=3，中剂量子试验 MTD 为 (A3,B2) ==\n")
J <- 6; K <- 3; jmid <- 3
full <- J * K
low <- J - jmid + 1
high <- jmid
seq_total <- J + low + high
cat("完整网格 =", full, "个组合\n")
cat("中剂量 B2 =", J, "；低剂量 B1 收缩为 A3:A6 =", low,
    "；高剂量 B3 收缩为 A1:A3 =", high, "\n")
cat("序贯方案访问 =", seq_total, "个组合；节省 =", full - seq_total,
    "（", round(100 * (full - seq_total) / full, 1), "%）\n")
cat("若每个组合用 1 个 3 人队列：完整 =", 3 * full,
    "人；序贯 =", 3 * seq_total, "人（上限，不含提前停止）\n\n")

## ------------------------------------------------------------------
## 8. 案例：3×3 联合试验的 Clayton 曲面
## ------------------------------------------------------------------
cat("== 案例：3×3 联合试验（教学构造） ==\n")
p3 <- c(.10, .20, .35); q3 <- c(.12, .24, .40)
phiT <- .33
pi3 <- outer(p3, q3, function(pp, qq) clayton(pp, qq, 1, 1, .5))
dimnames(pi3) <- list(paste0("A", 1:3), paste0("B", 1:3))
print(round(pi3, 4))
idx <- which(abs(pi3 - phiT) == min(abs(pi3 - phiT)), arr.ind = TRUE)[1, ]
cat(sprintf("最接近 phi_T=%.2f 的组合：A%d + B%d，pi=%.4f\n",
            phiT, idx[1], idx[2], pi3[idx[1], idx[2]]))
cat("各组合与目标的绝对差：\n")
print(round(abs(pi3 - phiT), 4))
cat("\n")

cat("Runtime:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 3),
    "s\n")
