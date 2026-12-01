# chapter-01.R -- 第 1 章案例复算与教学模拟
# 运行环境：R 4.6.0 (2026-04-24)，base R，无外部包
# 数据：AZT 母婴传播试验的 2x2 表来自原书第 3 页（Connor et al., 1994）
# 模拟：randomized play-the-winner 为教学构造，不是原书数据

t0 <- Sys.time()

## 1. AZT 试验：13/180 vs 40/183 --------------------------------
a <- 13; n1 <- 180
c <- 40; n2 <- 183
p1 <- a / n1
p2 <- c / n2
rd <- p1 - p2
se_rd <- sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
rr <- p1 / p2
or <- (a / (n1 - a)) / (c / (n2 - c))

cat("AZT: p1 =", sprintf("%.6f", p1), " p2 =", sprintf("%.6f", p2), "\n")
cat("risk difference =", sprintf("%.6f", rd),
    " 95% CI [", sprintf("%.6f", rd - 1.96 * se_rd), ",",
    sprintf("%.6f", rd + 1.96 * se_rd), "]\n")
cat("relative risk =", sprintf("%.6f", rr),
    " odds ratio =", sprintf("%.6f", or), "\n")

ft <- fisher.test(matrix(c(a, n1 - a, c, n2 - c), nrow = 2, byrow = TRUE))
cat("Fisher exact p =", format.pval(ft$p.value, digits = 6),
    " odds ratio estimate =", sprintf("%.6f", ft$estimate), "\n")

pt <- prop.test(c(a, c), c(n1, n2), correct = FALSE)
cat("prop.test chi-square p =", format.pval(pt$p.value, digits = 6), "\n")

## 2. randomized play-the-winner 模拟 ---------------------------
## 教学构造：A 的真实应答率 0.2，B 为 0.5；N = 200
sim_rpw <- function(n = 200, pA = 0.2, pB = 0.5) {
  bA <- 1; bB <- 1; na <- 0; nb <- 0; fails <- 0
  for (i in seq_len(n)) {
    toB <- runif(1) < bB / (bA + bB)
    p <- if (toB) pB else pA
    success <- runif(1) < p
    if (toB) nb <- nb + 1 else na <- na + 1
    if (!success) fails <- fails + 1
    if (success) {
      if (toB) bB <- bB + 1 else bA <- bA + 1
    } else {
      if (toB) bA <- bA + 1 else bB <- bB + 1
    }
  }
  c(na = na, nb = nb, fails = fails)
}

sim_eq <- function(n = 200, pA = 0.2, pB = 0.5) {
  na <- 0; nb <- 0; fails <- 0
  for (i in seq_len(n)) {
    toB <- runif(1) < 0.5
    p <- if (toB) pB else pA
    if (toB) nb <- nb + 1 else na <- na + 1
    if (runif(1) >= p) fails <- fails + 1
  }
  c(na = na, nb = nb, fails = fails)
}

set.seed(20260101)
R <- 1000
rpw <- t(replicate(R, sim_rpw()))
eq  <- t(replicate(R, sim_eq()))

cat("\nRPW simulation (1000 reps, N=200, pA=0.2, pB=0.5):\n")
cat("mean allocated to B =", sprintf("%.4f", mean(rpw[, "nb"])),
    " MC SE =", sprintf("%.4f", sd(rpw[, "nb"]) / sqrt(R)), "\n")
cat("mean failures       =", sprintf("%.4f", mean(rpw[, "fails"])),
    " MC SE =", sprintf("%.4f", sd(rpw[, "fails"]) / sqrt(R)), "\n")
cat("equal randomization:\n")
cat("mean allocated to B =", sprintf("%.4f", mean(eq[, "nb"])),
    " MC SE =", sprintf("%.4f", sd(eq[, "nb"]) / sqrt(R)), "\n")
cat("mean failures       =", sprintf("%.4f", mean(eq[, "fails"])),
    " MC SE =", sprintf("%.4f", sd(eq[, "fails"]) / sqrt(R)), "\n")

elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("\nelapsed =", sprintf("%.3f", elapsed), "sec\n")
cat("R version:", R.version.string, "\n")
