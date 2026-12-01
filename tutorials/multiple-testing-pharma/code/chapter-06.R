# ============================================================
# Multiple Testing Problems in Pharmaceutical Statistics
# Chapter 6: Adaptive Designs and Confirmatory Hypothesis Testing
# 复算脚本（base R + mvtnorm）
# 运行环境：R 4.6.0，macOS
# ============================================================

cat(R.version.string, "\n")
suppressPackageStartupMessages(library(mvtnorm))

# ------------------------------------------------------------
# 1. 式 (6.9)：自适应设计 vs 两项独立试验的相对样本量
# ------------------------------------------------------------
r_ratio <- function(h, alpha, beta) {
  z_a  <- qnorm(1 - alpha)
  z_b  <- qnorm(1 - beta)
  z_ah <- qnorm(1 - alpha / h)
  ((h - 1) + 2 * ((z_ah + z_b) / (z_a + z_b))^2) / (h + 3)
}

cat("\n== 1. 式 (6.9) 相对样本量 r ==\n")
cat(sprintf("%4s %10s %10s\n", "h", "beta=0.2", "beta=0.1"))
for (h in 2:6) {
  cat(sprintf("%4d %10.4f %10.4f\n", h, r_ratio(h, .025, .2), r_ratio(h, .025, .1)))
}
cat(sprintf("h=3, beta=0.1 (90%% power): r = %.4f\n", r_ratio(3, .025, .1)))
cat(sprintf("h=3, beta=0.2 (80%% power): r = %.4f\n", r_ratio(3, .025, .2)))

# ------------------------------------------------------------
# 2. 案例 6.5.1：第一阶段 p 值与组合检验
# ------------------------------------------------------------
# 式 (6.16)：两比例比较的有效得分统计量
p_score <- function(rj, r0, n) {
  pbar <- (rj + r0) / 2
  z <- sqrt(n) * (rj - r0) / sqrt(2 * pbar * (1 - pbar))
  1 - pnorm(z)
}

cat("\n== 2. 案例 6.5.1：由应答率复算第一阶段 p 值 ==\n")
p1_hat <- p_score(.22, .21, 140)
p2_hat <- p_score(.30, .21, 140)
p3_hat <- p_score(.36, .21, 140)
cat(sprintf("p1 = %.4f  (原书 0.419)\n", p1_hat))
cat(sprintf("p2 = %.4f  (原书 0.032)\n", p2_hat))
cat(sprintf("p3 = %.4f  (原书 0.0027)\n", p3_hat))

# 原书采用的第一阶段 p 值
p_book <- c(p1 = 0.419, p2 = 0.032, p3 = 0.0027)

# Simes 校正 p 值：对任意子集 I
simes <- function(p) {
  m <- length(p)
  ps <- sort(p)
  min(m * ps / seq_len(m))
}

Cinv <- function(p1, p2, w1 = 1 / sqrt(2), w2 = 1 / sqrt(2)) {
  1 - pnorm(w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2))
}

cat("\n== 2b. 用原书 p 值复算 Simes 交集 p 值与组合检验 ==\n")
I_list <- list(
  "H123" = c("p1", "p2", "p3"),
  "H12"  = c("p1", "p2"),
  "H13"  = c("p1", "p3"),
  "H23"  = c("p2", "p3"),
  "H1"   = "p1",
  "H2"   = "p2",
  "H3"   = "p3"
)
pI1 <- sapply(I_list, function(nm) simes(p_book[nm]))
pI2 <- c(H123 = 0.0102, H12 = 0.0102, H13 = 0.0102, H23 = 0.0102,
         H1 = 0.0102, H2 = 0.0102, H3 = 0.0102)
Cval <- Cinv(pI1, pI2)
print(round(data.frame(pI1 = pI1, pI2 = pI2, C = Cval), 4))
cat(sprintf("H2 的调整 p 值 = max(C over I containing H2) = %.4f\n",
            max(Cval[c("H123", "H12", "H23", "H2")])))

# ------------------------------------------------------------
# 3. 案例 6.5.1：置信下界（式 6.15）
# ------------------------------------------------------------
p_mu <- function(mu, rj, r0, n) {
  1 - pnorm(sqrt(n) * (rj - r0 - mu) / sqrt(rj * (1 - rj) + r0 * (1 - r0)))
}

bound <- function(cval, adj = c("bonferroni", "sidak")) {
  adj <- match.arg(adj)
  f <- function(mu) {
    p1 <- p_mu(mu, .30, .21, 140)
    p2 <- p_mu(mu, .31, .19, 140)
    p1 <- if (adj == "bonferroni") min(1, 3 * p1) else 1 - (1 - p1)^3
    Cinv(p1, p2) - cval
  }
  uniroot(f, c(-0.5, 0.5))$root
}

cat("\n== 3. 案例 6.5.1：应答率差的置信下界 ==\n")
cat(sprintf("97.5%% Bonferroni 下界: %.4f (原书 0.016)\n", bound(.025, "bonferroni")))
cat(sprintf("97.5%% Sidak 下界:      %.4f\n", bound(.025, "sidak")))
cat(sprintf("50%% Bonferroni 点估计:  %.4f (原书 0.061)\n", bound(.5, "bonferroni")))
cat(sprintf("50%% Sidak 点估计:       %.4f (原书 0.078)\n", bound(.5, "sidak")))
cat(sprintf("未调整点估计:           %.4f (原书 0.105)\n", ((.30 - .21) + (.31 - .19)) / 2))

# ------------------------------------------------------------
# 4. 案例 6.5.2：权重与 O'Brien-Fleming 边界
# ------------------------------------------------------------
cat("\n== 4. 案例 6.5.2：权重与 OBF 边界 ==\n")
events <- c(170, 551, 918)
w <- sqrt(diff(c(0, events)) / tail(events, 1))
cat(sprintf("w = (%.4f, %.4f, %.4f), sum(w^2) = %.4f\n", w[1], w[2], w[3], sum(w^2)))
cat("累积信息分数 f = (", paste(sprintf("%.4f", cumsum(w^2)), collapse = ", "), ")\n", sep = "")

u <- c(4.970, 2.644, 1.984)
t <- cumsum(w^2)
S <- outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
diag(S) <- 1
p1 <- pnorm(-u[1])
p2 <- pmvnorm(lower = c(-Inf, u[2]), upper = c(u[1], Inf),
              mean = c(0, 0), corr = S[1:2, 1:2])[1]
p3 <- pmvnorm(lower = c(-Inf, -Inf, u[3]), upper = c(u[1], u[2], Inf),
              mean = c(0, 0, 0), corr = S)[1]
cat(sprintf("名义 alpha: (%.6f, %.6f, %.6f)\n", pnorm(-u)[1], pnorm(-u)[2], pnorm(-u)[3]))
cat(sprintf("各次消耗:   (%.6f, %.6f, %.6f)\n", p1, p2, p3))
cat(sprintf("总消耗:     %.6f\n", p1 + p2 + p3))

# ------------------------------------------------------------
# 5. 基于观测效应的朴素样本量重估：I 类错误膨胀
# ------------------------------------------------------------
cat("\n== 5. 朴素样本量重估的 I 类错误率 ==\n")
set.seed(20261102)
Nsim <- 500000
n1_ssr <- 50
nmax <- 1e6
za <- qnorm(.975)
zb <- qnorm(.8)
# 独立增量表示：Z1 来自第一阶段，Z2 来自第二阶段新增样本
Z1 <- rnorm(Nsim)
Npg <- pmin(pmax(n1_ssr * ((za + zb) / abs(Z1))^2, n1_ssr), nmax)
Z2 <- rnorm(Nsim)
ZN <- (sqrt(n1_ssr) * Z1 + sqrt(Npg - n1_ssr) * Z2) / sqrt(Npg)
cat(sprintf("alpha=0.05, n1=50, nmax/n1 -> Inf: 模拟 I 类错误 = %.5f (原书 0.07998)\n",
            mean(abs(ZN) > za)))

# ------------------------------------------------------------
# 6. 表 6.3：两阶段治疗选择设计的运行特性
# ------------------------------------------------------------
cat("\n== 6. 表 6.3 模拟（每种情形 200,000 次）==\n")

n1 <- 140   # 每阶段每组 140 人
sim_design <- function(rates, N = 200000) {
  # rates = (placebo, T1, T2, T3)
  x1 <- sapply(rates, function(p) rbinom(N, n1, p))
  r1 <- x1 / n1
  pbar <- (r1[, 2:4] + r1[, 1]) / 2
  Z1 <- sqrt(n1) * (r1[, 2:4] - r1[, 1]) / sqrt(2 * pbar * (1 - pbar))
  P1 <- 1 - pnorm(Z1)

  elig <- P1 <= .15
  anyelig <- rowSums(elig) > 0
  sel <- max.col(-P1, ties.method = "first")
  sel[!anyelig] <- NA

  x2 <- sapply(rates, function(p) rbinom(N, n1, p))
  r2 <- x2 / n1
  pbar2 <- (r2[, 2:4] + r2[, 1]) / 2
  Z2 <- sqrt(n1) * (r2[, 2:4] - r2[, 1]) / sqrt(2 * pbar2 * (1 - pbar2))
  P2 <- 1 - pnorm(Z2)

  srt <- t(apply(P1, 1, sort))
  triple <- pmin(3 * srt[, 1], 1.5 * srt[, 2], srt[, 3])
  pair <- function(a, b) pmin(2 * pmin(a, b), pmax(a, b))

  maxP <- matrix(NA_real_, N, 3)
  for (j in 1:3) {
    k <- setdiff(1:3, j)[1]
    l <- setdiff(1:3, j)[2]
    maxP[, j] <- pmax(P1[, j], pair(P1[, j], P1[, k]),
                      pair(P1[, j], P1[, l]), triple)
  }
  C <- 1 - pnorm((qnorm(1 - maxP) + qnorm(1 - P2)) / sqrt(2))

  rej <- matrix(FALSE, N, 3)
  for (j in 1:3) rej[, j] <- !is.na(sel) & sel == j & C[, j] < .025

  c(select_any = mean(anyelig),
    select1 = mean(sel == 1, na.rm = TRUE) * mean(anyelig),
    select2 = mean(sel == 2, na.rm = TRUE) * mean(anyelig),
    select3 = mean(sel == 3, na.rm = TRUE) * mean(anyelig),
    rej_any = mean(rowSums(rej) > 0),
    rej1 = mean(rej[, 1]), rej2 = mean(rej[, 2]), rej3 = mean(rej[, 3]),
    EN = 4 * n1 + 2 * n1 * mean(anyelig))
}

scenarios <- list(
  "0" = c(.20, .20, .20, .20),
  "1" = c(.20, .22, .25, .35),
  "2" = c(.20, .22, .25, .32),
  "3" = c(.20, .22, .25, .29)
)

book <- data.frame(
  scenario = 0:3,
  sel_any = c(.306, .970, .918, .828),
  sel1 = c(.107, .006, .019, .044),
  sel2 = c(.102, .033, .085, .171),
  sel3 = c(.097, .931, .815, .612),
  rej_any = c(.021, .920, .765, .520),
  rej1 = c(.007, .002, .005, .011),
  rej2 = c(.007, .018, .041, .075),
  rej3 = c(.007, .901, .720, .434),
  EN = c(646, 832, 817, 792)
)

sims <- t(sapply(scenarios, sim_design))
out <- data.frame(
  scenario = 0:3,
  sel_any = sprintf("%.3f (%.3f)", sims[, "select_any"], book$sel_any),
  sel1 = sprintf("%.3f (%.3f)", sims[, "select1"], book$sel1),
  sel2 = sprintf("%.3f (%.3f)", sims[, "select2"], book$sel2),
  sel3 = sprintf("%.3f (%.3f)", sims[, "select3"], book$sel3),
  rej_any = sprintf("%.3f (%.3f)", sims[, "rej_any"], book$rej_any),
  rej1 = sprintf("%.3f (%.3f)", sims[, "rej1"], book$rej1),
  rej2 = sprintf("%.3f (%.3f)", sims[, "rej2"], book$rej2),
  rej3 = sprintf("%.3f (%.3f)", sims[, "rej3"], book$rej3),
  EN = sprintf("%.0f (%.0f)", sims[, "EN"], book$EN)
)
cat("格式：模拟值（原书表 6.3）\n")
print(out, row.names = FALSE)

cat("\n== 完成 ==\n")
