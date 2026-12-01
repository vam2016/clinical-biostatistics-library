# ============================================================
# 第 28 章  富集设计：将治疗针对选定的亚人群
# Jennison & Turnbull (2026), Chapter 28, 印刷页 516-540
# R 4.6.0, 2026-11-05
#
# 本脚本复算：
#   1. 表 28.2 的 15 个交集假设：Simes 分阶段 P、组合 Z/P、
#      校正后组合 P；
#   2. 表 28.3 的四个两阶段富集试验示例：Dunnett 型
#      信息性置信下限；
#   3. 图 28.4 的模拟：选择阈值 ell1 下的 FWER 膨胀。
# 所有随机模拟固定种子 20261105。
# ============================================================

simes <- function(p) {
  m <- length(p)
  min(sort(p) * m / seq_len(m))
}

# 加权反正态组合：w1^2 + w2^2 = 1
wgt <- sqrt(0.5)

combine <- function(p1, p2) {
  z <- wgt * qnorm(1 - p1) + wgt * qnorm(1 - p2)
  c(Z = z, P = 1 - pnorm(z))
}

# Dunnett 型 P 值：
#   P_D(z, rho) = Pr{max(Z1, Z2) >= z},
#   (Z1,Z2) ~ N(0,0;1,1;rho)
# = 1 - Pr(Z1 < z, Z2 < z)
# = 1 - int_{-inf}^{z} phi(u) Phi((z - rho u)/sqrt(1-rho^2)) du
PD <- function(z, rho = sqrt(0.5)) {
  if (!is.finite(z)) return(if (z > 0) 0 else 1)
  f <- function(u) dnorm(u) * pnorm((z - rho * u) / sqrt(1 - rho^2))
  1 - integrate(f, -9, z, rel.tol = 1e-12, subdivisions = 1000)$value
}
PD <- Vectorize(PD)

# ------------------------------------------------------------
# 1. 表 28.1 / 28.2：两阶段、四个亚人群
# ------------------------------------------------------------
P1 <- c(0.20, 0.10, 0.03, 0.03)
P2 <- c(NA,   0.11, 0.08, 0.03)
Istar <- c(2, 3, 4)
subsets <- list(
  c(1), c(2), c(3), c(4),
  c(1,2), c(1,3), c(1,4), c(2,3), c(2,4), c(3,4),
  c(1,2,3), c(1,2,4), c(1,3,4), c(2,3,4),
  c(1,2,3,4)
)
lab <- function(J) paste0("{", paste(J, collapse = ","), "}")

tab282 <- do.call(rbind, lapply(subsets, function(J) {
  p1 <- simes(P1[J])
  J2 <- intersect(J, Istar)
  if (length(J2) == 0) {
    return(data.frame(J = lab(J), p1 = p1, p2 = NA, Z = NA, P = NA,
                      rejected = NA))
  }
  p2 <- simes(P2[J2])
  cc <- combine(p1, p2)
  data.frame(J = lab(J), p1 = p1, p2 = p2, Z = cc["Z"], P = cc["P"],
             rejected = cc["P"] <= 0.025, row.names = NULL)
}))

cat("== 表 28.2：交集假设 ==\n")
print(tab282, row.names = FALSE, digits = 6)

# 校正后组合 P 值：max{P_J : i in J}
adjP <- sapply(2:4, function(i) {
  vals <- tab282$P[vapply(subsets, function(J) i %in% J, logical(1))]
  max(vals, na.rm = TRUE)
})
names(adjP) <- paste0("H", 2:4)
cat("\n== 校正后组合 P 值 ==\n")
print(adjP, digits = 8)

# 与书中表 28.2 的 3 位小数对照
bookZ <- c(1.77, 2.32, 2.66, 1.46, 2.09, 2.43, 1.97, 2.20, 2.43, 1.82, 2.05, 2.30, 2.15, 2.05)
bookP <- c(0.038, 0.010, 0.004, 0.072, 0.018, 0.008, 0.025, 0.014, 0.008,
           0.035, 0.020, 0.011, 0.016, 0.020)
cat("\n== 与书中表 28.2 的差异（Z, P）==\n")
print(data.frame(
  J = tab282$J[-1],
  Z_diff = round(tab282$Z[-1], 3) - bookZ,
  P_diff = round(tab282$P[-1], 3) - bookP
), row.names = FALSE)

# ------------------------------------------------------------
# 2. 表 28.3：信息性置信下限
# ------------------------------------------------------------
lambda <- 0.5
# Z_S^(k)(theta) 与 Z_F^(k)(theta) 的定义见 (28.6.3) 前后
ZS1 <- function(theta, est, info) (est - theta) * sqrt(info)
ZF1 <- function(theta, est, info) (est - theta) * sqrt(info)

# 富集时：只用到 theta_S 的第 2 阶段信息
ci_enrich <- function(est1, info1, est2, info2, alpha = 0.025) {
  f <- function(th) {
    wgt * qnorm(1 - PD(ZS1(th, est1, info1))) +
      wgt * ZS1(th, est2, info2) - qnorm(1 - alpha)
  }
  uniroot(f, c(-2, 1.6), tol = 1e-11)$root
}

# 未富集：S 与 F 各自用两阶段 Dunnett 型组合
ci_two <- function(est1, info1, est2, info2, alpha = 0.025) {
  f <- function(th) {
    wgt * qnorm(1 - PD(ZS1(th, est1, info1))) +
      wgt * qnorm(1 - PD(ZS1(th, est2, info2))) - qnorm(1 - alpha)
  }
  uniroot(f, c(-2, 1.6), tol = 1e-11)$root
}

# 例 1：富集
ci1_S <- ci_enrich(1.1, 2.5, 0.8, 5.0)
# 例 1 的 Simes/Bonferroni 对照：P_SF = 2 P_S
ci1_S_simes <- uniroot(function(th) {
  wgt * qnorm(2 * pnorm(ZS1(th, 1.1, 2.5)) - 1) +
    wgt * ZS1(th, 0.8, 5.0) - qnorm(0.975)
}, c(-2, 1.0), tol = 1e-11)$root

# 例 2：不富集；S 与 F 均用两阶段
ci2_S <- ci_two(1.3, 2.5, 1.0, 2.5)
ci2_F <- ci_two(0.85, 5.0, 0.65, 5.0)
# 例 3
ci3_S <- ci_two(1.3, 2.5, 1.0, 2.5)
ci3_F <- ci_two(0.85, 5.0, 0.55, 5.0)
# 例 4
ci4_S <- ci_two(1.3, 2.5, 1.0, 2.5)
ci4_F <- ci_two(0.85, 5.0, 0.35, 5.0)

cat("\n== 表 28.3：97.5% 上限置信下限 ==\n")
cat(sprintf("例 1 富集：theta_L,S = %.6f（Simes 对照 %.6f）\n", ci1_S, ci1_S_simes))
cat(sprintf("例 2 不富集：theta_L,S = %.6f, theta_L,F = %.6f\n", ci2_S, ci2_F))
cat(sprintf("例 3 不富集：theta_L,S = %.6f, theta_L,F = %.6f\n", ci3_S, ci3_F))
cat(sprintf("例 4 不富集：theta_L,S = %.6f, theta_L,F = %.6f\n", ci4_S, ci4_F))

naive <- c(
  ex1_S = (1.1 * 2.5 + 0.8 * 5.0) / 7.5,
  ex2_S = (1.3 * 2.5 + 1.0 * 2.5) / 5.0,
  ex2_F = (0.85 * 5.0 + 0.65 * 5.0) / 10.0,
  ex3_F = (0.85 * 5.0 + 0.55 * 5.0) / 10.0,
  ex4_F = (0.85 * 5.0 + 0.35 * 5.0) / 10.0
)
cat("\n== 未调整 MLE ==\n")
print(naive, digits = 6)

# 数值积分交叉核对：P_D 与 mvtnorm
if (requireNamespace("mvtnorm", quietly = TRUE)) {
  zz <- 1.534
  rho <- sqrt(0.5)
  p_mv <- 1 - mvtnorm::pmvnorm(
    upper = c(zz, zz),
    corr = matrix(c(1, rho, rho, 1), 2)
  )
  cat(sprintf("\nP_D 交叉核对：integrate = %.10f, mvtnorm = %.10f\n",
              PD(zz), as.numeric(p_mv)))
}

# ------------------------------------------------------------
# 3. 图 28.4：选择阈值与 FWER
# ------------------------------------------------------------
set.seed(20261105)
B <- 400000
p <- 3
ell1 <- 0.7962
Zmat <- matrix(rnorm(B * p), B, p)
selected <- Zmat >= ell1
any_sel <- rowSums(selected) > 0
Zstar <- rep(-Inf, B)
for (b in seq_len(B)) {
  if (any_sel[b]) {
    Zstar[b] <- sum(Zmat[b, selected[b, ]]) / sqrt(sum(selected[b, ]))
  }
}

u_grid <- seq(1.5, 3.2, by = 0.01)
rej <- vapply(u_grid, function(u) mean(Zstar >= u), numeric(1))
single <- 1 - pnorm(u_grid)

cat("\n== 图 28.4 模拟 ==\n")
cat(sprintf("P(至少保留一个亚组) = %.6f\n", mean(any_sel)))
for (u in c(1.96, 2.2414, 2.5204, 2.7625)) {
  cat(sprintf("u = %.4f：有选择 P(reject) = %.6f；无选择单阶段 = %.6f\n",
              u, mean(Zstar >= u), 1 - pnorm(u)))
}
cat(sprintf("M&T u1 = 2.7625 的条件拒绝率（给定至少保留一个）= %.6f\n",
            mean(Zstar[any_sel] >= 2.7625)))

# ------------------------------------------------------------
# 4. 导出 CSV 与 JS
# ------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
write.csv(tab282, "data/ch28-table282.csv", row.names = FALSE)
write.csv(data.frame(
  example = 1:4,
  enriched = c(TRUE, FALSE, FALSE, FALSE),
  naive_S = c(naive["ex1_S"], naive["ex2_S"], naive["ex2_S"], naive["ex2_S"]),
  naive_F = c(NA, naive["ex2_F"], naive["ex3_F"], naive["ex4_F"]),
  lower_S = c(ci1_S, ci2_S, ci3_S, ci4_S),
  lower_F = c(NA, ci2_F, ci3_F, ci4_F)
), "data/ch28-ci.csv", row.names = FALSE)
write.csv(data.frame(u = u_grid, p_selected = rej, p_single = single),
          "data/ch28-threshold.csv", row.names = FALSE)

# CI 曲线（供图 28.3）
theta_grid <- seq(-0.35, 1.6, by = 0.01)
curve_for <- function(est1, info1, est2, info2, type = c("two", "enrich")) {
  type <- match.arg(type)
  if (type == "enrich") {
    vapply(theta_grid, function(th) {
      wgt * qnorm(1 - PD(ZS1(th, est1, info1))) +
        wgt * ZS1(th, est2, info2)
    }, numeric(1))
  } else {
    vapply(theta_grid, function(th) {
      wgt * qnorm(1 - PD(ZS1(th, est1, info1))) +
        wgt * qnorm(1 - PD(ZS1(th, est2, info2)))
    }, numeric(1))
  }
}
curve1S <- curve_for(1.1, 2.5, 0.8, 5.0, "enrich")
curve2S <- curve_for(1.3, 2.5, 1.0, 2.5, "two")
curve2F <- curve_for(0.85, 5.0, 0.65, 5.0, "two")
curve3F <- curve_for(0.85, 5.0, 0.55, 5.0, "two")
curve4F <- curve_for(0.85, 5.0, 0.35, 5.0, "two")

json_tab <- lapply(seq_len(nrow(tab282)), function(i) {
  r <- tab282[i, ]
  list(J = r$J, p1 = r$p1, p2 = ifelse(is.na(r$p2), NA, r$p2),
       Z = ifelse(is.na(r$Z), NA, r$Z), P = ifelse(is.na(r$P), NA, r$P),
       rejected = ifelse(is.na(r$rejected), NA, r$rejected))
})

js <- c(
  "/* 由 code/chapter-28.R 生成；2026-11-05；原书表 28.2/28.3 与教学模拟 */",
  "window.CH28 = {",
  "  alpha: 0.025,",
  sprintf("  adjusted: %s,", jsonlite::toJSON(as.list(round(adjP, 8)), auto_unbox = TRUE)),
  sprintf("  table282: %s,", jsonlite::toJSON(json_tab, auto_unbox = TRUE, na = "null", digits = 8)),
  "  ci: {",
  sprintf("    theta: %s,", jsonlite::toJSON(theta_grid, auto_unbox = FALSE, digits = 8)),
  sprintf("    ex1S: %s,", jsonlite::toJSON(curve1S, auto_unbox = FALSE, digits = 8)),
  sprintf("    ex2S: %s,", jsonlite::toJSON(curve2S, auto_unbox = FALSE, digits = 8)),
  sprintf("    ex2F: %s,", jsonlite::toJSON(curve2F, auto_unbox = FALSE, digits = 8)),
  sprintf("    ex3F: %s,", jsonlite::toJSON(curve3F, auto_unbox = FALSE, digits = 8)),
  sprintf("    ex4F: %s,", jsonlite::toJSON(curve4F, auto_unbox = FALSE, digits = 8)),
  sprintf("    lowerS: %s,", jsonlite::toJSON(round(c(ci1_S, ci2_S, ci3_S, ci4_S), 8), auto_unbox = FALSE)),
  sprintf("    lowerF: %s,", jsonlite::toJSON(round(c(NA, ci2_F, ci3_F, ci4_F), 8), auto_unbox = FALSE)),
  sprintf("    naiveS: %s,", jsonlite::toJSON(round(c(naive[1], naive[2], naive[2], naive[2]), 8), auto_unbox = FALSE)),
  sprintf("    naiveF: %s,", jsonlite::toJSON(round(c(NA, naive[3], naive[4], naive[5]), 8), auto_unbox = FALSE)),
  "    enriched: [true, false, false, false]",
  "  },",
  "  threshold: {",
  sprintf("    u: %s,", jsonlite::toJSON(u_grid, auto_unbox = FALSE, digits = 6)),
  sprintf("    pSelected: %s,", jsonlite::toJSON(rej, auto_unbox = FALSE, digits = 8)),
  sprintf("    pSingle: %s,", jsonlite::toJSON(single, auto_unbox = FALSE, digits = 8)),
  sprintf("    anySelected: %.8f,", mean(any_sel)),
  sprintf("    ell1: %.4f,", ell1),
  sprintf("    u1: %.4f,", 2.7625),
  sprintf("    uSimple: %.4f,", 2.2414),
  sprintf("    uNaive: %.4f,", 1.96),
  sprintf("    seed: %d,", 20261105),
  sprintf("    B: %d", B),
  "  }",
  "};"
)
writeLines(js, "assets/ch28-data.js")

cat("\n已写出 data/ch28-table282.csv、data/ch28-ci.csv、data/ch28-threshold.csv 与 assets/ch28-data.js\n")
