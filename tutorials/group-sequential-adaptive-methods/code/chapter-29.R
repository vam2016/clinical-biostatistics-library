# ============================================================
# 第 29 章  自适应无缝设计：以中间与长期生存终点为例
# Jennison & Turnbull (2026), Chapter 29, 印刷页 541-550
# R 4.6.0, 2026-11-05
#
# 本脚本复算：
#   1. 表 29.1：三种交集检验（合并数据、Simes、Dunnett）
#      在 Ⅱ 期的 P(1) 与 E(Gain)；
#   2. 表 29.2：自适应设计与非自适应设计的 P(1)、P(2)、
#      E(Gain)；
#   3. 表 29.3：PFS 效应比例 gamma 与 PFS 事件比例 xi
#      的敏感性；
#   4. 组合权重 w1=w2=sqrt(2) 的后果（原书笔误，
#      正确值为 1/sqrt(2)）。
#
# 模拟设定（原书 §29.3；未写明处见讲义问题记录 140）：
#   (Z1^(1), Z2^(1), Y1, Y2) ~ N(mu, S)
#   mu = (theta1*sqrt(n1/4), theta2*sqrt(n1/4),
#         psi1*sqrt(m/4), psi2*sqrt(m/4))
#   Corr(Z1,Z2)=Corr(Y1,Y2)=0.5, Corr(Zi,Yi)=rho=0.6,
#   Corr(Z1,Y2)=Corr(Z2,Y1)=0.5*rho=0.3（教学假设）。
#   n1=200 个 Ⅱ 期 OS 事件/比较，m=200 个 PFS 事件/比较，
#   n2=300 个 Ⅲ 期 OS 事件/比较（由 600 总事件反推）。
# 所有随机模拟固定种子 20261105。
# ============================================================

suppressPackageStartupMessages(library(mvtnorm))

set.seed(20261105)

alpha <- 0.025
zc <- qnorm(1 - alpha)
rho <- 0.6
n1 <- 200
m1 <- 200
n2 <- 300
w_correct <- 1 / sqrt(2)

# 4 维协方差：Z1, Z2, Y1, Y2
S4 <- matrix(c(
  1,   0.5, rho, 0.3,
  0.5, 1,   0.3, rho,
  rho, 0.3, 1,   0.5,
  0.3, rho, 0.5, 1
), 4, 4)

# ------------------------------------------------------------
# Dunnett 型 P 值：P_D(z) = Pr{max(Z1,Z2) > z}
#   (Z1,Z2) ~ N(0,0;1,1;0.5)
# 预先在网格上积分，再用线性插值，避免 10^6 次 integrate。
# ------------------------------------------------------------
PD0 <- function(z, r = 0.5) {
  if (!is.finite(z)) return(if (z > 0) 0 else 1)
  1 - integrate(
    function(u) dnorm(u) * pnorm((z - r * u) / sqrt(1 - r^2)),
    -9, z, rel.tol = 1e-10, subdivisions = 1000
  )$value
}

z_grid <- seq(-8, 8, by = 0.002)
pd_grid <- vapply(z_grid, PD0, numeric(1))

PDfast <- function(z) {
  approx(z_grid, pd_grid, xout = pmin(pmax(z, -8), 8), rule = 2)$y
}

# Simes 交集 Z：P12 = min{2 min(P1,P2), max(P1,P2)}
z12_simes <- function(z1, z2) {
  p1 <- 1 - pnorm(z1)
  p2 <- 1 - pnorm(z2)
  qnorm(1 - pmin(2 * pmin(p1, p2), pmax(p1, p2)))
}

# Dunnett 交集 Z：P12 = Pr{max(Z1,Z2) > max(z1,z2)}
z12_dunnett <- function(z1, z2) {
  qnorm(1 - PDfast(pmax(z1, z2)))
}

# ------------------------------------------------------------
# 自适应设计的一次模拟
#   t1,t2   : OS 对数风险比
#   ps1,ps2 : PFS 对数风险比
#   m       : PFS 事件数/比较（= 200 * xi）
#   method  : "simes" 或 "dunnett"
#   ww      : 组合权重；正确值 1/sqrt(2)
# ------------------------------------------------------------
sim_adaptive <- function(t1, t2, ps1, ps2, m,
                         B = 1e6, method = "dunnett",
                         ww = w_correct) {
  mu <- c(
    t1 * sqrt(n1 / 4), t2 * sqrt(n1 / 4),
    ps1 * sqrt(m / 4), ps2 * sqrt(m / 4)
  )
  X <- rmvnorm(B, mu, S4)
  Z1 <- X[, 1]; Z2 <- X[, 2]
  Y1 <- X[, 3]; Y2 <- X[, 4]

  # 按 PFS 选择：选 Y 较大者
  sel1 <- Y1 >= Y2

  z12 <- if (method == "simes") z12_simes(Z1, Z2) else z12_dunnett(Z1, Z2)
  zs2 <- rnorm(B, ifelse(sel1, t1, t2) * sqrt(n2 / 4), 1)

  c1 <- ww * ifelse(sel1, Z1, Z2) + ww * zs2
  c12 <- ww * z12 + ww * zs2
  rej <- c1 >= zc & c12 >= zc

  p1 <- mean(sel1 & rej)
  p2 <- mean(!sel1 & rej)
  c(P1 = p1, P2 = p2, E = t1 * p1 + t2 * p2)
}

# ------------------------------------------------------------
# 非自适应设计：三臂全程随机，600 个 OS 事件，
# 等分配 => 每个比较 400 个事件，Z ~ N(theta*10, 1)。
# 终点用 Dunnett 交集检验 + 闭合程序。
# ------------------------------------------------------------
sim_nonadaptive <- function(t1, t2, B = 1e6) {
  S2 <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  X <- rmvnorm(B, c(t1 * 10, t2 * 10), S2)
  Z1 <- X[, 1]; Z2 <- X[, 2]
  z12 <- z12_dunnett(Z1, Z2)

  h1 <- Z1 >= zc & z12 >= zc
  h2 <- Z2 >= zc & z12 >= zc
  p1 <- mean(h1 & Z1 > Z2)
  p2 <- mean(h2 & Z2 > Z1)
  c(P1 = p1, P2 = p2, E = t1 * p1 + t2 * p2)
}

# ------------------------------------------------------------
# 1. 表 29.1：三种交集检验
#    合并数据列的原书数值没有足够的模拟模型说明，无法复现，
#    这里只把原书数值记录下来（见问题记录 141）。
# ------------------------------------------------------------
theta2 <- c(0, 0.1, 0.2, 0.25, 0.295)

tab291 <- data.frame(
  theta2 = theta2,
  pooled_P1 = c(0.78, 0.79, 0.69, 0.59, 0.48),
  pooled_E  = c(0.234, 0.239, 0.238, 0.251, 0.276),
  simes_P1 = NA_real_, simes_E = NA_real_,
  dunnett_P1 = NA_real_, dunnett_E = NA_real_
)

for (i in seq_along(theta2)) {
  rs <- sim_adaptive(0.3, theta2[i], 0.3, theta2[i], m1, method = "simes")
  rd <- sim_adaptive(0.3, theta2[i], 0.3, theta2[i], m1, method = "dunnett")
  tab291$simes_P1[i] <- rs["P1"]
  tab291$simes_E[i]  <- rs["E"]
  tab291$dunnett_P1[i] <- rd["P1"]
  tab291$dunnett_E[i]  <- rd["E"]
}

cat("== 表 29.1：交集检验（100 万次模拟）==\n")
print(tab291, row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 2. 表 29.2：自适应 vs 非自适应
# ------------------------------------------------------------
tab292 <- data.frame(
  theta2 = theta2,
  non_P1 = NA_real_, non_P2 = NA_real_, non_E = NA_real_,
  ada_P1 = NA_real_, ada_P2 = NA_real_, ada_E = NA_real_
)

for (i in seq_along(theta2)) {
  a <- sim_adaptive(0.3, theta2[i], 0.3, theta2[i], m1, method = "dunnett")
  n <- sim_nonadaptive(0.3, theta2[i])
  tab292$ada_P1[i] <- a["P1"]; tab292$ada_P2[i] <- a["P2"]; tab292$ada_E[i] <- a["E"]
  tab292$non_P1[i] <- n["P1"]; tab292$non_P2[i] <- n["P2"]; tab292$non_E[i] <- n["E"]
}

cat("\n== 表 29.2：自适应 vs 非自适应 ==\n")
print(tab292, row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 3. 表 29.3：gamma 与 xi 的敏感性
#    psi_i = gamma * theta_i, PFS 事件总数 = xi * 300,
#    每个比较的 PFS 事件 m = (2/3) * xi * 300 = 200 * xi。
#    非自适应设计不用 PFS，故其 P(1),P(2),E 恒为
#    theta1=0.3, theta2=0.1 的非自适应值。
# ------------------------------------------------------------
gamma <- c(1.5, 1.2, 1.0, 0.9, 0.8, 0.7, 0.6)
xi <- c(1.2, 1.1, 1.0, 0.9, 0.8, 0.7, 0.6)

tab293 <- data.frame(
  gamma = gamma, xi = xi,
  non_P1 = NA_real_, non_P2 = NA_real_, non_E = NA_real_,
  ada_P1 = NA_real_, ada_P2 = NA_real_, ada_E = NA_real_
)

non_ref <- sim_nonadaptive(0.3, 0.1)

for (i in seq_along(gamma)) {
  a <- sim_adaptive(0.3, 0.1, gamma[i] * 0.3, gamma[i] * 0.1, 200 * xi[i])
  tab293$ada_P1[i] <- a["P1"]; tab293$ada_P2[i] <- a["P2"]; tab293$ada_E[i] <- a["E"]
}

tab293$non_P1 <- non_ref["P1"]
tab293$non_P2 <- non_ref["P2"]
tab293$non_E  <- non_ref["E"]

cat("\n== 表 29.3：gamma / xi 敏感性 ==\n")
print(tab293, row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 4. 组合权重检查
#    原书 §29.3 写 w1=w2=sqrt(2)，但 w1^2+w2^2=1 要求
#    w1=w2=1/sqrt(2)。若真用 sqrt(2)，单个组合检验的
#    Ⅰ 类错误为 Pr{C >= 1.96}，C ~ N(0,4)。
#    再模拟 CTP 在 H0 下的 FWER。
# ------------------------------------------------------------
typeI_wrong <- 1 - pnorm(zc / 2)
typeI_right <- 1 - pnorm(zc)

set.seed(20261105)
wrong <- sim_adaptive(0, 0, 0, 0, m1, B = 2e5, ww = sqrt(2))

cat("\n== 组合权重检查 ==\n")
cat(sprintf("w=1/sqrt(2)：单检验 Ⅰ 类 = %.6f\n", typeI_right))
cat(sprintf("w=sqrt(2)  ：单检验 Ⅰ 类 = %.6f\n", typeI_wrong))
cat(sprintf("w=sqrt(2)  ：H0 下 CTP 的 P1=%.4f, P2=%.4f, 合计=%.4f\n",
            wrong["P1"], wrong["P2"], wrong["P1"] + wrong["P2"]))

# ------------------------------------------------------------
# 5. 导出
# ------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
write.csv(tab291, "data/ch29-table291.csv", row.names = FALSE)
write.csv(tab292, "data/ch29-table292.csv", row.names = FALSE)
write.csv(tab293, "data/ch29-table293.csv", row.names = FALSE)

json_291 <- list(
  theta2 = theta2,
  pooled = list(P1 = tab291$pooled_P1, E = tab291$pooled_E),
  simes = list(P1 = tab291$simes_P1, E = tab291$simes_E),
  dunnett = list(P1 = tab291$dunnett_P1, E = tab291$dunnett_E)
)
json_292 <- list(
  theta2 = theta2,
  non = list(P1 = tab292$non_P1, P2 = tab292$non_P2, E = tab292$non_E),
  ada = list(P1 = tab292$ada_P1, P2 = tab292$ada_P2, E = tab292$ada_E)
)
json_293 <- list(
  gamma = gamma, xi = xi,
  non = list(P1 = tab293$non_P1, P2 = tab293$non_P2, E = tab293$non_E),
  ada = list(P1 = tab293$ada_P1, P2 = tab293$ada_P2, E = tab293$ada_E)
)

js <- c(
  "/* 由 code/chapter-29.R 生成；2026-11-05；原书表 29.1-29.3 与教学模拟 */",
  "window.CH29 = {",
  "  alpha: 0.025,",
  sprintf("  table291: %s,", jsonlite::toJSON(json_291, auto_unbox = TRUE, digits = 6, na = "null")),
  sprintf("  table292: %s,", jsonlite::toJSON(json_292, auto_unbox = TRUE, digits = 6, na = "null")),
  sprintf("  table293: %s,", jsonlite::toJSON(json_293, auto_unbox = TRUE, digits = 6, na = "null")),
  "  weight: {",
  sprintf("    right: %.6f,", typeI_right),
  sprintf("    wrong: %.6f,", typeI_wrong),
  sprintf("    fwerWrong: %.6f", wrong["P1"] + wrong["P2"]),
  "  }",
  "};"
)
writeLines(js, "assets/ch29-data.js")

cat("\n已写出 data/ch29-table291.csv、ch29-table292.csv、ch29-table293.csv 与 assets/ch29-data.js\n")
