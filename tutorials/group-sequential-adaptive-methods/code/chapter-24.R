# 第 24 章复算：基于治疗效应期中估计的样本量重新评估
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 方法：精确正态积分、Simpson 网格、一维数值求根/寻优；不使用模拟。
# 依赖：仅 base R。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

cat("== 24.1 固定样本量与示例设置 ==\n")
alpha <- 0.025; beta <- 0.10; sigma2 <- 100; delta <- 5
nf <- 2 * (qnorm(1 - alpha) + qnorm(1 - beta))^2 * sigma2 / delta^2
cat(sprintf("alpha=%.3f, power=%.1f, sigma2=%g, delta=%g: nf=%.4f per arm\n",
            alpha, 1 - beta, sigma2, delta, nf))

cat("\n== 24.2.1 Burman & Sonesson 极端例子 ==\n")
alpha_bs <- 0.05; sigma2_bs <- 0.5; nf_bs <- 1000; n1_bs <- 100
w1_bs <- sqrt(n1_bs / nf_bs); w2_bs <- sqrt((nf_bs - n1_bs) / nf_bs)
z1_bs <- -0.03 * sqrt(n1_bs / (2 * sigma2_bs))
z2_bs <- 2.5 * sqrt(1 / (2 * sigma2_bs))
comb_bs <- w1_bs * z1_bs + w2_bs * z2_bs
theta_bar <- (n1_bs * (-0.03) + 2.5) / (n1_bs + 1)
naive_bs <- theta_bar / sqrt(2 * sigma2_bs / (n1_bs + 1))
cat(sprintf("w1=%.6f, w2=%.6f, Z1=%.4f, Z2=%.4f, combo=%.4f\n",
            w1_bs, w2_bs, z1_bs, z2_bs, comb_bs))
cat(sprintf("overall theta=%.6f, naive Z=%.6f\n", theta_bar, naive_bs))
thr <- (qnorm(1 - alpha_bs) - w1_bs * z1_bs) / w2_bs
for (th in c(0, 0.05, 0.08)) {
  cat(sprintf("  conditional rejection prob at theta=%.2f: %.6f\n",
              th, pnorm(thr - th, lower.tail = FALSE)))
}

cat("\n== 24.2.4 Chen-DeMets-Lan 示例 ==\n")
n1 <- 42; n2 <- 42; theta1 <- 3.2
z1 <- theta1 / sqrt(2 * sigma2 / n1)
cp_ex <- function(n2, theta) {
  pnorm(z1 * sqrt(n1 / n2) + theta * sqrt(n2 / (2 * sigma2)) -
          qnorm(1 - alpha) * sqrt((n1 + n2) / n2))
}
cat(sprintf("z1=%.6f, CP at theta=theta1 with n2=42: %.6f\n", z1, cp_ex(42, theta1)))
cat(sprintf("CP >= 0.5 iff z1 >= z_alpha*sqrt(n1/(n1+n2)) = %.6f\n",
            qnorm(1 - alpha) * sqrt(n1 / (n1 + 42))))
theta2 <- 2.7
theta_bar1 <- (n1 * theta1 + n2 * theta2) / (n1 + n2)
z_fixed1 <- theta_bar1 / sqrt(2 * sigma2 / (n1 + n2))
cat(sprintf("Scenario 1: overall theta=%.6f, Z=%.6f\n", theta_bar1, z_fixed1))
n2b <- 63
theta_ml <- (n1 * theta1 + n2b * theta2) / (n1 + n2b)
z_wald <- theta_ml / sqrt(2 * sigma2 / (n1 + n2b))
z2b <- theta2 / sqrt(2 * sigma2 / n2b)
z_comb <- (z1 + z2b) / sqrt(2)
cat(sprintf("Scenario 2: MLE=%.6f, Wald Z=%.6f, Z2=%.6f, combo Z=%.6f\n",
            theta_ml, z_wald, z2b, z_comb))
theta2c <- 2.35
theta_mlc <- (n1 * theta1 + n2b * theta2c) / (n1 + n2b)
z_waldc <- theta_mlc / sqrt(2 * sigma2 / (n1 + n2b))
z2c <- theta2c / sqrt(2 * sigma2 / n2b)
z_combc <- (z1 + z2c) / sqrt(2)
cat(sprintf("At theta2=2.35: Wald Z=%.6f, combo Z=%.6f\n", z_waldc, z_combc))

cat("\n== 24.5 希望区设计：边界与规则 ==\n")
s2 <- 7.5^2
m1 <- 208; m20 <- 234; nt <- 442
nmax <- 884; m2s <- nmax - m1
w1 <- sqrt(m1 / nt); w2 <- sqrt((nt - m1) / nt)
zalpha <- qnorm(1 - alpha)
cp_mp <- function(z1, m2, theta) {
  pnorm(z1 * sqrt(m1 / m2) + theta * sqrt(m2 / (4 * s2)) -
          zalpha * sqrt((m1 + m2) / m2))
}
cp_hat <- function(z1, m2) cp_mp(z1, m2, z1 * sqrt(4 * s2 / m1))
zl <- uniroot(function(z) cp_hat(z, m20) - 0.365, c(0, 3))$root
zm <- uniroot(function(z) cp_hat(z, m20) - 0.5, c(0, 3))$root
zu <- uniroot(function(z) cp_hat(z, m20) - 0.8, c(0, 3))$root
zswitch <- uniroot(function(z) cp_hat(z, m2s) - 0.8, c(0, 3))$root + 1e-4
cat(sprintf("ZL=%.6f (CP=.365), ZM=%.6f (CP=.5), ZU=%.6f (CP=.8)\n", zl, zm, zu))
cat(sprintf("theta-hat at these z: %.6f, %.6f, %.6f\n",
            zl * sqrt(4 * s2 / m1), zm * sqrt(4 * s2 / m1), zu * sqrt(4 * s2 / m1)))
cat(sprintf("switch to m2*=676 at z=%.6f\n", zswitch))
cat(sprintf("book ZL formula with nmax=884: %.6f; with nmax=844: %.6f\n",
            zalpha * (sqrt(m2s * nt) - sqrt(m20 * nmax)) /
              (sqrt(m2s * m1) - sqrt(m20 * m1)),
            zalpha * (sqrt(m2s * nt) - sqrt(m20 * 844)) /
              (sqrt(m2s * m1) - sqrt(m20 * m1))))

# 上希望区反解 m2(z1)
zup <- seq(zswitch, zu - 1e-4, length.out = 300)
mup <- sapply(zup, function(z) uniroot(function(m) cp_hat(z, m) - 0.8,
                                        c(m20, m2s))$root)
mp_m2 <- function(z1) {
  ifelse(z1 >= zu, m20,
         ifelse(z1 >= zswitch, approx(zup, mup, xout = z1, rule = 2)$y,
                ifelse(z1 >= zl, m2s, m20)))
}

# JT 设计：Gain = CP - gamma*(m2-208)/(4 sigma^2)，gamma=0.2449
# 只对超过管线 208 人的新增样本计费；与 CP-gamma*m2/(4 sigma^2) 只差常数。
gamma <- 0.2449 / (4 * s2)
cp_jt <- function(z1, m2, theta) {
  pnorm((w1 * z1 + theta * sqrt(m2 / (4 * s2)) * w2 - zalpha) / w2)
}
m2_grid <- 208:676
gain_grid <- outer(seq(-6, 8, by = 0.005), m2_grid,
                   function(z, m) cp_jt(z, m, 1.6) - gamma * (m - 208))
z_grid <- seq(-6, 8, by = 0.005)
jt_m2 <- function(z1) m2_grid[max.col(gain_grid, ties.method = "first")][
  findInterval(z1, z_grid)]
# findInterval 在 z1 落在网格外时钳制
jt_vec <- function(z) {
  idx <- findInterval(z, z_grid); idx <- pmin(pmax(idx, 1), length(z_grid))
  m2_grid[max.col(gain_grid, ties.method = "first")][idx]
}
mp_vec <- function(z) mp_m2(z)

cat("\nMP/JT 规则（z1, theta-hat, N_MP, N_JT）：\n")
for (z in c(1.92, 1.73, 1.54, 1.35, 1.15, 0.5, 0.4, 0.396, 0.38, 0)) {
  cat(sprintf("  %6.3f  %6.3f  %6.1f  %6.1f\n", z, z * sqrt(4 * s2 / m1),
              m1 + mp_vec(z), m1 + jt_vec(z)))
}

cat("\n== 24.5.2 运行特性（精确积分）==\n")
simpson_w_grid <- simpson_w(z_grid)
mean_z <- function(theta) theta * sqrt(m1 / (4 * s2))
power_mp <- function(theta) sum(simpson_w_grid * cp_mp(z_grid, mp_vec(z_grid), theta) *
                                  dnorm(z_grid, mean_z(theta)))
en_mp <- function(theta) sum(simpson_w_grid * (m1 + mp_vec(z_grid)) *
                               dnorm(z_grid, mean_z(theta)))
power_jt <- function(theta) sum(simpson_w_grid * cp_jt(z_grid, jt_vec(z_grid), theta) *
                                 dnorm(z_grid, mean_z(theta)))
en_jt <- function(theta) sum(simpson_w_grid * (m1 + jt_vec(z_grid)) *
                               dnorm(z_grid, mean_z(theta)))
power_fixed <- function(theta, N) pnorm(theta * sqrt(N / (4 * s2)) - zalpha)
for (th in c(0, 0.8, 1.0, 1.2, 1.6, 1.9, 2.0)) {
  cat(sprintf("theta=%.2f: fixed442 %.4f/%.0f, fixed490 %.4f/%.0f, MP %.4f/%.0f, JT %.4f/%.0f\n",
              th, power_fixed(th, 442), 442, power_fixed(th, 490), 490,
              power_mp(th), en_mp(th), power_jt(th), en_jt(th)))
}
cat(sprintf("JT max N on rule grid: %.0f\n", max(m1 + jt_vec(z_grid))))

# 曲线网格（供交互图）
theta_grid <- seq(-1, 4, by = 0.05)
curve_power_442 <- power_fixed(theta_grid, 442)
curve_power_490 <- power_fixed(theta_grid, 490)
curve_power_mp <- sapply(theta_grid, power_mp)
curve_power_jt <- sapply(theta_grid, power_jt)
curve_en_mp <- sapply(theta_grid, en_mp)
curve_en_jt <- sapply(theta_grid, en_jt)

# 规则网格（theta-hat）
th_grid <- seq(-1, 4, by = 0.02)
z_of_th <- th_grid / sqrt(4 * s2 / m1)
N_mp <- m1 + mp_vec(z_of_th)
N_jt <- m1 + jt_vec(z_of_th)

# ---------- 导出图数据 ----------
dir.create("data", showWarnings = FALSE)
fmt <- function(x, d = 6) paste(sprintf(paste0("%.", d, "f"), x), collapse = ",")
js <- c(
  "window.CH24 = {",
  sprintf("  example: {nf:%.6f, z1:%.6f, cp:%.6f, thetaBar:%.6f, zFixed:%.6f, mle:%.6f, zWald:%.6f, z2:%.6f, zComb:%.6f, zWald235:%.6f, zComb235:%.6f},",
          nf, z1, cp_ex(42, theta1), theta_bar1, z_fixed1, theta_ml, z_wald,
          z2b, z_comb, z_waldc, z_combc),
  sprintf("  bs: {z1:%.6f, z2:%.6f, zComb:%.6f, thetaBar:%.6f, zNaive:%.6f},",
          z1_bs, z2_bs, comb_bs, theta_bar, naive_bs),
  sprintf("  zone: {m1:%d, m20:%d, nt:%d, nmax:%d, m2s:%d, zL:%.6f, zM:%.6f, zU:%.6f, zSwitch:%.6f, w1:%.6f, w2:%.6f, gamma:%.8f},",
          m1, m20, nt, nmax, m2s, zl, zm, zu, zswitch, w1, w2, gamma),
  sprintf("  rule: {thetaHat:[%s], Nmp:[%s], Njt:[%s]},",
          fmt(th_grid, 3), fmt(N_mp, 2), fmt(N_jt, 2)),
  sprintf("  curves: {theta:[%s], power442:[%s], power490:[%s], powerMP:[%s], powerJT:[%s], enMP:[%s], enJT:[%s]},",
          fmt(theta_grid, 3), fmt(curve_power_442, 6), fmt(curve_power_490, 6),
          fmt(curve_power_mp, 6), fmt(curve_power_jt, 6),
          fmt(curve_en_mp, 3), fmt(curve_en_jt, 3)),
  "  notes: {bookCP:0.564, bookPower16:0.657, bookPower19:0.8, bookZ1BS:-0.03}",
  "};"
)
writeLines(js, "assets/ch24-data.js")
write.csv(data.frame(theta = theta_grid, power442 = curve_power_442,
                     power490 = curve_power_490, powerMP = curve_power_mp,
                     powerJT = curve_power_jt, enMP = curve_en_mp,
                     enJT = curve_en_jt),
          "data/ch24-curves.csv", row.names = FALSE)
cat("\n已写出 data/ch24-curves.csv 与 assets/ch24-data.js\n")
