# =====================================================================
# chapter-10.R  第 10 章 生存数据下的自适应设计  复算脚本
# 教学实现，不是原书代码
#
# 依赖：R >= 4.0；mvtnorm（用于二维/三维正态矩形概率）
# 原书 10.4 节的 rpact 输出为截图；本脚本按 (10.1)–(10.7) 与第 9 章
# 的分阶段排序独立重算，不冒充 rpact 的运行结果。
# =====================================================================

cat("=====================================================================\n")
cat(" chapter-10.R  第 10 章 生存数据下的自适应设计  复算脚本\n")
cat(" 教学实现，不是原书代码\n")
cat("=====================================================================\n\n")

## == 0. 环境 ==========================================================
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
suppressPackageStartupMessages(library(mvtnorm))
cat("mvtnorm", as.character(packageVersion("mvtnorm")),
    "；rpact 未安装，10.4 的示例按公式重算\n\n")

## == 1. 设计常数：三阶段 OF，单侧 alpha=0.025，120 事件 ==============
cat("== 1. 设计常数（三阶段 OF，单侧 0.025，计划 40/80/120 事件）==\n")
K <- 3
alpha <- 0.025
rho <- c(40, 80, 120)

corr_mat <- function(K) {
  S <- matrix(0, K, K)
  for (i in 1:K) for (j in 1:K) S[i, j] <- sqrt(min(i, j) / max(i, j))
  S
}
S3 <- corr_mat(K)

# OF 族：u_k = c * sqrt(K/k)。c 使单侧总水平为 alpha。
of_exit <- function(c, a = alpha) {
  u <- c * sqrt(K / (1:K))
  1 - pmvnorm(lower = rep(-Inf, K), upper = u, mean = rep(0, K),
              sigma = S3, algorithm = Miwa())[1]
}
c_of <- uniroot(function(c) of_exit(c) - alpha, c(1.5, 4), tol = 1e-12)$root
u_of <- c_of * sqrt(K / (1:K))
cat(sprintf("  c_OF = %.6f；u = (%.6f, %.6f, %.6f)\n", c_of, u_of[1], u_of[2], u_of[3]))
cat(sprintf("  水平核验 1 - F(u) = %.8f（应 0.025）\n", of_exit(c_of)))
cat("  即书中示例的 OF 边界 (3.471, 2.454, 2.004)；按 u_k = c*sqrt(3/k) 形状，c=2.0040。\n\n")

## == 2. (10.1)–(10.3) 的恒等关系 ======================================
cat("== 2. (10.1)–(10.3)：计划事件数下的恒等关系 ==\n")
w <- sqrt(diff(c(0, rho))) / sqrt(rho[K])   # 固定权重 w_k=sqrt(rho_k-rho_{k-1})/sqrt(rho_K)
W <- sqrt(cumsum(w^2))
cat(sprintf("  固定权重 w = (%.6f, %.6f, %.6f)；累计 W = (%.6f, %.6f, %.6f)\n",
            w[1], w[2], w[3], W[1], W[2], W[3]))
z_demo <- c(-1.20, -0.85, -0.60)
LR_demo <- cumsum(sqrt(diff(c(0, rho))) * z_demo) / sqrt(rho)
zt_demo <- cumsum(w * z_demo) / W
cat(sprintf("  取 z = (%.2f, %.2f, %.2f)：LR = (%.6f, %.6f, %.6f)\n",
            z_demo[1], z_demo[2], z_demo[3], LR_demo[1], LR_demo[2], LR_demo[3]))
cat(sprintf("  Z~                = (%.6f, %.6f, %.6f)\n", zt_demo[1], zt_demo[2], zt_demo[3]))
cat(sprintf("  max |Z~ - LR| = %.2e（按 (10.2)/(10.3) 应恒为 0）\n\n",
            max(abs(zt_demo - LR_demo))))

## == 3. 第一阶段示例：41 事件，LR1 = -1.865 ==========================
cat("== 3. 第一阶段（41 事件，LR1 = -1.865，p1 = 0.0311）==\n")
d1 <- 41; z1 <- -1.865
p1 <- pnorm(z1)                       # 方向：omega<1，负值有益
omhat <- exp(z1 / sqrt(d1) * 2)       # (10.5)，r=1
cat(sprintf("  分阶段 p1 = Phi(-1.865) = %.6f（书中 0.0311）\n", p1))
cat(sprintf("  (10.5) 未调整估计 omega_hat = exp(2*LR1/sqrt(d1)) = %.6f（书中 0.558）\n", omhat))
cat(sprintf("  (10.6) 核验：E(LR1) = sqrt(d1)/2*ln(omega_hat) = %.6f（= LR1）\n",
            sqrt(d1) / 2 * log(omhat)))

h1 <- w[1] * sqrt(d1) / 2             # h 在 r=1 时的化简
rci1 <- exp((w[1] * z1) / h1 + c(-1, 1) * u_of[1] * W[1] / h1)
cat(sprintf("  (10.7) h1 = %.6f\n", h1))
cat(sprintf("  95%% RCI（阶段 1）= (%.4f; %.4f)；含 1：%s\n",
            rci1[1], rci1[2], rci1[1] <= 1 && rci1[2] >= 1))

# 重复 p：反解同一个 OF 族，使阶段 1 的边界恰为 1.865
of_u_at_alpha <- function(a, k) {
  cc <- uniroot(function(c) of_exit(c, a) - a, c(0.3, 5), tol = 1e-11)$root
  cc * sqrt(K / k)
}
p_rep1 <- uniroot(function(a) of_u_at_alpha(a, 1) - abs(z1),
                  c(1e-6, 0.5), tol = 1e-11)$root
cat(sprintf("  重复 p（阶段 1，解 u1(alpha)=1.865）= %.6f\n", p_rep1))
cat("  判读：重复 p 远大于分阶段 p1；两者回答不同问题（第 4 章 4.1.2）。\n\n")

## == 4. 第二阶段示例：累计 86 事件，LR2 = -2.510 ======================
cat("== 4. 第二阶段（累计 86 事件，LR2 = -2.510）==\n")
d2 <- 86; LR2 <- -2.510
z2 <- (sqrt(d2) * LR2 - sqrt(d1) * z1) / sqrt(d2 - d1)
zt2 <- (w[1] * z1 + w[2] * z2) / W[2]
cat(sprintf("  (10.1) 增量 z2 = (sqrt(86)*(-2.510) - sqrt(41)*(-1.865))/sqrt(45) = %.6f\n", z2))
cat(sprintf("  (10.2) 组合统计量 Z~2 = %.6f；边界 -u2 = -%.6f\n", zt2, u_of[2]))
cat(sprintf("  拒绝 H0（omega>=1）：%s\n", zt2 <= -u_of[2]))

h2 <- sum(w[1:2] * sqrt(c(d1, d2 - d1)) / 2)
rci2 <- exp((sum(w[1:2] * c(z1, z2))) / h2 +
            c(-1, 1) * u_of[2] * W[2] / h2)
cat(sprintf("  (10.7) h2 = %.6f；95%% RCI（阶段 2）= (%.4f; %.4f)\n",
            h2, rci2[1], rci2[2]))
cat(sprintf("  RCI 不含 1：%s（与阶段 2 拒绝一致）\n",
            rci2[1] > 1 || rci2[2] < 1))

p_rep2 <- uniroot(function(a) of_u_at_alpha(a, 2) - abs(zt2),
                  c(1e-6, 0.5), tol = 1e-11)$root
cat(sprintf("  重复 p（阶段 2，解 u2(alpha)=2.5136）= %.6f\n", p_rep2))

## == 5. 条件检验效能 ==================================================
cat("\n== 5. 条件检验效能（CP）==\n")
# 给定 z1，增量 Z2、Z3 独立；d = (41, 81, 121) 对应再观察 40+40 事件
cp_fun <- function(om, dd = c(41, 81, 121), zz1 = z1, ub = u_of) {
  mu <- sqrt(diff(c(0, dd))) / 2 * log(om)
  a2 <- -ub[2] * sqrt(2) - zz1
  a3 <- -ub[3] * sqrt(3) - zz1
  p2 <- pnorm(a2, mean = mu[2])
  p3 <- integrate(function(x) dnorm(x, mean = mu[2]) * pnorm(a3 - x, mean = mu[3]),
                  lower = a2, upper = Inf, rel.tol = 1e-11)$value
  p2 + p3
}
cat(sprintf("  CP(omega_a = 0.5585) = %.4f（书中「高于 93%%」）\n", cp_fun(omhat)))
cat(sprintf("  CP(omega_a = 0.6000) = %.4f\n", cp_fun(0.6)))
cat(sprintf("  CP(omega_a = 0.7000) = %.4f\n", cp_fun(0.7)))
cat(sprintf("  CP(omega_a = 0.8000) = %.4f（H0 附近也不为 0，注意 CP 的条件性质）\n",
            cp_fun(0.8)))
cat(sprintf("  CP(omega_a = 1)      = %.4f\n\n", cp_fun(1)))

## == 6. (10.4) 样本量重估：下一阶段所需事件 =========================
cat("== 6. (10.4) 下一阶段达到 CP 所需额外事件（r=1）==\n")
# z 以有益方向为正（-LR），与 (10.4) 的符号约定一致
n_add <- function(om, cp = 0.8, ub = u_of) {
  zz <- abs(z1)
  q <- qnorm(cp)
  ((1 + 1)^2 / 1) * (q + (W[2] * ub[2] - w[1] * zz) / w[2])^2 / (log(om))^2
}
cat("  表中为阶段 2 单独达到 CP 所需额外事件（不是整体 CP）：\n")
cat("   omega_a   cp=0.80   cp=0.90\n")
for (om in c(0.7, 0.6, 0.5, 0.4)) {
  cat(sprintf("   %.2f     %8.1f  %8.1f\n", om, n_add(om, 0.8), n_add(om, 0.9)))
}
# 数值核对：按公式的事件数回代，下一阶段 CP 应等于目标
n80 <- n_add(0.6, 0.8)
d2chk <- d1 + n80
mu2 <- sqrt(d2chk - d1) / 2 * log(0.6)
a2 <- -u_of[2] * sqrt(2) - z1
cat(sprintf("  回代核对：omega_a=0.6、额外 %.1f 事件 -> 下一阶段 CP = %.6f（目标 0.8）\n",
            n80, pnorm(a2, mean = mu2)))

# 整体 CP（阶段 2 或 3 拒绝）所需事件：线性搜索
cp_overall <- function(n, om) cp_fun(om, dd = c(41, 41 + n / 2, 41 + n))
cat("  整体 CP（阶段 2 或 3）达到 0.80 所需额外事件：\n")
for (om in c(0.7, 0.6, 0.5)) {
  nn <- uniroot(function(n) cp_overall(n, om) - 0.8, c(1, 400))$root
  cat(sprintf("    omega_a=%.2f -> %.1f 事件（远少于「只算下一阶段」）\n", om, nn))
}
cat("  读法：多一个后续阶段就多一次拒绝机会，(10.4) 只回答「下一阶段」；\n")
cat("  整体 CP 要用多元正态积分或对事件数线性搜索。\n\n")

## == 7. 最终 p 值、置信区间与中位无偏估计（分阶段排序）==============
cat("== 7. 阶段 2 拒绝后的最终量（分阶段排序；仅适用于无样本量改动）==\n")
# 联合分布 (Z~1, Z~2)：相关 1/sqrt(2)；给定 theta 的均值
bvn_prob <- function(a, b, rho, ma, mb) {
  as.numeric(pmvnorm(lower = c(-Inf, -Inf), upper = c(a - ma, b - mb),
                     mean = c(0, 0),
                     sigma = matrix(c(1, rho, rho, 1), 2))[1])
}
tail_lower <- function(theta, zt = zt2) {
  mu <- sqrt(c(d1, d2 - d1)) / 2 * theta
  m1 <- mu[1]; m2 <- sum(mu) / sqrt(2)
  pnorm(-u_of[1] - m1) +
    (bvn_prob(u_of[1], zt, 1 / sqrt(2), m1, m2) -
     bvn_prob(-u_of[1], zt, 1 / sqrt(2), m1, m2))
}
tail_upper <- function(theta, zt = zt2) {
  mu <- sqrt(c(d1, d2 - d1)) / 2 * theta
  m1 <- mu[1]; m2 <- sum(mu) / sqrt(2)
  (1 - pnorm(u_of[1] - m1)) +
    ((pnorm(u_of[1] - m1) - pnorm(-u_of[1] - m1)) -
     (bvn_prob(u_of[1], zt, 1 / sqrt(2), m1, m2) -
      bvn_prob(-u_of[1], zt, 1 / sqrt(2), m1, m2)))
}
p_final <- tail_lower(0)
thL <- uniroot(function(t) tail_upper(t) - 0.025, c(-2, 1))$root
thU <- uniroot(function(t) tail_lower(t) - 0.025, c(-2, 1))$root
thM <- uniroot(function(t) tail_lower(t) - 0.5, c(-2, 2))$root
cat(sprintf("  最终单侧 p（分阶段排序）= %.6f\n", p_final))
cat(sprintf("  95%% CI（分阶段排序）= (%.4f; %.4f)\n", exp(thL), exp(thU)))
cat(sprintf("  中位无偏估计 = %.4f\n", exp(thM)))
cat("  注意：三阶段以上这些量只在未做样本量改动时有效（书中原话）。\n\n")

## == 8. 与 alpha 消耗设计的对照 ======================================
cat("== 8. 与 OF alpha 消耗设计的对照（实际信息分数 41/120, 86/120）==\n")
tfrac <- c(d1 / 120, d2 / 120, 1)
astar <- function(t) 1 - pnorm(qnorm(1 - alpha) / sqrt(t))
cat(sprintf("  alpha* 消耗 = (%.6f, %.6f, %.6f)\n", astar(tfrac[1]), astar(tfrac[2]), astar(tfrac[3])))
cc <- numeric(3)
for (k in 1:3) {
  if (k == 1) {
    cc[1] <- qnorm(1 - astar(tfrac[1]))
  } else {
    Sk <- matrix(0, k, k)
    for (i in 1:k) for (j in 1:k) Sk[i, j] <- sqrt(tfrac[min(i, j)] / tfrac[max(i, j)])
    f <- function(x) {
      up <- c(cc[1:(k - 1)], x)
      as.numeric(pmvnorm(lower = rep(-Inf, k), upper = up,
                         sigma = Sk, algorithm = Miwa())[1]) - (1 - astar(tfrac[k]))
    }
    cc[k] <- uniroot(f, c(1.5, 5))$root
  }
}
cat(sprintf("  alpha 消耗边界 c = (%.4f, %.4f, %.4f)\n", cc[1], cc[2], cc[3]))
cat(sprintf("  决策：阶段 1 不拒绝（%.3f < %.3f），阶段 2 拒绝（%.3f > %.3f）\n",
            abs(z1), cc[1], abs(LR2), cc[2]))
cat("  与组合检验的 (3.471, 2.454, 2.004) 非常接近，结论相同。\n\n")

## == 9. 案例 10.1 汇总 ===============================================
cat("== 9. 案例 10.1 教学汇总 ==\n")
cat(sprintf("  设计：3 阶段 OF，单侧 0.025，计划 40/80/120 事件，w=1/sqrt(3)\n"))
cat(sprintf("  阶段 1：41 事件，LR=-1.865，p=%.4f，RCI=(%.3f; %.3f)，重复 p=%.4f\n",
            p1, rci1[1], rci1[2], p_rep1))
cat(sprintf("  阶段 2：86 事件，LR=-2.510，增量 z=%.4f，Z~=%.4f < -%.4f -> 拒绝\n",
            z2, zt2, u_of[2]))
cat(sprintf("          RCI=(%.3f; %.3f)，重复 p=%.4f\n", rci2[1], rci2[2], p_rep2))
cat(sprintf("  最终量：p=%.5f，95%% CI=(%.3f; %.3f)，中位无偏=%.3f\n",
            p_final, exp(thL), exp(thU), exp(thM)))
cat(sprintf("  估计风险比 omega_hat=%.3f；CP(omega_hat)=%.3f\n", omhat, cp_fun(omhat)))
cat("  未做样本量改动，因此第 9 章的最终量可用；这与书中说明一致。\n\n")

## == 10. 软件说明 ====================================================
cat("== 10. 软件说明 ==\n")
cat("  原书 10.4 的 rpact 输出是截图，正文只给出 LR、事件数与估计值。\n")
cat("  本脚本不调用 rpact；上面所有数都由 (10.1)–(10.7) 与分阶段排序重算。\n")
cat("  因此重复 p、最终 CI 等与 rpact 输出可能在末位不同（算法细节与四舍五入）。\n\n")
cat("完成。\n")
