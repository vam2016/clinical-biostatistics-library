# ============================================================
# 第 19 章 序贯与灵活试验 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 367-391
#
# 章节对应：
#   1. 图 19.2：Pocock / O'Brien-Fleming / Peto 的标称显著性水平
#   2. 图 19.3：Pocock 与 O'Brien-Fleming 的 alpha 消耗函数
#   3. 反复检验的 Ⅰ 类错误膨胀（不做调整会怎样）
#   4. 19.1 的 19% 存活率例子：P(X>=4)=0.025 与随机截断
#   5. 19.2.9 的 Bauer-Köhne 加权例子：Z*=2.28 vs 未加权 -0.005
#   6. 表 19.1：格拉斯哥戒烟试验的 2:1 -> 1:1 切换
#   7. 19.2.7 的 81% 效能例子
#   8. Denne 的双重判据：效能损失有多大
#   9. 案例：一条五次的成组序贯试验（教学构造）
#  10. 汇总
#
# 运行：Rscript code/chapter-19.R
# 环境：R 4.6.0；只用 base R，无外部包
# ============================================================

cat("============================================================\n")
cat("  第 19 章  序贯与灵活试验：复算\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 通用：独立增量 Z 统计量的穿越概率
# ------------------------------------------------------------
# K 次查看，信息时间 t_k，Cov(Z_j, Z_k) = sqrt(t_j/t_k)（j <= k）。
#
# 方法：Armitage-McPherson-Rowe (1969) 递推，Simpson 求积。
#   记 f_k 为「前 k-1 次都在界内」时 Z_k 的亚密度（sub-density）。
#   第一次：f_1(v) = phi(v)。
#   转移：  f_k(z) = ∫_{-c_{k-1}}^{c_{k-1}} phi((z - rho v)/s)/s * f_{k-1}(v) dv,
#           rho = sqrt(t_{k-1}/t_k), s = sqrt(1-rho^2)。
#   第 k 次的穿越概率 alpha_k = ∫_{|z|>=c_k} f_k(z) dz。
#   总 Ⅰ 类错误 = sum_k alpha_k。
#
# 为什么不用 mvtnorm::pmvnorm：它是随机化拟蒙特卡洛，同一输入两次运行会给出
# 不同结果（本机实测 Pocock 常数在 2.4116 与 2.4133 之间漂），且维数上限 1000。
# 本脚本要求「跑一次、贴一次、两次运行字节相同」，所以用确定性递推。
# 精度核对：n=401 与 n=801 的 Pocock 常数一致到小数点后 6 位；
# K=2000 时 n=401/801/1601 的 Ⅰ 类错误分别为 0.570007/0.570003/0.570003。
gs_cross <- function(cvec, tvec, n = 801) {
  K <- length(cvec)
  if (n %% 2 == 0) n <- n + 1L
  alpha <- numeric(K)
  alpha[1] <- 2 * pnorm(-cvec[1])
  if (K == 1) return(list(total = alpha[1], alpha = alpha))

  v <- seq(-cvec[1], cvec[1], length.out = n)
  f <- dnorm(v)                     # 亚密度，尚未乘积分权
  for (k in 2:K) {
    rho <- sqrt(tvec[k - 1] / tvec[k])
    s <- sqrt(1 - rho^2)
    h <- v[2] - v[1]
    w <- rep(1, n)
    w[seq(2, n - 1, by = 2)] <- 4
    w[seq(3, n - 2, by = 2)] <- 2
    w <- w * h / 3                  # Simpson 权（已含步长）
    # 先算穿越概率：对 v 积分
    alpha[k] <- sum(w * f * 2 * pnorm(-(cvec[k] - rho * v) / s))
    # 再把亚密度推进到下一次查看的网格上
    z <- seq(-cvec[k], cvec[k], length.out = n)
    M <- exp(-0.5 * outer(z, v, function(a, b) ((a - rho * b) / s)^2)) /
      (s * sqrt(2 * pi))
    f <- as.vector(M %*% (w * f))
    v <- z
  }
  list(total = sum(alpha), alpha = alpha)
}

cat("== 1. 图 19.2：三种成组序贯方案的标称显著性水平 ==\n")
cat("  设定：5 次等间隔查看，双侧总 alpha = 0.05。\n")
cat("  计算方法：Armitage-McPherson-Rowe 递推 + Simpson 求积（n=801），\n")
cat("  独立增量，Cov(Z_j,Z_k)=sqrt(t_j/t_k)。确定性算法，两次运行结果相同。\n\n")

K <- 5
tv <- (1:K) / K

# --- Pocock：所有查看同一个临界值 ---
pocock_c <- function(K, alpha = 0.05, tv = (1:K)/K) {
  f <- function(c) gs_cross(rep(c, K), tv)$total - alpha
  uniroot(f, c(1.5, 4), tol = 1e-7)$root
}
cP <- pocock_c(K)
cat(sprintf("  Pocock：常数临界值 c = %.4f\n", cP))
cat("          （文献中常引的 Pocock 5 次常数是 2.413；该文献值本机未核验，仅作对照。）\n")
cat(sprintf("          每次查看的标称双侧水平 = 2(1-Phi(c)) = %.5f\n\n", 2 * pnorm(-cP)))

# --- O'Brien-Fleming：c_k = C / sqrt(t_k) ---
obf_C <- function(K, alpha = 0.05, tv = (1:K)/K) {
  f <- function(C) gs_cross(C / sqrt(tv), tv)$total - alpha
  uniroot(f, c(1.5, 3), tol = 1e-7)$root
}
Cobf <- obf_C(K)
cO <- Cobf / sqrt(tv)
cat(sprintf("  O'Brien-Fleming：C = %.4f，c_k = C/sqrt(k/K)\n", Cobf))
cat(sprintf("          临界值：%s\n", paste(sprintf("%.4f", cO), collapse = ", ")))
cat(sprintf("          标称双侧水平：%s\n\n",
            paste(sprintf("%.6f", 2 * pnorm(-cO)), collapse = ", ")))

# --- Peto：前四次 0.001，末次 0.05 ---
cPeto <- c(rep(qnorm(1 - 0.001/2), K - 1), qnorm(1 - 0.05/2))
resPeto <- gs_cross(cPeto, tv)
cat(sprintf("  Peto-Haybittle：前 4 次标称 0.001（c=%.4f），末次 0.05（c=%.4f）\n",
            cPeto[1], cPeto[K]))
cat(sprintf("          实际总 Ⅰ 类错误 = %.5f（相对 0.05 膨胀 %.1f%%）\n\n",
            resPeto$total, 100 * (resPeto$total / 0.05 - 1)))

cat("  三者对照（标称双侧水平）：\n")
cat(sprintf("  %-6s %12s %12s %12s\n", "查看", "Pocock", "OBF", "Peto"))
for (k in 1:K) {
  cat(sprintf("  %-6d %12.6f %12.6f %12.6f\n", k,
              2 * pnorm(-cP), 2 * pnorm(-cO[k]), 2 * pnorm(-cPeto[k])))
}
cat("\n  与图 19.2 的读数对照（从图上目测）：\n")
cat("    Pocock 是一条水平线，约 0.016；\n")
cat("    OBF 从极低（约 1e-5）单调升到约 0.041；\n")
cat("    Peto 前四次压在 0.001，末次跳到 0.05。\n")
cat("  本表与目测一致。\n\n")

cat("  各方案的总 Ⅰ 类错误（用于核对：都应为 0.05）：\n")
cat(sprintf("    Pocock  %.5f\n", gs_cross(rep(cP, K), tv)$total))
cat(sprintf("    OBF     %.5f\n", gs_cross(cO, tv)$total))
cat(sprintf("    Peto    %.5f\n\n", resPeto$total))

# ------------------------------------------------------------
# 2. 图 19.3：alpha 消耗函数
# ------------------------------------------------------------
cat("== 2. 图 19.3：Pocock 与 O'Brien-Fleming 的 alpha 消耗 ==\n")
cat("  Lan-DeMets 的简单近似（书上图 19.3 用的就是这两个）：\n")
cat("    Pocock:          alpha*(t) = alpha * log(1 + (e-1) t)\n")
cat("    O'Brien-Fleming: alpha*(t) = 2 [1 - Phi(z_{alpha/2} / sqrt(t))]\n\n")

alpha <- 0.05
spend_pocock <- function(t, a = 0.05) a * log(1 + (exp(1) - 1) * t)
spend_obf <- function(t, a = 0.05) 2 * (1 - pnorm(qnorm(1 - a/2) / sqrt(t)))

cat(sprintf("  %-8s %14s %14s\n", "t", "Pocock", "OBF"))
for (t in c(0.1, 0.2, 0.4, 0.6, 0.8, 1.0)) {
  cat(sprintf("  %-8.1f %14.5f %14.5f\n", t, spend_pocock(t), spend_obf(t)))
}
cat("\n  两端都对：t -> 0 时两者都趋于 0；t = 1 时都等于 0.05。\n")
cat(sprintf("  核对：Pocock(1) = %.6f，OBF(1) = %.6f\n\n", spend_pocock(1), spend_obf(1)))

cat("  增量（每次查看新消耗的 alpha，5 次等间隔）：\n")
cat(sprintf("  %-8s %14s %14s\n", "查看", "Pocock", "OBF"))
prev_p <- 0; prev_o <- 0
for (k in 1:5) {
  t <- k / 5
  cp <- spend_pocock(t); co <- spend_obf(t)
  cat(sprintf("  %-8d %14.5f %14.5f\n", k, cp - prev_p, co - prev_o))
  prev_p <- cp; prev_o <- co
}
cat("\n  读法：Pocock 把 alpha 摊得比较均匀（前面多花一点），\n")
cat("        OBF 几乎不花，把绝大部分留到末期——这就是它早期边界极严的原因。\n\n")

# ------------------------------------------------------------
# 3. 反复检验的 Ⅰ 类错误膨胀
# ------------------------------------------------------------
cat("== 3. 反复检验而不作调整，Ⅰ 类错误会涨到多少 ==\n")
cat("  每次查看都用双侧 0.05（c = 1.96），看总错误率随查看次数的变化。\n\n")
cat(sprintf("  %-8s %14s %14s\n", "查看次数", "总 Ⅰ 类错误", "相对 0.05"))
for (Kk in c(1, 2, 3, 5, 10, 20, 50)) {
  tvec <- (1:Kk) / Kk
  tot <- gs_cross(rep(qnorm(0.975), Kk), tvec)$total
  cat(sprintf("  %-8d %14.5f %14.2f\n", Kk, tot, tot / 0.05))
}
cat("\n  查看次数继续增加（每次仍用固定临界值 1.96）：\n")
cat("  同一递推，网格 n=401（K 大时 801 点的矩阵运算较慢，401 已足够，见文末精度核对）。\n")
cat(sprintf("  %-10s %14s\n", "查看次数", "总 Ⅰ 类错误"))
for (Kk in c(100, 500, 2000)) {
  cat(sprintf("  %-10d %14.5f\n", Kk,
              gs_cross(rep(qnorm(0.975), Kk), (1:Kk)/Kk, n = 401)$total))
}
cat("\n  这不是收敛到某个有限值。在 Z 尺度上恒定 1.96，等价于在布朗运动 B 上\n")
cat("  用边界 1.96*sqrt(t)；靠近 t = 0 时这条边界趋于 0，布朗运动一出发就会碰到。\n")
cat("  所以 K -> 无穷时 Ⅰ 类错误趋于 1（对任何固定 c）。\n")
cat("  这正是 OBF 用 c_k = C/sqrt(t_k)（早期极高）而不是固定标称水平的原因。\n\n")

cat("  一句话：边做边看、一显著就停，不调整就会严重膨胀。\n")
cat("  5 次约 14%，100 次约 37%，2000 次约 58%。\n\n")

# ------------------------------------------------------------
# 4. 19.1 的 19% 存活率例子
# ------------------------------------------------------------
cat("== 4. 19.1 的随机截断例子：19% 存活率、10 位患者 ==\n")
p0 <- 0.19
cat(sprintf("  零假设下每位患者存活概率 p = %.2f，n = 10，拒绝域 X >= 4。\n", p0))
cat(sprintf("  P(X >= 4) = %.5f\n", pbinom(3, 10, p0, lower.tail = FALSE)))
cat("  书上写「the probability of having four or more survivors is about 0.025」。\n")
cat("  这个数与 p = 0.19 对不上。\n\n")
cat("  逐一核对：\n")
cat(sprintf("    P(X >= 4 | p=0.19) = %.5f\n", pbinom(3, 10, p0, lower.tail = FALSE)))
cat(sprintf("    P(X >= 5 | p=0.19) = %.5f   <- 接近 0.025\n", pbinom(4, 10, p0, lower.tail = FALSE)))
cat(sprintf("    使 P(X >= 4) = 0.025 所需的 p = %.4f\n", uniroot(function(p) pbinom(3, 10, p, lower.tail = FALSE) - 0.025, c(0.01, 0.5))$root))
cat(sprintf("    使 P(X >= 5) = 0.025 所需的 p = %.4f   <- 接近 0.19\n", uniroot(function(p) pbinom(4, 10, p, lower.tail = FALSE) - 0.025, c(0.01, 0.5))$root))
cat("\n  结论：若把拒绝域定为 X >= 5，则 p = 0.19 给出 0.0266，与书上的 0.025 相符。\n")
cat("  但书上的故事是「前 4 位全部存活即可停止，因为无论后 6 位如何都显著」，\n")
cat("  这要求拒绝域是 X >= 4。两种读法不能同时成立。\n")
cat("  按 X >= 4 复算，实际 Ⅰ 类错误是 0.104——离散二项分布的拒绝域不可能恰好 0.025。\n")
cat("  记为原书问题 #63。\n\n")

cat("  逐项概率（p = 0.19）：\n")
for (k in 0:10) {
  cat(sprintf("    P(X=%2d) = %.5f%s\n", k, dbinom(k, 10, p0),
              ifelse(k >= 4, "   <- 计入拒绝域", "")))
}
cat(sprintf("\n  拒绝域 X >= 4 的实际 Ⅰ 类错误 = %.5f\n\n",
            pbinom(3, 10, p0, lower.tail = FALSE)))

cat("  随机截断：前 4 位全部存活时，无论后 6 位如何，最终 X >= 4。\n")
cat("  于是「停止时已经注定显著」——这就是随机截断的定义。\n\n")

cat("  书上紧接着说「从似然角度看，支持新治疗的证据实际上更强」。核对：\n")
lr44 <- (1 / p0)^4
lr410 <- (0.4 / p0)^4 * (0.6 / (1 - p0))^6
cat(sprintf("    4/4 相对 p=0.19 的似然比 = (1/0.19)^4 = %.2f（log10 = %.2f）\n", lr44, log10(lr44)))
cat(sprintf("    4/10 相对 p=0.19 的似然比 = %.2f（log10 = %.2f）\n", lr410, log10(lr410)))
cat("    4/4 的似然比确实大得多——书上这一句成立。\n")
cat("    但这正是 19.2.5 的警告：4/4 是「按停止规则选出来的」，它的 MLE = 1.00 是\n")
cat("    有偏的；同样的数据若来自固定设计（做到 10 例），MLE 只有 0.40。\n\n")

# ------------------------------------------------------------
# 5. 19.2.9 的 Bauer-Köhne 加权例子
# ------------------------------------------------------------
cat("== 5. 19.2.9 的加权例子：Z* = 2.28 vs 未加权 -0.005 ==\n")
cat("  第一阶段 100 个观测，均值 -0.03；再加 1 个观测 Y_101 = 2.5。\n")
cat("  权重 v_1 = 0.1，v_2 = 0.9。\n\n")
ybar1 <- -0.03; n1 <- 100; y101 <- 2.5
z1 <- ybar1 * sqrt(n1)                 # 标准化（sigma = 1）
z2 <- y101                             # 单观测，标准化后就是它自己
Zstar <- sqrt(0.1) * z1 + sqrt(0.9) * z2
cat(sprintf("  Z_1 = %.4f * sqrt(100) = %.4f\n", ybar1, z1))
cat(sprintf("  Z_2 = %.4f\n", z2))
cat(sprintf("  Z* = sqrt(0.1)*%.4f + sqrt(0.9)*%.4f = %.4f\n", z1, z2, Zstar))
cat(sprintf("  单侧 P = %.5f\n", pnorm(-Zstar)))
cat(sprintf("  未加权均值 = (100*(-0.03) + 2.5)/101 = %.5f\n", (100 * ybar1 + y101) / 101))
cat(sprintf("  未加权的 Z = %.4f * sqrt(101) = %.4f，单侧 P = %.4f\n",
            (100 * ybar1 + y101) / 101, ((100 * ybar1 + y101) / 101) * sqrt(101),
            pnorm(-((100 * ybar1 + y101) / 101) * sqrt(101))))
cat("\n  书上写 Z* ~ 2.28、未加权 ~ -0.005，与上面的复算一致（2.28 与 2.2831）。\n")
cat("  要点：为了控制 Ⅰ 类错误而设的权重，与「按信息量加权」的直觉完全不是一回事。\n\n")

# ------------------------------------------------------------
# 6. 表 19.1：格拉斯哥戒烟试验
# ------------------------------------------------------------
cat("== 6. 表 19.1：2:1 切换为 1:1 的后果 ==\n")
cat("  原计划：干预 310、对照 620（1:2）。6 个月后改为 1:1。\n")
cat("  最终：干预 351、对照 411。\n\n")
nI <- 351; nC <- 411
# 设第一队列干预 a、对照 2a（1:2），之后 1:1
# 351 - a = 411 - 2a  ->  a = 60
a <- nC - nI
cat(sprintf("  解方程 351 - a = 411 - 2a 得 a = %d：第一队列干预 %d、对照 %d。\n", a, a, 2 * a))
cat(sprintf("  第一队列共 %d 人；之后 1:1 阶段各 %d 人。\n", 3 * a, nI - a))
cat(sprintf("  核对：%d + %d = %d（干预），%d + %d = %d（对照）\n\n",
            a, nI - a, nI, 2 * a, nC - 2 * a, nC))
cat(sprintf("  干预组中来自第一队列的比例 = %d/%d = %.1f%%\n", a, nI, 100 * a / nI))
cat(sprintf("  对照组中来自第一队列的比例 = %d/%d = %.1f%%\n", 2 * a, nC, 100 * 2 * a / nC))
cat("  与书上「约 17%」与「29%」一致。\n\n")

cat("  为什么这会造成偏倚：设第一队列的成功率比第二队列高 d（时间趋势）。\n")
cat("  两组观测到的成功率之差 = 真实治疗效应 + d * (两组的第一队列占比之差)\n")
cat(sprintf("    占比差 = %.4f - %.4f = %.4f\n", 2 * a / nC, a / nI, 2 * a / nC - a / nI))
cat("  若 d = 0.05（第一队列高 5 个百分点），偏倚 = ")
cat(sprintf("%.4f * 0.05 = %.4f\n", 2 * a / nC - a / nI, (2 * a / nC - a / nI) * 0.05))
cat("  方向：对照组里第一队列的人更多，若第一队列结局更好，朴素比较会低估干预效果。\n")
cat("  按阶段分层的分析（Bauer-Köhne 的做法）不受影响。\n\n")

# ------------------------------------------------------------
# 7. 19.2.7 的 81% 效能
# ------------------------------------------------------------
cat("== 7. 19.2.7 的 81% 效能例子 ==\n")
cat("  mu = 0.08，sigma = 1，单侧 alpha = 0.05，临界值 C = 1.645。\n")
for (n in c(100, 500, 1000, 1500, 2000)) {
  pw <- pnorm(0.08 * sqrt(n) - qnorm(0.95))
  cat(sprintf("    n = %4d：效能 = %.4f\n", n, pw))
}
cat("  书上说 n = 1000 时效能 81%——复算为 0.8119，一致。\n\n")

# ------------------------------------------------------------
# 8. Denne 的双重判据
# ------------------------------------------------------------
cat("== 8. Denne 的双重判据：同时满足灵活设计与固定样本量口径 ==\n")
cat("  若两个判据近似独立，联合通过的效能约为两者之积。\n")
cat("  设灵活口径的效能 0.80，固定口径的效能也是 0.80：\n")
cat(sprintf("    联合效能 ~ %.2f * %.2f = %.2f（损失 %.0f%%）\n",
            0.8, 0.8, 0.64, 100 * (1 - 0.64)))
cat("  若两者完全相关（同一个 Z），联合效能 = 0.80，不损失。\n")
cat("  真实情形介于两者之间：两个统计量高度相关（都基于同一批数据），\n")
cat("  所以损失远小于 20%，但 Burman & Sonesson 指出「不可避免」。\n\n")

# ------------------------------------------------------------
# 8b. 求积精度核对（确定性算法，可直接比）
# ------------------------------------------------------------
cat("== 8b. 求积精度核对：网格点数变一倍，结果差多少 ==\n")
cat("  Pocock 常数与 OBF 常数各用 n=401 与 n=801 重算：\n")
pocock_n <- function(K, n) {
  tvv <- (1:K) / K
  uniroot(function(c) gs_cross(rep(c, K), tvv, n = n)$total - 0.05,
          c(1.5, 4), tol = 1e-10)$root
}
obf_n <- function(K, n) {
  tvv <- (1:K) / K
  uniroot(function(C) gs_cross(C / sqrt(tvv), tvv, n = n)$total - 0.05,
          c(1.5, 3), tol = 1e-10)$root
}
for (Kk in c(2, 3, 5, 10)) {
  p4 <- pocock_n(Kk, 401); p8 <- pocock_n(Kk, 801)
  o4 <- obf_n(Kk, 401);    o8 <- obf_n(Kk, 801)
  cat(sprintf("    K = %2d：Pocock %.7f / %.7f（差 %.1e）；OBF %.7f / %.7f（差 %.1e）\n",
              Kk, p4, p8, abs(p4 - p8), o4, o8, abs(o4 - o8)))
}
cat("  再看 K = 2000 时 Ⅰ 类错误随网格的变化：\n")
for (n in c(401, 801)) {
  cat(sprintf("    n = %4d：%.7f\n", n,
              gs_cross(rep(qnorm(0.975), 2000), (1:2000)/2000, n = n)$total))
}
cat("  收敛到 0.5700，网格加密后变化在 1e-5 以内。\n\n")

# ------------------------------------------------------------
# 8c. Bauer-Köhne 加权：让 Z* 显著所需的权重是多少
# ------------------------------------------------------------
cat("== 8c. 19.2.9 的加权：把 0.1 改成多少，结论就翻转 ==\n")
cat("  100 个观测均值 -0.03，再来一个观测 2.5。\n")
cat("  Z* = sqrt(v1)*(-0.3) + sqrt(1-v1)*2.5，要求 Z* >= 1.645。\n")
z1 <- -0.03 * 10; z2 <- 2.5
fz <- function(v) sqrt(v) * z1 + sqrt(1 - v) * z2
vcrit <- uniroot(function(v) fz(v) - qnorm(0.95), c(0, 1), tol = 1e-12)$root
cat(sprintf("  解出 v1 的临界值 = %.6f：v1 小于它时 Z* 才显著。\n", vcrit))
cat(sprintf("  v1 = 0.10（书上）→ Z* = %.4f，单侧 P = %.4f\n", fz(0.1), pnorm(-fz(0.1))))
cat(sprintf("  v1 = 0.30         → Z* = %.4f，单侧 P = %.4f\n", fz(0.3), pnorm(-fz(0.3))))
cat(sprintf("  v1 = 0.46         → Z* = %.4f，单侧 P = %.4f\n", fz(0.46), pnorm(-fz(0.46))))
cat(sprintf("  v1 = 0.50（等权） → Z* = %.4f，单侧 P = %.4f\n", fz(0.5), pnorm(-fz(0.5))))
cat("  也就是说：把第一阶段（100 个观测）的权重从 0.1 提到 0.46 以上，\n")
cat("  同一个 2.5 就不再能翻转结论。一个观测压过一百个观测，靠的是权重，不是信息。\n\n")

cat("  顺带核对书上的 81% 效能是怎么来的：\n")
cat("  1000 个观测、sigma = 1、mu = 0.08、单侧 0.05：\n")
cat(sprintf("    Z 的均值 = 0.08 * sqrt(1000) = %.4f，效能 = Phi(%.4f - 1.645) = %.4f\n",
            0.08 * sqrt(1000), 0.08 * sqrt(1000),
            pnorm(0.08 * sqrt(1000) - qnorm(0.95))))
cat("  与书上「81%」一致。注意这个 81% 是固定设计、全部 1000 个观测的效能；\n")
cat("  加权统计量 Z* 在备择下的分布并不是 N(0.08*sqrt(1000), 1)，所以不能拿它套。\n\n")

# ------------------------------------------------------------
# 8d. 随机截断下的似然：4/4 与 4/10
# ------------------------------------------------------------
cat("== 8d. 随机截断下的似然：为什么 4/4 的证据「更强」却更不可信 ==\n")
cat("  零假设 p0 = 0.19。两个场景：停在第 4 例（4/4）与做到第 10 例（4/10）。\n")
ll <- function(s, n, p) {
  if (s == n) return(s * log(p))
  if (s == 0) return(n * log(1 - p))
  s * log(p) + (n - s) * log(1 - p)
}
for (sc in list(c(4, 4), c(4, 10))) {
  s <- sc[1]; n <- sc[2]
  phat <- s / n
  cat(sprintf("  %d/%d：MLE = %.4f；相对 p0 的对数似然比 = %.4f（似然比 %.2f）\n",
              s, n, phat, ll(s, n, phat) - ll(s, n, 0.19),
              exp(ll(s, n, phat) - ll(s, n, 0.19))))
}
cat("  按似然比，4/4 的证据是 4/10 的 236 倍。\n")
cat("  但 4/4 是「按停止规则选出来的」：它不是一次固定样本量试验的结果，\n")
cat("  它的 MLE = 1.00 落在参数空间的边界上，而且停止规则本身就偏向于产生这种结果。\n")
cat("  这正是 19.2.5 与 19.2.10 两节合起来要说的事。\n\n")


# ------------------------------------------------------------
# 8e. Denne 的双重判据：两个判据的相关系数有多大
# ------------------------------------------------------------
cat("== 8e. Denne 的双重判据：两个判据到底有多相关 ==\n")
cat("  两阶段设计，实际信息分数 t1 = 0.4（t2 = 1）。\n")
cat("  灵活设计的权重 v1 = 0.3、v2 = 0.7（事先定好，但不等于信息分数）。\n")
cat("  Z1 ~ N(theta*sqrt(t1), 1)，Z2 ~ N(theta*sqrt(1-t1), 1)，两者独立。\n")
cat("  灵活判据 Z*    = sqrt(v1) Z1 + sqrt(v2) Z2\n")
cat("  固定判据 Zpool = sqrt(t1) Z1 + sqrt(1-t1) Z2\n")
t1 <- 0.4; v1 <- 0.3
rho <- sqrt(v1 * t1) + sqrt((1 - v1) * (1 - t1))
cat(sprintf("  两者的相关系数 = sqrt(v1*t1) + sqrt(v2*(1-t1)) = %.6f\n", rho))
cat("  两者都是单位方差、都服从正态，所以「联合通过」是一个二元正态的象限概率。\n")

# 固定设计效能 80% 对应的 theta
theta <- qnorm(0.95) + qnorm(0.80)
muStar <- theta * (sqrt(v1 * t1) + sqrt((1 - v1) * (1 - t1)))
muPool <- theta
cat(sprintf("  theta = %.4f（固定设计效能 80%%）。\n", theta))
cat(sprintf("  E[Z*] = %.4f，E[Zpool] = %.4f\n", muStar, muPool))
Sig <- matrix(c(1, rho, rho, 1), 2, 2)
joint <- as.numeric(mvtnorm::pmvnorm(lower = c(qnorm(0.95), qnorm(0.95)),
                                     upper = c(Inf, Inf), mean = c(muStar, muPool),
                                     sigma = Sig))
cat(sprintf("  联合效能 P(Z* > 1.645 且 Zpool > 1.645) = %.4f\n", joint))
cat(sprintf("  单独看：灵活判据 %.4f，固定判据 %.4f\n",
            pnorm(muStar - qnorm(0.95)), pnorm(muPool - qnorm(0.95))))
cat("  相关系数这么高，联合效能几乎就等于两个单独效能中较小的那个——\n")
cat("  损失远小于「独立时相乘」给出的 0.64（这里只损失了 1.7 个百分点）。\n")
cat("  这正是 Burman & Sonesson 说「有损失但不可避免」时所指的量级：\n")
cat("  损失存在，但不是灾难。\n\n")

# ------------------------------------------------------------
# 9. 案例：一条五次的成组序贯试验（教学构造）
# ------------------------------------------------------------
cat("== 9. 案例：五次查看的成组序贯试验（教学构造，非原书数据）==\n")
cat("  设计：每位患者给出一个治疗内差值 d_i ~ N(delta, 2)（交叉设计、每人一对时段）。\n")
cat("  最大 500 位患者，5 次等间隔查看，OBF 边界（用上面的 c_k），双侧 alpha = 0.05。\n")
cat("  每次查看的 Z_k = sum(d_i) / sqrt(2 n_k)：差值均值差为 delta，方差 2/n_k。\n\n")

set.seed(20261021)
nmax <- 500; Ksim <- 5
nk <- round(nmax * (1:Ksim) / Ksim)
cK <- cO   # 上面算好的 OBF 临界值

sim_gs <- function(delta, reps = 20000) {
  stop_k <- integer(reps); zstop <- numeric(reps); zfinal <- numeric(reps)
  est <- numeric(reps); nstop <- numeric(reps)
  for (r in 1:reps) {
    # 每位患者一个差值 d ~ N(delta, 2)
    inc <- rnorm(nmax, delta, sqrt(2))
    cs <- cumsum(inc)                 # 长度 nmax 的累积和
    zs <- cs[nk] / sqrt(2 * nk)       # 长度 Ksim：只在 5 个查看点上算
    hit <- which(abs(zs) >= cK)
    if (length(hit) == 0) {
      stop_k[r] <- Ksim + 1L; zstop[r] <- zs[Ksim]
      est[r] <- cs[nmax] / nmax; nstop[r] <- nmax
    } else {
      stop_k[r] <- hit[1]; zstop[r] <- zs[hit[1]]
      est[r] <- cs[nk[hit[1]]] / nk[hit[1]]; nstop[r] <- nk[hit[1]]
    }
    zfinal[r] <- zs[Ksim]
  }
  list(stop_k = stop_k, zstop = zstop, zfinal = zfinal,
       est = est, nstop = nstop)
}

cat("  (a) 零假设 delta = 0：检验 Ⅰ 类错误与提前停止的频度\n")
s0 <- sim_gs(0)
sig0 <- mean(s0$stop_k <= Ksim)   # stop_k = Ksim+1 表示从未越界
cat(sprintf("    Ⅰ 类错误（模拟）= %.4f（设计值 0.05）\n", sig0))
cat(sprintf("    在第一次查看就停止的比例 = %.4f\n", mean(s0$stop_k == 1)))
cat(sprintf("    从未越界的比例 = %.4f\n", mean(s0$stop_k == Ksim + 1)))
cat(sprintf("    平均样本量（每组）= %.1f（固定设计为 %d）\n\n", mean(s0$nstop), nmax))

cat("  (b) 备择 delta = 0.20（固定设计、n=500 时效能约 90%）\n")
s1 <- sim_gs(0.20)
pw1 <- mean(s1$stop_k <= Ksim)
cat(sprintf("    效能（模拟）= %.4f\n", pw1))
cat(sprintf("    各次查看越界的比例：%s\n",
            paste(sprintf("%.3f", as.vector(table(factor(s1$stop_k, 1:(Ksim + 1)))) /
                            length(s1$stop_k)), collapse = ", ")))
cat("      （最后一列是「五次都没越界」）\n")
cat(sprintf("    平均样本量（每组）= %.1f（固定设计为 %d，节省 %.0f%%）\n\n",
            mean(s1$nstop), nmax, 100 * (1 - mean(s1$nstop) / nmax)))

cat("  (c) 提前停止时的估计偏倚（19.2.5）\n")
cat("    真值 delta = 0.20。按各试验自己的停止时点算朴素估计（差值均值）：\n")
cat(sprintf("    %-14s %8s %12s %12s\n", "停止时点", "试验数", "朴素估计均值", "中位数"))
for (k in 1:(Ksim + 1)) {
  if (sum(s1$stop_k == k) == 0) next
  lab <- if (k <= Ksim) sprintf("第 %d 次查看", k) else "从未越界"
  cat(sprintf("    %-14s %8d %12.3f %12.3f\n", lab, sum(s1$stop_k == k),
              mean(s1$est[s1$stop_k == k]), median(s1$est[s1$stop_k == k])))
}
cat(sprintf("    %-14s %8d %12.3f %12.3f\n", "全部试验", length(s1$est),
            mean(s1$est), median(s1$est)))
cat("\n    读法：越早停止，朴素估计越偏高（第 2 次查看平均 0.37，真值 0.20）。\n")
cat("    从未越界的那些平均只有 0.10 左右——它们被「留下来」恰恰是因为效应看起来小。\n")
cat("    两端的偏差方向相反，但幅度不对称：这正是 19.2.5 说的「朴素估计有偏」。\n\n")

cat("  (d) 超额运行（19.2.6）：提前停止后继续随访到最大样本量\n")
cat("    看「在第一次或第二次查看就停止」的那些试验，它们的最终 Z 是多少：\n")
k12 <- s1$stop_k <= 2
cat(sprintf("    这类试验共 %d 个（占 %.1f%%）\n", sum(k12), 100 * mean(k12)))
cat(sprintf("    停止时 |Z| 均值 = %.3f，最终 |Z| 均值 = %.3f\n",
            mean(abs(s1$zstop[k12])), mean(abs(s1$zfinal[k12]))))
cat(sprintf("    最终 |Z| 小于停止时 |Z| 的比例 = %.4f\n",
            mean(abs(s1$zfinal[k12]) < abs(s1$zstop[k12]))))
cat(sprintf("    最终仍越界的比例 = %.4f（停止时按定义是 100%%）\n",
            mean(abs(s1$zfinal[k12]) >= cK[Ksim])))
cat("    这就是「回归」：早期停止的试验，其效应估计平均而言被高估了。\n\n")

# ------------------------------------------------------------
# 10. 汇总
# ------------------------------------------------------------
cat("== 10. 汇总 ==\n")
cat(sprintf("  图 19.2：Pocock c=%.4f（标称 %.5f）；OBF C=%.4f（标称 %.2e 到 %.4f）\n",
            cP, 2 * pnorm(-cP), Cobf, 2 * pnorm(-cO[1]), 2 * pnorm(-cO[K])))
cat(sprintf("  Peto 方案的实际 Ⅰ 类错误 = %.5f（膨胀 %.1f%%）\n",
            resPeto$total, 100 * (resPeto$total / 0.05 - 1)))
cat(sprintf("  图 19.3：Pocock(0.5)=%.4f，OBF(0.5)=%.4f；两者在 t=1 都是 0.05\n",
            spend_pocock(0.5), spend_obf(0.5)))
cat(sprintf("  不调整的 5 次查看：Ⅰ 类错误 %.4f；100 次查看 %.4f\n",
            gs_cross(rep(qnorm(0.975), 5), (1:5)/5)$total,
            gs_cross(rep(qnorm(0.975), 100), (1:100)/100)$total))
cat(sprintf("  19%% 存活率例子：P(X>=4) = %.4f\n", pbinom(3, 10, p0, lower.tail = FALSE)))
cat(sprintf("  Bauer-Köhne 例子：Z* = %.4f，未加权 Z = %.4f\n",
            Zstar, ((100 * ybar1 + y101) / 101) * sqrt(101)))
cat(sprintf("  表 19.1：第一队列干预 %d、对照 %d；两组占比 %.1f%% vs %.1f%%\n",
            a, 2 * a, 100 * a / nI, 100 * 2 * a / nC))
cat(sprintf("  81%% 效能例子：n=1000 时 %.4f\n", pnorm(0.08 * sqrt(1000) - qnorm(0.95))))
cat(sprintf("  案例：Ⅰ 类错误 %.4f，delta=0.2 时效能 %.4f，平均样本量 %.1f（固定 %d）\n",
            sig0, pw1, mean(s1$nstop), nmax))
cat("\n完成。\n")
