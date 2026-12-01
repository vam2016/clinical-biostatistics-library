# ============================================================
# 第 4 章 双侧检验：一般性应用
# Jennison & Turnbull (2026, 2e), Chapter 4, printed pp. 62-81
#
# 本脚本用 base R 复算：
#   1. 固定样本信息量与膨胀因子 R；
#   2. 配对比较与两周期交叉试验的设计；
#   3. 单样本与两样本二元数据；
#   4. 成组序贯对数秩检验；
#   5. 表 4.1：组规模偏离设计值时的 I 类错误与功效；
#   6. 表 4.2：信息水平按 pi (k/K)^r 变化时的性质；
#   7. 成组序贯 t 检验：式 (4.11)-(4.12) 与 §4.6.2 两个例子；
#   8. 案例：监查时点漂移下的设计复核（教学构造）。
#
# 数值方法：B(t)=sqrt(t) Z(t) 尺度上的 Armitage 递推，
# 每段 Simpson 积分。t 分布分位数用 R 内置 qt()。
# 实际运行环境：R 4.6.0 (2026-04-24)。
# ============================================================

options(digits = 7)

# ---------- 数值工具（与第 2、3 章同） ----------
simpson <- function(y, x) {
  n <- length(x)
  if (n != length(y)) stop("length mismatch")
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  h / 3 * (y[1] + y[n] +
             4 * sum(y[seq(2, n - 1, 2)]) +
             2 * sum(y[seq(3, n - 2, 2)]))
}
grid <- function(lo, hi, n) seq(lo, hi, length.out = n)
equal_times <- function(K) seq_len(K) / K

cross_prob <- function(bounds, t, n = 201, drift = 0) {
  K <- length(bounds)
  if (K == 1) {
    b <- bounds[1] * sqrt(t[1]); s <- sqrt(t[1])
    return(pnorm((-b - drift * t[1]) / s) +
             1 - pnorm((b - drift * t[1]) / s))
  }
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    x <- xn; dens <- nd
  }
  1 - simpson(dens, x)
}

stage_probs <- function(bounds, t, n = 401, drift = 0) {
  K <- length(bounds)
  rej <- numeric(K); acc <- numeric(K)
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  cont <- simpson(dens, x)
  rej[1] <- 1 - cont
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    inside <- simpson(nd, xn)
    rej[k] <- cont - inside
    if (k == K) acc[k] <- inside
    x <- xn; dens <- nd; cont <- inside
  }
  ps <- rej + acc
  list(reject = rej, accept = acc, stop = ps,
       en = sum(seq_len(K) * ps),
       sd = sqrt(max(0, sum(seq_len(K)^2 * ps) - sum(seq_len(K) * ps)^2)))
}

pocock_const <- function(K, alpha, n = 201) {
  uniroot(function(C) cross_prob(rep(C, K), equal_times(K), n) - alpha,
          c(0.2, 10), tol = 1e-11)$root
}
obf_const <- function(K, alpha, n = 201) {
  tt <- equal_times(K)
  uniroot(function(C) cross_prob(C / sqrt(tt), tt, n) - alpha,
          c(0.2, 10), tol = 1e-11)$root
}
wt_const <- function(K, alpha, Delta, n = 201) {
  tt <- equal_times(K)
  uniroot(function(C) cross_prob(C * tt^(Delta - 0.5), tt, n) - alpha,
          c(0.2, 10), tol = 1e-11)$root
}

# 给定边界与目标功效，反解末次漂移 d = delta * sqrt(I_K)。
drift_for_power <- function(bounds, t, power, n = 201) {
  uniroot(function(d) cross_prob(bounds, t, n, d) - power,
          c(0, 20), tol = 1e-10)$root
}

If2 <- function(alpha, power, delta) {
  (qnorm(1 - alpha / 2) + qnorm(power))^2 / delta^2
}

# ---------- 1. 四个设计例子的固定样本信息量 ----------
cat("===== 1. 固定样本信息量与膨胀因子 =====\n")

design <- list(
  list(name = "配对比较", alpha = 0.05, power = 0.9, delta = 1,
       K = 5, family = "OBF", Rbook = 1.026),
  list(name = "交叉试验", alpha = 0.05, power = 0.8, delta = 0.6,
       K = 4, family = "WT", Delta = 0.25, Rbook = 1.065),
  list(name = "单样本比例", alpha = 0.05, power = 0.9, delta = 0.2,
       K = 4, family = "Pocock", Rbook = 1.183),
  list(name = "两样本比例", alpha = 0.05, power = 0.8, delta = 0.2,
       K = 8, family = "OBF", Rbook = 1.037),
  list(name = "对数秩", alpha = 0.05, power = 0.8, delta = 0.405,
       K = 5, family = "OBF", Rbook = 1.028)
)

make_bounds <- function(K, alpha, family, Delta = 0.25) {
  tt <- equal_times(K)
  if (family == "Pocock") {
    c0 <- pocock_const(K, alpha)
    list(bounds = rep(c0, K), C = c0, t = tt)
  } else if (family == "OBF") {
    C <- obf_const(K, alpha)
    list(bounds = C / sqrt(tt), C = C, t = tt)
  } else {
    C <- wt_const(K, alpha, Delta)
    list(bounds = C * tt^(Delta - 0.5), C = C, t = tt)
  }
}

for (d in design) {
  b <- make_bounds(d$K, d$alpha, d$family, if (is.null(d$Delta)) 0.25 else d$Delta)
  If <- If2(d$alpha, d$power, d$delta)
  dp <- drift_for_power(b$bounds, b$t, d$power)
  IK <- (dp / d$delta)^2
  R <- IK / If
  cat(sprintf("%-10s K=%d %-6s If2=%.4f  IK=%.4f  R=%.4f (书 %.3f)  C=%.4f\n",
              d$name, d$K, d$family, If, IK, R, d$Rbook, b$C))
}

# ---------- 2. 配对比较与交叉试验 ----------
cat("\n===== 2. 配对比较与交叉试验 =====\n")

# 2.1 配对：sigma_tilde^2=6, delta=1, K=5, OBF, alpha=.05, power=.9
If_pair <- If2(0.05, 0.9, 1)
R_pair <- 1.026
IK_pair <- R_pair * If_pair
cat(sprintf("配对：If2=%.4f, IK=%.4f, I_k=%.4f k, n_k=%.4f k\n",
            If_pair, IK_pair, IK_pair / 5, 6 * IK_pair / 5))
# 边界与拒绝阈值
C_pair <- obf_const(5, 0.05)
cat(sprintf("  C_B(5,.05)=%.4f; 拒绝阈值 2.040*sqrt(5/k)*sqrt(78k)=%.4f\n",
            C_pair, C_pair * sqrt(5 * 78)))

# 2.2 交叉：sigma^2=9, delta=.6, K=4, WT(.25), alpha=.05, power=.8
If_cross <- If2(0.05, 0.8, 0.6)
R_cross <- 1.065
IK_cross <- R_cross * If_cross
cat(sprintf("交叉：If2=%.4f, IK=%.4f, n_k=%.4f k, 每组取整 27\n",
            If_cross, IK_cross, 9 * IK_cross / (2 * 4)))
C_cross <- wt_const(4, 0.05, 0.25)
cat(sprintf("  C_WT(4,.05,.25)=%.4f; 阈值 2.113*3*sqrt(54k)*(k/4)^-.25 = %.4f k^.25\n",
            C_cross, C_cross * 3 * sqrt(2 * 27) * 4^0.25))
# 用 n_k=27k 直接核对
tt <- equal_times(4)
bounds_cross <- C_cross * tt^(-0.25)
cat(sprintf("  n_k=27k 时 Z 边界：%s\n",
            paste(sprintf("%.4f", bounds_cross), collapse = ", ")))
cat(sprintf("  等价的和阈值：%s\n",
            paste(sprintf("%.4f", bounds_cross * sqrt(18 * 27 * (1:4))),
                  collapse = ", ")))

# ---------- 3. 二元数据 ----------
cat("\n===== 3. 二元数据 =====\n")

# 3.1 单样本 p0=.6, delta=.2, K=4, Pocock, alpha=.05, power=.9
If_bin1 <- If2(0.05, 0.9, 0.2)
R_bin1 <- 1.183
IK_bin1 <- R_bin1 * If_bin1
cat(sprintf("单样本比例：If2=%.4f, IK=%.4f, n4=%.4f -> 76 (每组 19)\n",
            If_bin1, IK_bin1, 0.24 * IK_bin1))
cP4 <- pocock_const(4, 0.05)
cat(sprintf("  C_P(4,.05)=%.4f; |p_hat-.6| 阈值 = %.4f/sqrt(k)\n",
            cP4, cP4 * sqrt(0.24 / 19)))

# 3.2 两样本 pA=pB, delta=.2, K=8, OBF, alpha=.05, power=.8
If_bin2 <- If2(0.05, 0.8, 0.2)
R_bin2 <- 1.037
IK_bin2 <- R_bin2 * If_bin2
cat(sprintf("两样本比例：If2=%.4f, IK=%.4f, n8=%.4f -> 104 (每组 13)\n",
            If_bin2, IK_bin2, IK_bin2 / 2))
CB8 <- obf_const(8, 0.05)
cat(sprintf("  C_B(8,.05)=%.4f; |diff| 阈值 = %.4f*sqrt(p~(1-p~))/k\n",
            CB8, CB8 * sqrt(8 / 6.5)))

# ---------- 4. 对数秩 ----------
cat("\n===== 4. 成组序贯对数秩 =====\n")
If_lr <- If2(0.05, 0.8, 0.405)
R_lr <- 1.028
IK_lr <- R_lr * If_lr
cat(sprintf("对数秩：If2=%.4f, IK=%.4f, 约需死亡数 4*IK=%.1f\n",
            If_lr, IK_lr, 4 * IK_lr))
CB5 <- obf_const(5, 0.05)
cat(sprintf("  C_B(5,.05)=%.4f; 边界 2.040*sqrt(5/k)\n", CB5))

# ---------- 5. 表 4.1：组规模偏离设计值 ----------
cat("\n===== 5. 表 4.1：组规模不等于设计值 =====\n")

patterns <- list(
  Pocock = list(
    `1` = c(21, 42, 63, 84, 105),
    `2` = c(18, 36, 54, 72, 90),
    `3` = c(23, 46, 69, 92, 115),
    `4` = c(30, 50, 55, 86, 105),
    `5` = c(12, 31, 57, 81, 105),
    `6` = c(13, 42, 56, 78, 99),
    `7` = c(26, 40, 63, 96, 110)
  ),
  OBF = list(
    `1` = c(18, 36, 54, 72, 90),
    `2` = c(16, 32, 48, 64, 80),
    `3` = c(20, 40, 60, 80, 100),
    `4` = c(26, 39, 50, 76, 90),
    `5` = c(10, 27, 55, 66, 90),
    `6` = c(11, 38, 59, 65, 83),
    `7` = c(27, 40, 57, 73, 96)
  ),
  WT = list(
    `1` = c(18, 36, 54, 72, 90),
    `2` = c(16, 32, 48, 64, 80),
    `3` = c(20, 40, 60, 80, 100),
    `4` = c(26, 39, 50, 76, 90),
    `5` = c(10, 27, 55, 66, 90),
    `6` = c(11, 38, 59, 65, 83),
    `7` = c(27, 40, 57, 73, 96)
  )
)

table41 <- function(family) {
  K <- 5; alpha <- 0.05
  b <- make_bounds(K, alpha, family)
  pats <- patterns[[family]]
  out <- matrix(NA_real_, length(pats), 2,
                dimnames = list(names(pats), c("typeI", "power")))
  for (i in seq_along(pats)) {
    nk <- pats[[i]]
    tt <- nk / nk[K]
    drift <- sqrt(nk[K] / 8)   # sigma^2=4, equal arms: I_K=n_K/(2*4)
    out[i, 1] <- cross_prob(b$bounds, tt, 201, 0)
    out[i, 2] <- cross_prob(b$bounds, tt, 201, drift)
  }
  out
}

book41 <- list(
  Pocock = cbind(typeI = c(.050,.050,.050,.046,.054,.051,.049),
                 power = c(.910,.860,.934,.909,.909,.892,.923)),
  OBF = cbind(typeI = c(.050,.050,.050,.049,.051,.049,.051),
              power = c(.912,.877,.937,.911,.912,.888,.928)),
  WT = cbind(typeI = c(.050,.050,.050,.049,.052,.048,.050),
             power = c(.901,.864,.929,.901,.901,.875,.919))
)

for (fam in c("Pocock", "OBF", "WT")) {
  got <- table41(fam)
  cat(sprintf("\n%s：\n", fam))
  print(round(got, 3))
  cat(sprintf("  与表 4.1 最大绝对差：Type I %.3f, power %.3f\n",
              max(abs(got[, 1] - book41[[fam]][, 1])),
              max(abs(got[, 2] - book41[[fam]][, 2]))))
}

# ---------- 6. 表 4.2：pi (k/K)^r 的信息水平 ----------
cat("\n===== 6. 表 4.2：信息水平 pi (k/K)^r =====\n")

table42 <- function(K, family) {
  b <- make_bounds(K, 0.05, family)
  dplan <- drift_for_power(b$bounds, equal_times(K), 0.9)
  grid <- expand.grid(r = c(0.8, 1, 1.25), pi = c(0.9, 1, 1.1))
  out <- matrix(NA_real_, nrow(grid), 2,
                dimnames = list(NULL, c("typeI", "power")))
  for (i in seq_len(nrow(grid))) {
    tt <- (seq_len(K) / K)^grid$r[i]
    out[i, 1] <- cross_prob(b$bounds, tt, 201, 0)
    out[i, 2] <- cross_prob(b$bounds, tt, 201, dplan * sqrt(grid$pi[i]))
  }
  cbind(grid, as.data.frame(out))
}

for (K in c(2, 5, 10)) {
  for (fam in c("Pocock", "OBF")) {
    cat(sprintf("\nK=%d, %s：\n", K, fam))
    print(round(table42(K, fam), 3), row.names = FALSE)
  }
}

# 抽查表 4.2 的若干格
cat("\n抽查（书值 -> 复算）：\n")
chk <- list(
  list(K = 5, fam = "Pocock", r = 0.8, pi = 0.9, tI = .047, pw = .867),
  list(K = 5, fam = "OBF", r = 1.25, pi = 1.1, tI = .052, pw = .926),
  list(K = 10, fam = "Pocock", r = 1.25, pi = 0.9, tI = .055, pw = .863),
  list(K = 10, fam = "OBF", r = 0.8, pi = 1.1, tI = .047, pw = .924)
)
for (x in chk) {
  tab <- table42(x$K, x$fam)
  row <- which(abs(tab$r - x$r) < 1e-9 & abs(tab$pi - x$pi) < 1e-9)
  cat(sprintf("  K=%d %s r=%.2f pi=%.1f：书 %.3f/%.3f，复算 %.3f/%.3f\n",
              x$K, x$fam, x$r, x$pi, x$tI, x$pw,
              tab$typeI[row], tab$power[row]))
}

# ---------- 7. 成组序贯 t 检验 ----------
cat("\n===== 7. 成组序贯 t 检验 =====\n")

# 7.1 §4.6.2.1：两治疗比较，K=4, alpha=.01, OBF, m=8/组/臂
K <- 4; m <- 8; alpha <- 0.01
CB <- obf_const(K, alpha)
cat(sprintf("7.1 K=4, alpha=.01: C_B(4,.01)=%.4f; c_k=%.4f/sqrt(k)\n",
            CB, CB * sqrt(K)))
# 精确固定样本近似 (4.11)
ncp <- sqrt(16 / 1.01)
pow_formula <- pt(qt(1 - alpha / 2, df = 2 * m * K - 2),
                  2 * m * K - 2, ncp = ncp, lower.tail = FALSE)
cat(sprintf("  式 (4.11) 功效（delta=sigma）：%.4f\n", pow_formula))

# 模拟：200000 次重复
sim_gs_t <- function(nsim = 200000, delta = 0, seed = 20261104) {
  set.seed(seed)
  rej <- logical(nsim)
  for (s in seq_len(nsim)) {
    xa <- rnorm(K * m, mean = delta)
    xb <- rnorm(K * m, mean = 0)
    csa <- cumsum(xa); csb <- cumsum(xb)
    cssa <- cumsum(xa^2); cssb <- cumsum(xb^2)
    for (k in seq_len(K)) {
      n <- m * k
      s2 <- (cssa[n] - csa[n]^2 / n + cssb[n] - csb[n]^2 / n) / (2 * (n - 1))
      Tk <- (csa[n] - csb[n]) / sqrt(2 * n * s2)
      ck <- qt(pnorm(CB / sqrt(k / K)), 2 * (n - 1))
      if (abs(Tk) >= ck) { rej[s] <- TRUE; break }
    }
  }
  mean(rej)
}
cat(sprintf("  模拟 200000 次：Type I=%.4f, power(delta=sigma)=%.4f\n",
            sim_gs_t(delta = 0), sim_gs_t(delta = 1, seed = 20261105)))

# 7.2 §4.6.2.2：协变量调整，K=6, alpha=.05, OBF, n_k=26k, n6=156, p=6
K2 <- 6; alpha2 <- 0.05; n6 <- 156; p2 <- 6
CB2 <- obf_const(K2, alpha2)
cat(sprintf("\n7.2 K=6, alpha=.05: C_B(6,.05)=%.4f; c_k=%.4f/sqrt(k)\n",
            CB2, CB2 * sqrt(K2)))
R2 <- 1.032
for (s2 in c(1.0, 1.2, 1.5)) {
  ncp2 <- 0.5 / sqrt(R2 * s2 / 39)
  pw <- pt(qt(1 - alpha2 / 2, df = n6 - p2), n6 - p2,
           ncp = ncp2, lower.tail = FALSE)
  cat(sprintf("  sigma^2=%.1f: 非中心参数=%.4f, 式 (4.11) 功效=%.4f\n",
              s2, ncp2, pw))
}
# 式 (4.12) 的粗近似
for (s2 in c(1.0, 1.2, 1.5)) {
  pw12 <- pnorm(0.5 / sqrt(R2 * s2 / 39) - qnorm(0.975))
  cat(sprintf("  sigma^2=%.1f: 式 (4.12) 功效=%.4f\n", s2, pw12))
}

# ---------- 8. 案例：监查时点漂移 ----------
cat("\n===== 8. 案例：监查时点漂移（教学构造）=====\n")
K <- 5; alpha <- 0.05; power_target <- 0.9; delta <- 0.2
tt_plan <- equal_times(K)
scenarios <- list(
  `计划等距` = c(0.2, 0.4, 0.6, 0.8, 1.0),
  `前松后紧` = c(0.10, 0.25, 0.50, 0.75, 1.0),
  `前紧后松` = c(0.40, 0.55, 0.70, 0.85, 1.0),
  `日历驱动` = c(0.12, 0.31, 0.55, 0.79, 1.0)
)
for (fam in c("Pocock", "OBF")) {
  b <- make_bounds(K, alpha, fam)
  dplan <- drift_for_power(b$bounds, tt_plan, power_target)
  cat(sprintf("\n%s：计划 drift=%.4f（=delta sqrt(I_K)）\n", fam, dplan))
  for (nm in names(scenarios)) {
    tt <- scenarios[[nm]]
    tI <- cross_prob(b$bounds, tt, 201, 0)
    pw <- cross_prob(b$bounds, tt, 201, dplan * sqrt(0.95))
    cat(sprintf("  %-8s Type I=%.4f, power(pi=.95)=%.4f\n", nm, tI, pw))
  }
}

cat("\n完成。\n")
