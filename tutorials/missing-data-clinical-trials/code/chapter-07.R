#!/usr/bin/env Rscript
# ============================================================
# 第 7 章　非随机缺失假设下的分析
# 复算脚本（base R，无外部包）
#
#   1. 模拟一份带 MNAR 退出的纵向试验（教学构造）
#   2. 手写序贯多重填补：MAR / CCMV / CR / J2R / BOCF-like / LOCF-like
#   3. δ 调整的三种变体；单次与逐访视的累积效应
#   4. 联合建模的 A -> B 映射：A* 的编码不变性
#   5. 二分类结局的 δ 调整与转折点
#   6. 表 7.3 / 7.5 / 7.9 / 7.10 / 7.11 的内部一致性核对
#   7. 表 7.8 的百分比核对
#
# 原书没有公开受试者级数据。本脚本的数据全部是教学构造，
# 不能与书上数字逐位对照；凡是与书上数字比较的地方，
# 比较的是「结构与方向」，不是「逐位相等」。
# 实际运行日期：2026-10-20
# ============================================================

cat("R:", R.version.string, "\n\n")
set.seed(20140101)

## ------------------------------------------------------------
## 0. 工具函数
## ------------------------------------------------------------

# Rubin 合并（与第 6 章一致）
rubin <- function(q, u) {
  M <- length(q)
  qb <- mean(q)
  W  <- mean(u)
  B  <- var(q)
  T  <- W + (1 + 1 / M) * B
  se <- sqrt(T)
  df <- (M - 1) * (1 + W / ((1 + 1 / M) * B))^2
  p  <- 2 * pt(-abs(qb / se), df)
  c(q = qb, se = se, lo = qb - qt(0.975, df) * se,
    hi = qb + qt(0.975, df) * se, p = p, df = df,
    lambda = ((1 + 1 / M) * B) / T)
}

# 从后验抽一组 (beta, sigma2)，再预测
draw_and_impute <- function(Xd, yd, Xm) {
  p   <- ncol(Xd)
  dfr <- length(yd) - p
  if (dfr < 3) return(rep(NA_real_, nrow(Xm)))
  fit <- lm.fit(Xd, yd)
  if (any(is.na(fit$coefficients))) return(rep(NA_real_, nrow(Xm)))
  s2  <- sum(fit$residuals^2) / rchisq(1, dfr)
  V   <- solve(crossprod(Xd))
  beta <- fit$coefficients + drop(rnorm(p) %*% chol(s2 * V))
  drop(Xm %*% beta) + rnorm(nrow(Xm)) * sqrt(s2)
}

# 构造设计阵：基线 + 此前各访视（或只用基线）
make_X <- function(idx, j, yc, base, arm, baseline_only = FALSE,
                   include_arm = FALSE) {
  cols <- list(1, base[idx])
  if (include_arm) cols <- c(cols, list(arm[idx]))
  if (!baseline_only && j > 1) {
    for (k in 1:(j - 1)) cols <- c(cols, list(yc[idx, k]))
  }
  do.call(cbind, cols)
}

## ------------------------------------------------------------
## 1. 模拟（教学构造）
##    2 组各 150 例，基线后 5 次访视，结局为原始评分。
##    退出之后，真实结局每次访视额外恶化 1.2 分——这是
##    我们埋进去的 MNAR 机制。MAR 填补看不见它。
## ------------------------------------------------------------
cat("=== 1. 模拟一份带 MNAR 退出的纵向试验（教学构造）===\n")

n_arm <- 150
J     <- 5
n     <- 2 * n_arm
arm   <- rep(c(0, 1), each = n_arm)          # 0 = 对照，1 = 试验
base  <- rnorm(n, 40, 8)
b_i   <- rnorm(n, 0, 4)                       # 随机截距
s_i   <- rnorm(n, 0, 1.2)                     # 随机斜率

# 真实均值轨迹（越高越差）
mu_ctl <- c(0.5, 1.0, 1.5, 2.0, 2.5)
mu_exp <- c(-1.5, -3.0, -4.0, -4.5, -5.0)
mu <- rbind(mu_ctl, mu_exp)[arm + 1, , drop = FALSE]

rho <- 0.6
Z   <- matrix(rnorm(n * J), n, J)
E   <- matrix(NA_real_, n, J)
E[, 1] <- Z[, 1]
for (j in 2:J) E[, j] <- rho * E[, j - 1] + sqrt(1 - rho^2) * Z[, j]
E   <- E * 4                                   # 残差 SD = 4

# 原始评分轨迹
Y0 <- base + b_i + s_i * (1:J) + mu + E

# 退出时间：风险依赖于「相对基线变化」的残差（越差越容易退），
# 试验组再高一点。参数经校准，使对照约 33%、试验约 47% 退出。
Rres <- Y0 - base - mu                         # 相对基线变化的残差
L <- integer(n)
for (i in 1:n) {
  L[i] <- J
  for (j in 1:J) {
    eta <- -2.4 + 0.05 * Rres[i, j] + 0.30 * arm[i]
    if (runif(1) < plogis(eta)) { L[i] <- j - 1; break }
  }
}
L[L < 1] <- 1                                  # 至少观测到第 1 次访视

# 退出之后额外恶化：每次访视 +1.2
Ytrue <- Y0
for (i in 1:n) {
  if (L[i] < J) {
    for (j in (L[i] + 1):J) Ytrue[i, j] <- Ytrue[i, j] + 1.2 * (j - L[i])
  }
}

# 删失
Yobs <- Ytrue
for (i in 1:n) if (L[i] < J) Yobs[i, (L[i] + 1):J] <- NA

cat(sprintf("样本量 %d（每组 %d），访视 %d 次\n", n, n_arm, J))
cat(sprintf("各组退出比例：对照 %.1f%%，试验 %.1f%%\n",
            100 * mean(L[arm == 0] < J), 100 * mean(L[arm == 1] < J)))
cat("各访视仍观测到的例数：")
cat(colSums(!is.na(Yobs)), "\n")

chg <- function(Y) Y - base                     # 相对基线的变化
truth <- mean(chg(Ytrue)[arm == 1, J]) - mean(chg(Ytrue)[arm == 0, J])
cc    <- mean(chg(Yobs)[arm == 1, J], na.rm = TRUE) -
         mean(chg(Yobs)[arm == 0, J], na.rm = TRUE)
cat(sprintf("\n真实第 5 次访视组间差（试验 - 对照，负值=试验更好）：%.3f\n", truth))
cat(sprintf("完成者分析：%.3f（偏 %+.3f）\n\n", cc, cc - truth))

## ------------------------------------------------------------
## 2. 序贯多重填补
## ------------------------------------------------------------
cat("=== 2. 序贯多重填补：不同识别性约束 ===\n")

seq_mi <- function(Y, base, arm, M, donor, by_arm = TRUE,
                   baseline_only = FALSE, delta = 0,
                   delta_variant = "none") {
  n <- nrow(Y); J <- ncol(Y)
  L <- apply(!is.na(Y), 1, function(r) max(c(0, which(r))))
  out <- vector("list", M)
  for (m in 1:M) {
    yc <- Y
    for (j in 1:J) {
      miss <- which(is.na(Y[, j]))
      if (!length(miss)) next
      if (by_arm) {
        for (a in 0:1) {
          mi <- miss[arm[miss] == a]
          if (!length(mi)) next
          d <- which(donor(j, yc, base, arm) & arm == a & !is.na(Y[, j]))
          inc_arm <- FALSE
          if (length(d) < 15) {                # 捐赠池太薄时退回合并估计
            d <- which(donor(j, yc, base, arm) & !is.na(Y[, j]))
            inc_arm <- length(unique(arm[d])) > 1
          }
          Xd <- make_X(d, j, yc, base, arm, baseline_only, inc_arm)
          Xm <- make_X(mi, j, yc, base, arm, baseline_only, inc_arm)
          yc[mi, j] <- draw_and_impute(Xd, Y[d, j], Xm)
        }
      } else {
        d <- which(donor(j, yc, base, arm) & !is.na(Y[, j]))
        inc_arm <- length(unique(arm[d])) > 1
        Xd <- make_X(d, j, yc, base, arm, baseline_only, inc_arm)
        Xm <- make_X(miss, j, yc, base, arm, baseline_only, inc_arm)
        yc[miss, j] <- draw_and_impute(Xd, Y[d, j], Xm)
      }
      # δ 调整：只作用于试验组、只作用于被填补的格子
      if (delta != 0 && delta_variant %in% c("single", "repeated")) {
        mi_d <- miss[arm[miss] == 1]
        if (length(mi_d)) {
          if (delta_variant == "repeated") {
            yc[mi_d, j] <- yc[mi_d, j] + delta
          } else {
            first <- mi_d[L[mi_d] + 1 == j]
            if (length(first)) yc[first, j] <- yc[first, j] + delta
          }
        }
      }
    }
    if (delta != 0 && delta_variant == "posthoc") {
      for (i in which(arm == 1 & L < J)) {
        for (j in (L[i] + 1):J) yc[i, j] <- yc[i, j] + delta * (j - L[i])
      }
    }
    out[[m]] <- yc
  }
  out
}

pool_diff <- function(completed, base, arm) {
  M <- length(completed)
  q <- u <- numeric(M)
  for (m in 1:M) {
    ch <- completed[[m]][, ncol(completed[[m]])] - base
    fit <- lm(ch ~ arm)
    q[m] <- coef(fit)[2]
    u[m] <- vcov(fit)[2, 2]
  }
  rubin(q, u)
}

M <- 50
all_cc <- apply(!is.na(Yobs), 1, all)

scen <- list(
  MAR  = function(j, yc, b, a) rep(TRUE, length(a)),
  CCMV = function(j, yc, b, a) all_cc,
  CR   = function(j, yc, b, a) a == 0,
  J2R  = function(j, yc, b, a) a == 0
)

res <- list()
res$MAR  <- pool_diff(seq_mi(Yobs, base, arm, M, scen$MAR,  by_arm = TRUE), base, arm)
res$CCMV <- pool_diff(seq_mi(Yobs, base, arm, M, scen$CCMV, by_arm = TRUE), base, arm)
res$CR   <- pool_diff(seq_mi(Yobs, base, arm, M, scen$CR,   by_arm = FALSE), base, arm)
res$J2R  <- pool_diff(seq_mi(Yobs, base, arm, M, scen$J2R,  by_arm = FALSE,
                             baseline_only = TRUE), base, arm)

cat(sprintf("%-6s %8s %8s %20s %8s\n", "假定", "估计", "SE", "95% CI", "p"))
for (nm in names(res)) {
  r <- res[[nm]]
  cat(sprintf("%-6s %8.2f %8.2f   [%6.2f, %6.2f] %8.4f\n",
              nm, r["q"], r["se"], r["lo"], r["hi"], r["p"]))
}
cat(sprintf("%-6s %8.2f\n", "真实", truth))

## ------------------------------------------------------------
## 2b. BOCF-like 与 LOCF-like（分布版，不是单一填补）
## ------------------------------------------------------------
cat("\n=== 2b. BOCF-like 与 LOCF-like（分布版）===\n")

bocf_mi <- function(Y, base, arm, M) {
  n <- nrow(Y)
  out <- vector("list", M)
  for (m in 1:M) {
    yc <- Y
    for (i in 1:n) {
      k <- sum(is.na(Y[i, ]))
      if (k > 0) yc[i, is.na(Y[i, ])] <- sample(base, k, replace = TRUE)
    }
    out[[m]] <- yc
  }
  out
}

locf_mi <- function(Y, base, arm, M) {
  n <- nrow(Y); J <- ncol(Y)
  L <- apply(!is.na(Y), 1, function(r) max(c(0, which(r))))
  out <- vector("list", M)
  for (m in 1:M) {
    yc <- Y
    for (i in 1:n) {
      if (L[i] < J) {
        d <- which(arm == arm[i] & L == L[i])   # 同组、同一末次访视
        if (length(d) < 10) d <- which(L == L[i])
        vals <- Y[d, L[i]]
        yc[i, (L[i] + 1):J] <- sample(vals, J - L[i], replace = TRUE)
      }
    }
    out[[m]] <- yc
  }
  out
}

res$BOCF <- pool_diff(bocf_mi(Yobs, base, arm, M), base, arm)
res$LOCF <- pool_diff(locf_mi(Yobs, base, arm, M), base, arm)
for (nm in c("BOCF", "LOCF")) {
  r <- res[[nm]]
  cat(sprintf("%-6s %8.2f %8.2f   [%6.2f, %6.2f] %8.4f\n",
              nm, r["q"], r["se"], r["lo"], r["hi"], r["p"]))
}
cat(sprintf("%-6s %8.2f\n", "真实", truth))

## ------------------------------------------------------------
## 3. δ 调整的三种变体
## ------------------------------------------------------------
cat("\n=== 3. δ 调整的三种变体（δ = 1，只作用于试验组）===\n")

res_d <- list()
res_d$single   <- pool_diff(seq_mi(Yobs, base, arm, M, scen$MAR,
                                   delta = 1, delta_variant = "single"), base, arm)
res_d$repeated <- pool_diff(seq_mi(Yobs, base, arm, M, scen$MAR,
                                   delta = 1, delta_variant = "repeated"), base, arm)
res_d$posthoc  <- pool_diff(seq_mi(Yobs, base, arm, M, scen$MAR,
                                   delta = 1, delta_variant = "posthoc"), base, arm)

cat(sprintf("%-10s %8s %8s %20s\n", "变体", "估计", "SE", "95% CI"))
for (nm in names(res_d)) {
  r <- res_d[[nm]]
  cat(sprintf("%-10s %8.2f %8.2f   [%6.2f, %6.2f]\n",
              nm, r["q"], r["se"], r["lo"], r["hi"]))
}
cat(sprintf("%-10s %8.2f\n", "真实", truth))

# 单次 vs 逐访视：在 AR(1) 填补模型下的终点累积效应
#   单次：δ 只在首个缺失访视加一次，之后靠相关传递 → δ·ρ^(k-1)
#   逐访视：每次访视都加 δ，且用调整后的值作预测变量 → δ·(1-ρ^k)/(1-ρ)
cat("\n单次 vs 逐访视的终点累积效应（δ = 1，退出后还有 k = 4 次访视）\n")
cat(sprintf("%6s %18s %18s\n", "rho", "单次 δ·rho^(k-1)", "逐访视 几何和"))

set.seed(99)
k <- 4
verify <- function(r) {
  nv <- 20000
  x <- matrix(0, nv, k)
  for (t in 2:k) x[, t] <- r * x[, t - 1] + sqrt(1 - r^2) * rnorm(nv)
  s <- numeric(k); s[1] <- 1
  for (t in 2:k) s[t] <- r * s[t - 1]
  rep_ <- numeric(k); rep_[1] <- 1
  for (t in 2:k) rep_[t] <- r * rep_[t - 1] + 1
  c(single = s[k], repeated = rep_[k])
}

for (r in c(0, 0.3, 0.6, 0.9)) {
  v <- verify(r)
  cat(sprintf("%6.1f %18.3f %18.3f   （解析式）\n", r,
              if (r == 0) 0 else r^(k - 1),
              if (r == 0) k else (1 - r^k) / (1 - r)))
  cat(sprintf("       %18.3f %18.3f   （模拟校验）\n", v["single"], v["repeated"]))
}

## ------------------------------------------------------------
## 4. 联合建模的 A -> B：A* 的编码不变性
## ------------------------------------------------------------
cat("\n=== 4. A 与 A*：编码不变性 ===\n")

set.seed(11)
# 国家不均衡（20 : 12 : 8），这样两套编码下的参照水平差别更明显
d <- do.call(rbind, lapply(1:3, function(cc) {
  expand.grid(arm = 0:1, visit = 1:3, country = cc,
              rep = 1:c(20, 12, 8)[cc])
}))
d$y <- 10 + 2 * d$arm + 3 * d$visit + 0.5 * d$arm * d$visit +
       c(0, 1, -1)[d$country] + rnorm(nrow(d), 0, 0.6)
d$visit_f <- factor(d$visit, levels = 1:3)
d$country_f <- factor(d$country, levels = 1:3)

# 模型 7.3：E[Y] = A_jk + Σ_s X_is β_s
# 这里 X 只有 country。A_jk 是「访视 × 治疗」的格子截距参数。
# 注意：两套编码下 country 的参照类别不同（第 1 类 vs 平均水平），
# 因此 A 本身不同；A* = A + 平均协变量偏移 才是不变量。
fit_ref <- lm(y ~ arm * visit_f + country_f, data = d)
fit_sum <- lm(y ~ arm * visit_f + C(country_f, contr.sum), data = d)

# 格子截距：截距 + arm + visit + arm:visit 的系数组合
cell_A <- function(b, arm_lab, visit_lab) {
  a  <- if (arm_lab == 0) 0 else unname(b["arm"])
  v  <- if (visit_lab == 1) 0 else unname(b[paste0("visit_f", visit_lab)])
  av <- if (arm_lab == 0 || visit_lab == 1) 0 else
          unname(b[paste0("arm:visit_f", visit_lab)])
  unname(b["(Intercept)"]) + a + v + av
}

A_ref <- outer(0:1, 1:3, Vectorize(cell_A, vectorize.args = c("arm_lab", "visit_lab")),
               b = coef(fit_ref))
A_sum <- outer(0:1, 1:3, Vectorize(cell_A, vectorize.args = c("arm_lab", "visit_lab")),
               b = coef(fit_sum))

# 平均协变量偏移：只对协变量 country 求平均，不含 arm/visit
off <- function(fit, form) {
  X <- model.matrix(form, data = d)
  b <- coef(fit)
  cov_cols <- grep("country", names(b))
  mean(drop(X[, cov_cols, drop = FALSE] %*% b[cov_cols]))
}
off_ref <- off(fit_ref, ~ arm * visit_f + country_f)
off_sum <- off(fit_sum, ~ arm * visit_f + C(country_f, contr.sum))

A_ref_s <- A_ref + off_ref
A_sum_s <- A_sum + off_sum

cat("参照编码的 A（行 = 对照/试验，列 = 访视 1–3）：\n"); print(round(A_ref, 4))
cat("和为零编码的 A：\n"); print(round(A_sum, 4))
cat("两者之差（编码不同，A 就不同）：\n"); print(round(A_ref - A_sum, 4))
cat(sprintf("\n平均协变量偏移：参照编码 %.4f，和为零编码 %.4f\n",
            off_ref, off_sum))
cat("\nA* = A + 平均协变量偏移，参照编码：\n"); print(round(A_ref_s, 4))
cat("A*，和为零编码：\n"); print(round(A_sum_s, 4))
cat("两者之差（应接近 0）：\n"); print(round(A_ref_s - A_sum_s, 10))
cat(sprintf("最大绝对差：%.2e\n", max(abs(A_ref_s - A_sum_s))))

## ------------------------------------------------------------
## 5. 二分类结局：δ 调整与转折点
## ------------------------------------------------------------
cat("\n=== 5. 二分类结局的 δ 调整与转折点（教学构造）===\n")

set.seed(2014)
n_b <- 550
arm_b <- rep(0:1, each = n_b)
base_b <- rnorm(2 * n_b, 30, 6)
p_resp <- plogis(-0.2 + 0.55 * arm_b - 0.03 * (base_b - 30))
resp <- rbinom(2 * n_b, 1, p_resp)
drop_p <- ifelse(arm_b == 1, 0.25, 0.30)
drop <- rbinom(2 * n_b, 1, drop_p)
resp_obs <- resp
resp_obs[drop == 1] <- NA

cat(sprintf("观测到的应答率：对照 %.1f%%，试验 %.1f%%\n",
            100 * mean(resp_obs[arm_b == 0], na.rm = TRUE),
            100 * mean(resp_obs[arm_b == 1], na.rm = TRUE)))

# 注意：glm 默认会丢掉缺失行，predict(fit) 只返回非缺失行。
# 必须用 newdata 才能拿到全部受试者的预测概率。
newd <- data.frame(arm_b = arm_b, base_b = base_b)
M_b <- 100
comp_b <- vector("list", M_b)
for (m in 1:M_b) {
  r <- resp_obs
  fit <- glm(r ~ arm_b + base_b, family = binomial)
  pr <- predict(fit, newdata = newd, type = "response")
  mi <- which(is.na(r))
  r[mi] <- rbinom(length(mi), 1, pr[mi])
  comp_b[[m]] <- r
}

pool_logor <- function(completed, arm, base) {
  q <- u <- numeric(length(completed))
  for (m in seq_along(completed)) {
    fit <- glm(completed[[m]] ~ arm + base, family = binomial)
    q[m] <- coef(fit)[2]
    u[m] <- vcov(fit)[2, 2]
  }
  rubin(q, u)
}

base_resp <- pool_logor(comp_b, arm_b, base_b)
cat(sprintf("MAR（δ=0）：log-OR = %.3f (SE %.3f)，p = %.4f，OR = %.2f\n",
            base_resp["q"], base_resp["se"], base_resp["p"],
            exp(base_resp["q"])))

flip_delta <- function(completed, arm, resp_obs, delta, seed) {
  set.seed(seed)
  out <- completed
  for (m in seq_along(out)) {
    cand <- which(arm == 1 & is.na(resp_obs) & out[[m]] == 1)
    if (length(cand)) {
      flip <- cand[runif(length(cand)) < delta]
      out[[m]][flip] <- 0
    }
  }
  out
}

deltas <- seq(0, 0.5, by = 0.05)
tp <- data.frame(delta = deltas, logor = NA, se = NA, p = NA)
for (i in seq_along(deltas)) {
  cc2 <- if (deltas[i] == 0) comp_b else
         flip_delta(comp_b, arm_b, resp_obs, deltas[i], 100 + i)
  r <- pool_logor(cc2, arm_b, base_b)
  tp$logor[i] <- r["q"]; tp$se[i] <- r["se"]; tp$p[i] <- r["p"]
}
cat("\nδ 与 p 值：\n")
print(data.frame(delta = tp$delta, OR = round(exp(tp$logor), 2),
                 p = round(tp$p, 4)))

cross <- which(tp$p > 0.05)[1]
if (!is.na(cross)) {
  cat(sprintf("\n转折点：δ ≈ %.2f（p 首次超过 0.05）\n", tp$delta[cross]))
} else {
  cat("\n在 δ ≤ 0.5 的范围内，p 值始终 ≤ 0.05。\n")
}

## ------------------------------------------------------------
## 6. 表 7.3 / 7.5 / 7.9 / 7.10 / 7.11 的内部一致性
## ------------------------------------------------------------
cat("\n=== 6. 原书各表的内部一致性核对 ===\n")
cat("判据：CI 应为 est ± 1.96*SE；p 应为 2*pnorm(-|est/SE|)。\n\n")

check_tab <- function(nm, est, se, lo, hi, p) {
  lo2 <- est - 1.96 * se
  hi2 <- est + 1.96 * se
  p2  <- 2 * pnorm(-abs(est / se))
  flag <- (abs(lo2 - lo) > 0.15) | (abs(hi2 - hi) > 0.15) | (abs(p2 - p) > 0.01)
  data.frame(表 = nm, 估计 = est, SE = se, CI下 = lo, CI上 = hi, p = p,
             复算CI下 = round(lo2, 2), 复算CI上 = round(hi2, 2),
             复算p = round(p2, 4), 不符 = ifelse(flag, "**", ""))
}

t73 <- check_tab("7.3",
  c(-4.7, -3.7, -4.4, -2.8), c(2.6, 2.5, 2.6, 2.4),
  c(-9.7, -8.7, 9.4, -7.4), c(0.31, 1.1, 0.67, 1.8),
  c(0.0657, 0.1327, 0.0893, 0.2333))

t75 <- check_tab("7.5",
  c(19.7, 19.9), c(7.5, 6.4), c(9.8, 7.3), c(32.5, 37.2),
  c(0.0084, 0.002))

t79 <- check_tab("7.9",
  c(-5.1, -4.9, -4.8, -3.2, -4.1, -2.9, -1, 0.3, -4.3),
  c(2.5, 2.3, 2.7, 2.6, 2.5, 2.6, 2.7, 2.6, 2.3),
  c(-10, -9.5, -10.1, -8.2, -9, -8, -5.8, -7.1, -0.4),
  c(-0.4, -0.2, 0.5, 1.9, 0.9, 2.2, 3.8, 3.5, 9),
  c(0.0314, 0.0427, 0.0774, 0.2208, 0.1102, 0.2596, 0.6811, 0.5023, 0.0724))

t710 <- check_tab("7.10",
  c(18.4, 13.1, 19.1, 15.8, 13.1, 10.5, 7.9, 16.3, 18.1),
  c(6.3, 6.4, 6.5, 6.3, 6.4, 6.5, 6.7, 6.4, 6.4),
  c(6, 0.6, 6.4, 3.4, 0.6, -2.2, -5.1, 3.6, 5.6),
  c(30.8, 25.7, 31.8, 28.3, 25.7, 23.3, 20.9, 28.9, 30.5),
  c(0.0035, 0.0399, 0.0032, 0.0128, 0.0399, 0.1059, 0.2354, 0.0119, 0.0045))

t711 <- check_tab("7.11",
  c(0.26, 0.27, -0.36, 0.12, 0.19, 0.28, 0.26, 0.18),
  c(0.15, 0.12, 0.14, 0.15, 0.15, 0.14, 0.14, 0.15),
  c(0.96, 1.03, 0.54, 0.84, 0.90, 1, 0.98, 0.89),
  c(1.75, 1.67, 0.91, 1.50, 1.62, 1.75, 1.72, 1.61),
  c(0.0847, 0.0254, 0.0106, 0.418, 0.2084, 0.05, 0.0666, 0.2439))

print(t73, row.names = FALSE)
print(t75, row.names = FALSE)
print(t79, row.names = FALSE)
print(t710, row.names = FALSE)

cat("\n表 7.11 的 CI 印在对数优势比尺度，不能直接与估计值比。\n")
cat("对数尺度复算：\n")
print(data.frame(复算下 = round(t711$估计 - 1.96 * t711$SE, 3),
                 书上下 = round(log(t711$CI下), 3),
                 复算上 = round(t711$估计 + 1.96 * t711$SE, 3),
                 书上上 = round(log(t711$CI上), 3),
                 p = t711$p, 复算p = round(t711$复算p, 4)))

## ------------------------------------------------------------
## 7. 表 7.8 的百分比核对
## ------------------------------------------------------------
cat("\n=== 7. 表 7.8 的百分比核对（n = 550 / 组）===\n")
t78 <- data.frame(
  访视 = 1:5,
  exp_MAR = c(49, 120, 292, 333, 364),
  exp_d01 = c(49, 119, 289, 331, 354),
  ctl_MAR = c(17, 113, 250, 296, 330)
)
t78$exp_MAR_pct <- round(100 * t78$exp_MAR / 550, 1)
t78$exp_d01_pct <- round(100 * t78$exp_d01 / 550, 1)
t78$ctl_MAR_pct <- round(100 * t78$ctl_MAR / 550, 1)
print(t78)
cat(sprintf("\n试验组 MAR 与 δ=0.1 的应答人数差：%s（合计 %d）\n",
            paste(t78$exp_MAR - t78$exp_d01, collapse = ", "),
            sum(t78$exp_MAR - t78$exp_d01)))
cat(sprintf("终点访视的差：%d（正文说「多出 10 名」）\n",
            t78$exp_MAR[5] - t78$exp_d01[5]))

cat("\n完成。\n")

## ------------------------------------------------------------
## 8. 印刷精度的可行性检验：表里的数字能不能同时成立
## ------------------------------------------------------------
## 第 6 节用的是「复算值与印刷值相差不超过 0.15」这种宽松判据，
## 它会把四舍五入的噪声与真正的印刷错误混在一起。这一节换成
## 「可行性」判据：把每个印刷值看成它四舍五入所对应的区间，
## 然后问——是否存在一组 (est, SE, df)，能同时落进这三个区间？
##
##   est  ∈ [est ± 0.05]（一位小数）
##   SE   ∈ [SE  ± 0.05]
##   lo,hi∈ [· ± 0.05]
##   p    ∈ [p ± 0.00005]
##
## 若不存在，则该行在任何自由度下都不可能由同一组 est/SE 产生。
## 这比「差多少」强得多：它证明的不是「印错了」，而是
## 「按书自己给的数，这一行在算术上不成立」。

cat("\n=== 8. 印刷精度的可行性检验 ===\n")
cat("区间：est ±0.05，SE ±0.05，CI ±0.05，p ±0.00005。\n")
cat("在 est × SE × df 的网格上搜索，看能否同时复现 CI 两端与 p。\n\n")

feasible <- function(tab, row, est, se, lo, hi, p,
                     d_est = 0.05, d_se = 0.05, d_ci = 0.05, d_p = 5e-5) {
  es  <- seq(est - 3 * d_est, est + 3 * d_est, length.out = 121)
  ss  <- seq(se  - 3 * d_se,  se  + 3 * d_se,  length.out = 121)
  ss  <- ss[ss > 0]
  dfs <- c(seq(4, 30, by = 1), 35, 40, 50, 60, 80, 100, 150, 200, 500, 1000, Inf)
  qv  <- ifelse(is.infinite(dfs), qnorm(0.975), qt(0.975, dfs))
  # 每条约束「超出容差多少」——单位就是该量自己的单位，便于解读
  best <- Inf; bfit <- c(NA, NA, NA); bind <- NA_character_; braw <- NA_real_; ok <- FALSE
  for (e in es) for (s in ss) {
    a1 <- abs(e - est); a2 <- abs(s - se)
    z  <- abs(e / s)
    a3 <- pmax(abs(e - qv * s - lo), abs(e + qv * s - hi))
    pp <- ifelse(is.infinite(dfs), 2 * pnorm(-z), 2 * pt(-z, dfs))
    a5 <- abs(pp - p)
    # 五条约束量纲不同，先按「超出容差几倍」比较严重程度
    sc <- pmax(pmax(0, a1 - d_est) / d_est, pmax(0, a2 - d_se) / d_se,
               pmax(0, a3 - d_ci) / d_ci, pmax(0, a5 - d_p) / d_p)
    i <- which.min(sc); vv <- sc[i]
    if (vv < best) {
      raw <- c(a1, a2, a3[i], a5[i])
      best <- vv; bfit <- c(e, s, dfs[i])
      bind <- c("估计", "SE", "CI", "p")[which.max(raw)]
      braw <- max(raw)
    }
    if (vv <= 1e-9) { ok <- TRUE; break }
  }
  verdict <- if (ok) "一致"
             else if (best < 0.15) sprintf("%s 差 %.3f（临界）", bind, braw)
             else if (braw > 0.1) sprintf("%s 差 %.2f", bind, braw)
             else sprintf("%s 差 %.3f", bind, braw)
  data.frame(表 = tab, 行 = row,
             估计 = est, SE = se,
             CI = sprintf("(%.2f, %.2f)", lo, hi), p = p,
             判定 = verdict,
             最近est = round(bfit[1], 2), 最近SE = round(bfit[2], 2),
             最近df = bfit[3], stringsAsFactors = FALSE)
}

F <- rbind(
  feasible("7.3",  1, -4.7, 2.6,  -9.7,  0.31, 0.0657),
  feasible("7.3",  2, -3.7, 2.5,  -8.7,  1.10, 0.1327),
  feasible("7.3",  3, -4.4, 2.6,   9.4,  0.67, 0.0893),
  feasible("7.3",  4, -2.8, 2.4,  -7.4,  1.80, 0.2333),
  feasible("7.5",  1, 19.7, 7.5,   9.8, 32.50, 0.0084),
  feasible("7.5",  2, 19.9, 6.4,   7.3, 37.20, 0.0020),
  feasible("7.9",  1, -5.1, 2.5, -10.0, -0.40, 0.0314),
  feasible("7.9",  2, -4.9, 2.3,  -9.5, -0.20, 0.0427),
  feasible("7.9",  3, -4.8, 2.7, -10.1,  0.50, 0.0774),
  feasible("7.9",  4, -3.2, 2.6,  -8.2,  1.90, 0.2208),
  feasible("7.9",  5, -4.1, 2.5,  -9.0,  0.90, 0.1102),
  feasible("7.9",  6, -2.9, 2.6,  -8.0,  2.20, 0.2596),
  feasible("7.9",  7, -1.0, 2.7,  -5.8,  3.80, 0.6811),
  feasible("7.9",  8,  0.3, 2.6,  -7.1,  3.50, 0.5023),
  feasible("7.9",  9, -4.3, 2.3,  -0.4,  9.00, 0.0724),
  feasible("7.10", 1, 18.4, 6.3,   6.0, 30.80, 0.0035),
  feasible("7.10", 2, 13.1, 6.4,   0.6, 25.70, 0.0399),
  feasible("7.10", 3, 19.1, 6.5,   6.4, 31.80, 0.0032),
  feasible("7.10", 4, 15.8, 6.3,   3.4, 28.30, 0.0128),
  feasible("7.10", 6, 10.5, 6.5,  -2.2, 23.30, 0.1059),
  feasible("7.10", 7,  7.9, 6.7,  -5.1, 20.90, 0.2354),
  feasible("7.10", 8, 16.3, 6.4,   3.6, 28.90, 0.0119),
  feasible("7.10", 9, 18.1, 6.4,   5.6, 30.50, 0.0045))
print(F, row.names = FALSE)

## ------------------------------------------------------------
## 9. 逐条落实「不相容」的那几行：错误在哪、正确值该是多少
## ------------------------------------------------------------
cat("\n=== 9. 不相容各行的诊断 ===\n")

cat("\n-- 表 7.5：CI 与 SE 对不上 --\n")
for (r in list(c(19.7, 7.5, 9.8, 32.5), c(19.9, 6.4, 7.3, 37.2))) {
  est <- r[1]; se <- r[2]; lo <- r[3]; hi <- r[4]
  cat(sprintf("est %.1f, SE %.1f: CI 中点 %.2f（应等于 est），半宽 %.2f / %.2f = %.2f 倍 SE\n",
              est, se, (lo + hi) / 2, (hi - est), (est - lo),
              (hi - lo) / 2 / se))
  cat(sprintf("  est ± 1.96·SE = (%.2f, %.2f)\n", est - 1.96 * se, est + 1.96 * se))
}
cat("两个半宽一个 9.9 一个 12.8，方向都反了：若 SE=7.5，CI 应是 (5.0, 34.4)。\n")

cat("\n-- 表 7.9 第 1 行：p 值小到任何自由度都做不到 --\n")
z1 <- 5.1 / 2.5
cat(sprintf("行1 est/SE = 5.1/2.5 = %.3f → 正态 p = %.4f；书上印 0.0314\n", z1, 2 * pnorm(-z1)))
cat("t 分布的 p 值随 df 减小而增大，df=Inf 时取到下界。所以 0.0414 是这一行\n")
cat(sprintf("能达到的最小 p 值；要 p=0.0314 需 |z| = %.4f，与 2.040 不符。\n",
            qnorm(1 - 0.0314 / 2)))
cat(sprintf("再看 CI：(-10, -0.4) 的中点 %.2f、半宽 %.2f，而 est 印的是 -5.1。\n",
            (-10 - 0.4) / 2, (-0.4 + 10) / 2))
cat(sprintf("若取 est=-5.2, SE=2.45：CI = (%.2f, %.2f)，p = %.4f。\n",
            -5.2 - 1.96 * 2.45, -5.2 + 1.96 * 2.45, 2 * pnorm(-5.2 / 2.45)))
cat("无论怎么取，0.0314 都太小。最可能的错处是 p（应约 0.041），\n")
cat("其次 est 应为 -5.2（CI 中点）。\n")

cat("\n-- 表 7.9 第 2 行：独立复核（t 分布，小样本）--\n")
best2 <- NULL
for (df in 4:80) {
  q <- qt(0.975, df)
  e <- -4.9; s <- 2.3
  if (abs((e - q * s) - (-9.5)) < 0.35 && abs((e + q * s) - (-0.2)) < 0.35) {
    pp <- 2 * pt(-abs(e / s), df)
    if (is.null(best2) || abs(pp - 0.0427) < abs(best2[4] - 0.0427))
      best2 <- c(df, e - q * s, e + q * s, pp)
  }
}
if (!is.null(best2))
  cat(sprintf("df=%d: CI = (%.2f, %.2f), p = %.4f —— 与印刷的 (-9.5, -0.2) / 0.0427 相容\n",
              best2[1], best2[2], best2[3], best2[4]))
cat("结论：第 2 行自洽；只有第 1 行不相容。不是两行 p 值互换。\n")

cat("\n-- 表 7.3 第 2 行：差一个末位 --\n")
cat(sprintf("CI (-8.7, 1.1) 的中点 %.2f，而 est 印的是 -3.7；半宽 %.1f → SE = %.3f\n",
            (-8.7 + 1.1) / 2, (1.1 + 8.7) / 2, 4.9 / qnorm(0.975)))
cat(sprintf("取 est=-3.8, SE=2.5：CI = (%.1f, %.1f)；p = %.4f（书上 0.1327）\n",
            -3.8 - 1.96 * 2.5, -3.8 + 1.96 * 2.5, 2 * pnorm(-3.8 / 2.5)))
cat("只差一个末位，属于舍入/誊写，不是结构性错误。\n")

cat("\n-- 表 7.9 第 7、8、9 行 --\n")
cat(sprintf("行7: CI 半宽 4.80 → SE = %.3f；p=0.6811 → |est|/SE = %.3f → SE = %.3f\n",
            4.80 / 1.96, qnorm(1 - 0.6811 / 2), 1.0 / qnorm(1 - 0.6811 / 2)))
cat(sprintf("     取 est=-1.0, SE=2.45: CI = (%.2f, %.2f), p = %.4f —— 与书上完全一致\n",
            -1 - 1.96 * 2.45, -1 + 1.96 * 2.45, 2 * pnorm(-1 / 2.45)))
cat(sprintf("     书上 SE 印的是 2.7，不是 2.45\n"))
cat(sprintf("行8: CI 中点 %.2f，而 est 印的是 0.3；若 est=-1.8, SE=2.685: CI=(%.2f, %.2f), p=%.4f\n",
            (-7.1 + 3.5) / 2, -1.8 - 1.96 * 2.685, -1.8 + 1.96 * 2.685, 2 * pnorm(-1.8 / 2.685)))
cat(sprintf("行9: 取 est=-4.3, SE=2.4: CI = (%.2f, %.2f), p = %.4f；书上 CI 印成 (-0.4, 9.0)\n",
            -4.3 - 1.96 * 2.4, -4.3 + 1.96 * 2.4, 2 * pnorm(-4.3 / 2.4)))
cat("     两端的符号都反了：应为 (-9.0, 0.4)，印成 (-0.4, 9.0)。\n")

cat("\n-- 正文 p.312 的 SE --\n")
cat(sprintf("est 2.6, SE 6.8 → p = %.4f（书上 0.0001）\n", 2 * pnorm(-2.6 / 6.8)))
cat(sprintf("est 2.6, SE 0.68 → p = %.5f（四舍五入为 0.0001）\n", 2 * pnorm(-2.6 / 0.68)))
cat(sprintf("est 1.6, SE 0.69 → p = %.4f（书上 0.0188）\n", 2 * pnorm(-1.6 / 0.69)))
cat(sprintf("est 1.6, SE 0.68 → p = %.4f\n", 2 * pnorm(-1.6 / 0.68)))
cat("「6.8」应为「0.68」，小数点错位。\n")

cat("\n-- 表 7.8：百分比的小数位不一致 --\n")
n <- 550
cells <- data.frame(
  arm = c("试验 MAR", "试验 MAR", "试验 MAR", "试验 MAR", "试验 MAR",
          "试验 d=0.1", "试验 d=0.1", "试验 d=0.1", "试验 d=0.1", "试验 d=0.1",
          "对照 MAR", "对照 MAR", "对照 MAR", "对照 MAR", "对照 MAR"),
  k   = c(49, 120, 292, 333, 364,
          49, 119, 289, 331, 354,
          17, 113, 250, 296, 330),
  printed = c("9", "21.8", "53", "60.6", "66.2",
              "9", "21.7", "52.5", "60.2", "64.3",
              "3.1", "20.5", "45.5", "54", "60"))
cells$exact <- round(100 * cells$k / n, 3)
cells$round1 <- sprintf("%.1f", 100 * cells$k / n)
print(cells, row.names = FALSE)
cat("\n9、53、54、60 四格印成整数，其余一位小数；且 60.6 对应 60.545（应为 60.5），\n")
cat("64.3 对应 64.364（应为 64.4）。这是排版/显示口径不统一，不影响任何结论。\n")

cat("\n完成。\n")
