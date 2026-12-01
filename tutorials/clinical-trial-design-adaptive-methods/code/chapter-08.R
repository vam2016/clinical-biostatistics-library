# chapter-08.R — 第 8 章 迟发性毒性
# 复算表 8.1/8.2 的参数、分数化权重、KM 分数贡献、TITE 权重、
# EM 的 E 步与 M 步示例。仅使用 base R。
# 运行：Rscript code/chapter-08.R

t0 <- Sys.time()
cat("R version:", R.version.string, "\n")
cat("Start:", format(t0, "%Y-%m-%d %H:%M:%S"), "\n\n")
set.seed(20260801)

tau <- 3

## ------------------------------------------------------------------
## 1. 表 8.1 的三个情形：由 p_j 反算指数风险 lambda_j
## ------------------------------------------------------------------
cat("== 表 8.1：p_j -> lambda_j（tau = 3） ==\n")
scen <- list(
  "Scenario 1" = c(.07, .12, .17, .30, .45, .60),
  "Scenario 2" = c(.04, .08, .12, .15, .30, .50),
  "Scenario 3" = c(.20, .30, .45, .55, .60, .70)
)
for (nm in names(scen)) {
  p <- scen[[nm]]
  lambda <- -log(1 - p) / tau
  cat(nm, "\n  p     :", paste(sprintf("%.2f", p), collapse = " "),
      "\n  lambda:", paste(sprintf("%.4f", lambda), collapse = " "), "\n")
}
cat("\n")

## ------------------------------------------------------------------
## 2. 分数化贡献：指数模型下的解析值
## ------------------------------------------------------------------
cat("== 8.2 分数化贡献（p_T = 0.30, tau = 3） ==\n")
p_target <- .30
lambda <- -log(1 - p_target) / tau
u <- c(0, .5, 1, 1.5, 2, 2.5, 3)
yhat <- (exp(-lambda * u) - exp(-lambda * tau)) / exp(-lambda * u)
for (i in seq_along(u)) {
  cat(sprintf("u = %.1f 个月：S(u) = %.4f，y_hat = %.4f\n",
              u[i], exp(-lambda * u[i]), yhat[i]))
}
cat("\n")

## ------------------------------------------------------------------
## 3. KM 分数化：6 位患者的小例子
## ------------------------------------------------------------------
cat("== 8.2 案例：6 位患者的 KM 分数化 ==\n")
time  <- c(0.5, 1.2, 1.0, 2.0, 3.0, 0.8)
event <- c(1,   1,   0,   0,   0,   0)
# 患者 5 在 tau=3 时仍无毒性，按 0 处理；其余删失按分数处理

km_surv <- function(time, event, t0) {
  ord <- order(time)
  time <- time[ord]; event <- event[ord]
  s <- 1; out <- 1
  for (i in seq_along(time)) {
    if (event[i] == 1) {
      nrisk <- sum(time >= time[i])
      d <- sum(time == time[i] & event == 1)
      s <- s * (1 - d / nrisk)
    }
    if (t0 >= time[i]) out <- s
  }
  out
}

S_tau <- km_surv(time, event, tau)
cat("KM: S(3) =", round(S_tau, 4), "\n")
cat("id time event S(u) y_hat\n")
y <- numeric(length(time))
for (i in seq_along(time)) {
  if (event[i] == 1) {
    y[i] <- 1
    cat(sprintf("%2d %4.1f  %d   %.4f  1\n", i, time[i], event[i], 1))
  } else if (time[i] >= tau) {
    y[i] <- 0
    cat(sprintf("%2d %4.1f  %d   %.4f  0\n", i, time[i], event[i], S_tau))
  } else {
    Su <- km_surv(time, event, time[i])
    y[i] <- (Su - S_tau) / Su
    cat(sprintf("%2d %4.1f  %d   %.4f  %.4f\n", i, time[i], event[i], Su, y[i]))
  }
}
p_frac <- mean(y)
p_naive <- mean(event)
cat(sprintf("p_hat fractional = %.4f; naive = %.4f\n", p_frac, p_naive))
cat(sprintf("decision: fractional %s; naive %s (cL=0.2, cU=0.4)\n",
            if (p_frac > .4) "de-escalate" else if (p_frac < .2) "escalate" else "stay",
            if (p_naive > .4) "de-escalate" else if (p_naive < .2) "escalate" else "stay"))
cat("\n")

## ------------------------------------------------------------------
## 4. TITE 权重与分数化权重的方向
## ------------------------------------------------------------------
cat("== 8.4 TITE 权重 w = u/tau 与分数化 y_hat（p_T = 0.30） ==\n")
cat("u/tau   w_TITE   y_frac\n")
for (r in c(0, .25, .5, .75, 1)) {
  uu <- r * tau
  yf <- (exp(-lambda * uu) - exp(-lambda * tau)) / exp(-lambda * uu)
  cat(sprintf("%.2f    %.3f    %.3f\n", r, r, yf))
}
cat("\n")

## ------------------------------------------------------------------
## 5. EM 的 E 步与 M 步：一个数值示例
## ------------------------------------------------------------------
cat("== 8.5 EM 示例 ==\n")
# 当前 pi_j(alpha)=0.3，离散风险 lambda=(0.1,0.2,0.3)
pi_j <- .3
lam <- c(.1, .2, .3)
u_c <- 1.5
prod_surv <- prod(1 - lam[1:1])  # tau_k < 1.5 -> 只有 tau_1=1
y_em <- pi_j * prod_surv / (1 - pi_j + pi_j * prod_surv)
cat(sprintf("E-step: pi=%.2f, u=%.1f, prod=%.3f -> y_hat=%.4f\n",
            pi_j, u_c, prod_surv, y_em))
# M-step：K=3，d=(2,1,1)，C1 的 y_hat 合计 .5，C2 的合计 .2，C3 无删失
d <- c(2, 1, 1)
cy <- c(.5, .2, 0)
lam_new <- numeric(3)
for (k in 1:3) {
  den <- sum(d[k:3] + cy[k:3])
  lam_new[k] <- if (den > 0) d[k] / den else 0
}
cat("M-step: d =", paste(d, collapse = ","),
    "; sum y_hat in C =", paste(cy, collapse = ","), "\n")
cat("lambda_new =", paste(sprintf("%.4f", lam_new), collapse = " "), "\n\n")

## ------------------------------------------------------------------
## 6. 表 8.2 与三套骨架
## ------------------------------------------------------------------
cat("== 表 8.2：四种情形 ==\n")
tab82 <- rbind(
  Scenario1 = c(.05, .14, .18, .22, .26, .30),
  Scenario2 = c(.08, .10, .12, .30, .50, .60),
  Scenario3 = c(.06, .08, .10, .15, .30, .45),
  Scenario4 = c(.05, .10, .30, .50, .60, .70)
)
print(tab82)
cat("\n三套骨架：\n")
skel <- rbind(
  Skeleton1 = c(.05, .14, .18, .22, .26, .30),
  Skeleton2 = c(.08, .12, .20, .30, .40, .50),
  Skeleton3 = c(.20, .30, .40, .50, .60, .70)
)
print(skel)
cat("\n")

cat("Runtime:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 3),
    "s\n")
