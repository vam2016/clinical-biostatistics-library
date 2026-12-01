# 第 4 章 生存分析 —— 复现脚本
# 只用 R 基础包；手写 KM / Log-rank / 指数 MLE / Cox 偏似然 / Nelson-Aalen / RMST，
# 不用 survival 包。固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 4.1（KM）、图 4.2（指数/Weibull）、图 4.3（Log-rank）、
#           图 4.4（Cox 偏似然）、练习 4.2 / 4.3 / 4.7 / 4.8 / 4.11 / 4.14 / 4.15、
#           案例 4.2、例 4.3。

cat("R:", R.version.string, "\n")
set.seed(20261204)

## ---- 1. 6 人带删失样本 KM（图 4.1、练习 4.7） ----
t <- c(2, 3, 4, 5, 6, 8)
ev <- c(1, 0, 1, 0, 1, 1)   # 1=事件, 0=右删失
km <- function(time, event) {
  ut <- sort(unique(time[event == 1]))
  S <- 1; V <- 0
  out <- data.frame(t = ut, n = NA, d = NA, S = NA, greenwood = NA)
  for (j in seq_along(ut)) {
    tj <- ut[j]
    at_risk <- sum(time >= tj)
    d <- sum(time == tj & event == 1)
    S <- S * (1 - d / at_risk)
    V <- V + d / (at_risk * (at_risk - d))
    out$n[j] <- at_risk; out$d[j] <- d
    out$S[j] <- S; out$greenwood[j] <- V
  }
  out$se <- out$S * sqrt(out$greenwood)
  out
}
k <- km(t, ev)
cat("\n[1] KM 阶梯（时间 / 风险集 n / 事件 d / S(t) / Greenwood 累计 / se）\n")
print(round(k, 4), row.names = FALSE)
cat("KM 终值 S(8) =", round(tail(k$S, 1), 4), "\n")
# 中位生存：首个 S <= 0.5 的时刻
med_km <- min(k$t[k$S <= 0.5])
cat("KM 中位生存 =", med_km, "月\n")
# RMST(8)：KM 阶梯面积
tt <- c(0, k$t, 8); SS <- c(1, k$S, tail(k$S, 1))
rmst_km <- sum(SS[-length(SS)] * diff(tt))
cat("KM RMST(8) =", round(rmst_km, 4), "月\n")

## ---- 2. 指数模型 MLE、se、中位生存、Wald/精确 CI（图 4.2、练习 4.3） ----
D <- sum(ev); Tplus <- sum(t)
lam <- D / Tplus; se_lam <- lam / sqrt(D); med_exp <- log(2) / lam
cat("\n[2] 指数生存模型\n")
cat("D =", D, " T+ =", Tplus, " lambda_hat =", round(lam, 4),
    " se =", round(se_lam, 4), " 中位生存 =", round(med_exp, 4), "\n")
cat("Wald 95% CI = [", round(lam - 1.96 * se_lam, 4), ",",
    round(lam + 1.96 * se_lam, 4), "]\n")
# 泊松精确区间（Garwood）：D ~ Poisson(lambda*T+)
ci_exact <- c(0.5 * qchisq(0.025, 2 * D) / Tplus,
              0.5 * qchisq(0.975, 2 * D + 2) / Tplus)
cat("精确 95% CI = [", round(ci_exact[1], 4), ",", round(ci_exact[2], 4), "]\n")
cat("指数 RMST(8) =", round((1 - exp(-lam * 8)) / lam, 4), "月\n")
# Weibull 对照：gamma=1.5, lambda=0.3 的中位生存（练习 4.2）
gam <- 1.5; lam2 <- 0.3
med_w <- (log(2) / lam2)^(1 / gam)
cat("Weibull(gamma=1.5, lambda=0.3) 中位生存 =", round(med_w, 4),
    " S(2) =", round(exp(-lam2 * 2^gam), 4), "\n")

## ---- 3. Log-rank 单时刻 2x2 表（图 4.3、练习 4.8） ----
n1 <- 10; n0 <- 10; d1 <- 0; d0 <- 2
nj <- n1 + n0; dd <- d1 + d0
E <- n1 * dd / nj
V <- n1 * n0 * dd * (nj - dd) / (nj^2 * (nj - 1))
OE <- d1 - E; Z <- OE / sqrt(V)
cat("\n[3] Log-rank 单事件时刻 (n1=10,n0=10,d1=0,d0=2)\n")
cat("E(d1) =", round(E, 4), " V =", round(V, 4),
    " O-E =", round(OE, 4), " Z =", round(Z, 4), "\n")

## ---- 4. Cox 单风险集网格演示（图 4.4 的旧版说明） ----
# 单事件风险集内偏似然对 beta 单调：本段只用于展示“网格上界”，
# 真正的可辨识例子见第 6 节。
b_grid <- seq(-4, 4, by = 0.05)
pl <- function(b, n1x = 2, n0x = 2, xe = 1) {
  num <- if (xe == 1) exp(b) else 1
  log(num / (n0x * 1 + n1x * exp(b)))
}
ll <- sapply(b_grid, pl)
bhat <- b_grid[which.max(ll)]
cat("\n[4] Cox 单风险集偏似然（网格演示；单事件时 MLE 在边界）\n")
cat("beta_hat ~", round(bhat, 3), " HR ~", round(exp(bhat), 3),
    " 相对似然峰 =", round(max(ll), 4), "\n")
ll_sep <- sapply(b_grid, function(b) pl(b, n1x = 1, n0x = 3, xe = 1))
cat("分离情形：beta=-4 时 ll=", round(ll_sep[1], 3),
    " beta=4 时 ll=", round(tail(ll_sep, 1), 3), "（单调增，MLE 在 +Inf）\n")

## ---- 5. 信息量：se(lnHR) 与事件数（练习 4.10） ----
cat("\n[5] 事件数决定精度：se(lnHR) ~ 2/sqrt(D)\n")
for (DD in c(50, 100, 200, 400)) cat("  D=", DD, " se ~", round(2 / sqrt(DD), 4), "\n", sep = "")

## ---- 6. Cox 4 人 4 事件可辨识例子（图 4.4、例 4.3） ----
tt4 <- 1:4; x4 <- c(1, 0, 1, 0)
pll4 <- function(b) {
  s <- 0
  for (i in 1:4) {
    R <- which(tt4 >= tt4[i])
    s <- s + x4[i] * b - log(sum(exp(x4[R] * b)))
  }
  s
}
score4 <- function(b) {
  s <- 0
  for (i in 1:4) {
    R <- which(tt4 >= tt4[i])
    s <- s + x4[i] - sum(x4[R] * exp(x4[R] * b)) / sum(exp(x4[R] * b))
  }
  s
}
b4 <- uniroot(score4, c(-3, 3))$root
h <- 1e-5
info4 <- -(pll4(b4 + h) - 2 * pll4(b4) + pll4(b4 - h)) / h^2
se4 <- sqrt(1 / info4)
cat("\n[6] Cox 4 人 4 事件：x=(1,0,1,0)，事件时刻 1,2,3,4\n")
cat("beta_hat =", round(b4, 4), " HR =", round(exp(b4), 4),
    " se =", round(se4, 4), "\n")
cat("95% CI (HR) = [", round(exp(b4 - 1.96 * se4), 4), ",",
    round(exp(b4 + 1.96 * se4), 4), "]\n")

## ---- 7. 案例 4.2：两组 PFS 的 Log-rank 与 Cox ----
ta <- c(3, 5, 7, 9, 11, 14); ea <- c(1, 1, 0, 1, 1, 1)
tb <- c(2, 4, 6, 8, 10, 12); eb <- c(1, 1, 1, 0, 1, 0)
time2 <- c(ta, tb); ev2 <- c(ea, eb); grp2 <- c(rep(1, 6), rep(0, 6))
uts <- sort(unique(time2[ev2 == 1]))
O1 <- E1 <- V2 <- 0
cat("\n[7] 案例 4.2：两组 PFS 的 Log-rank 表\n")
cat("  t n1 n0 d1 d0      E      V    O-E\n")
for (tj in uts) {
  n1j <- sum(ta >= tj); n0j <- sum(tb >= tj)
  d1j <- sum(ta == tj & ea == 1); d0j <- sum(tb == tj & eb == 1)
  nj <- n1j + n0j; dj <- d1j + d0j
  ej <- n1j * dj / nj
  vj <- if (nj > 1) n1j * n0j * dj * (nj - dj) / (nj^2 * (nj - 1)) else 0
  O1 <- O1 + d1j; E1 <- E1 + ej; V2 <- V2 + vj
  cat(sprintf("%3d %2d %2d %2d %2d %6.3f %6.3f %6.3f\n",
              tj, n1j, n0j, d1j, d0j, ej, vj, d1j - ej))
}
Z2 <- (O1 - E1) / sqrt(V2)
cat("O1-E1 =", round(O1 - E1, 4), " V =", round(V2, 4),
    " Z =", round(Z2, 4), " p =", round(2 * (1 - pnorm(abs(Z2))), 4), "\n")
pll2 <- function(b) {
  s <- 0
  for (i in which(ev2 == 1)) {
    R <- which(time2 >= time2[i])
    s <- s + grp2[i] * b - log(sum(exp(grp2[R] * b)))
  }
  s
}
score2 <- function(b) {
  s <- 0
  for (i in which(ev2 == 1)) {
    R <- which(time2 >= time2[i])
    s <- s + grp2[i] - sum(grp2[R] * exp(grp2[R] * b)) / sum(exp(grp2[R] * b))
  }
  s
}
b2 <- uniroot(score2, c(-3, 3))$root
h <- 1e-5
info2 <- -(pll2(b2 + h) - 2 * pll2(b2) + pll2(b2 - h)) / h^2
se2 <- sqrt(1 / info2)
cat("Cox: beta =", round(b2, 4), " HR =", round(exp(b2), 4),
    " se =", round(se2, 4), " 95% CI = [",
    round(exp(b2 - 1.96 * se2), 4), ",", round(exp(b2 + 1.96 * se2), 4), "]\n")

## ---- 8. Nelson-Aalen 与 KM 对照（4.1.7） ----
cat("\n[8] Nelson-Aalen 与 KM 对照\n")
H <- 0
cat("  t  d/n    H_hat  exp(-H)   KM\n")
for (j in seq_along(k$t)) {
  tj <- k$t[j]; nj <- k$n[j]; dj <- k$d[j]
  H <- H + dj / nj
  cat(sprintf("%3d %5.3f %8.4f %8.4f %6.4f\n",
              tj, dj / nj, H, exp(-H), k$S[j]))
}

## ---- 9. Schoenfeld 事件数（练习 4.14） ----
cat("\n[9] Schoenfeld 事件数：双侧 alpha=0.05\n")
for (hr in c(0.8, 0.75, 0.7)) {
  for (pw in c(0.8, 0.9)) {
    DD <- 4 * (qnorm(0.975) + qnorm(pw))^2 / (log(hr))^2
    cat("  HR=", hr, " power=", pw, " D=", ceiling(DD), "\n", sep = "")
  }
}

cat("\n完成。\n")
