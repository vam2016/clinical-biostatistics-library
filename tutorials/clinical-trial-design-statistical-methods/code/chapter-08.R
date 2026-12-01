# 第 8 章 延迟型毒性结果的剂量探寻方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 8.1（TITE 权重 vs fCRM 分数事件）、图 8.2（四种处理的 CRM 后验）、
#           图 8.3（lambda*T 与入组时长）；练习 8.2 / 8.4 / 8.6 / 8.7 / 8.12。
# 方法对应：fCRM 用 q_i（条件事件概率，8.2）；TITE-CRM 用 w_i=u_i/tau（8.3）。

cat("R:", R.version.string, "\n")
set.seed(20261208)
T <- 8; phi <- 0.3

## ---- 1. q(u) 与 TITE 权重（图 8.1、练习 8.2 / 8.6） ----
# F(t)=(u/T)^a 条件于「会发生 DLT」；q(u)=pi(1-F)/(1-pi F)
q_final <- function(pi, u, a = 1) {
  F <- (u / T)^a
  pi * (1 - F) / (1 - pi * F)
}
cat("\n[1] 删失者的 q(u) 与 TITE 权重 w=u/T（pi=0.3）\n")
cat("  u/T    w_TITE   q(a=1)   q(a=4)\n")
for (uu in c(0, 0.25, 0.5, 0.75, 1)) {
  cat(sprintf("  %.2f   %.3f    %.4f   %.4f\n",
              uu, uu, q_final(0.3, uu * T, 1), q_final(0.3, uu * T, 4)))
}
cat("  方向：w 随 u 上升 0->1；q 随 u 下降 pi->0。两者都落在 [0,1]，含义相反。\n")

## ---- 2. 四种处理的 CRM 一步后验（图 8.2、练习 8.4） ----
a <- c(0.05, 0.12, 0.25, 0.40, 0.60)
eL <- exp(-0.5); eH <- exp(0.5)
pL <- a^eL; pH <- a^eH
j <- 3
# d3 固定：A=DLT, B=完访无 DLT；C 随访 u/T=0.5 无 DLT
ll_one <- function(ev, noev) {
  c(L = log(pL[j]) + log(1 - pL[j]) + ev * log(pL[j]) + noev * log(1 - pL[j]),
    H = log(pH[j]) + log(1 - pH[j]) + ev * log(pH[j]) + noev * log(1 - pH[j]))
}
qC <- q_final(0.3, 0.5 * T, 1)
methods <- list(
  pause = ll_one(0, 0),
  fCRM  = ll_one(qC, 1 - qC),
  TITE  = ll_one(0, 0.5),
  naive = ll_one(0, 1)
)
cat("\n[2] 三人例：A 有 DLT、B 完访无 DLT、C 随访一半无 DLT（q_C=",
    round(qC, 4), "）\n", sep = "")
cat("  处理      ell_L     ell_H     w_L      p3\n")
for (nm in names(methods)) {
  ll <- methods[[nm]]
  wL <- 1 / (1 + exp(ll["H"] - ll["L"]))
  p3 <- wL * pL[j] + (1 - wL) * pH[j]
  cat(sprintf("  %-6s  %8.4f  %8.4f  %.4f   %.4f\n", nm, ll["L"], ll["H"], wL, p3))
}
cat("  从保守到激进：暂停 -> fCRM -> TITE -> 当作无 DLT；p3 依次降低。\n")

## ---- 3. KM 估计 q_hat 的小例子（8.2.1 公式 8.2） ----
# 教学数据：12 人，事件时间 S，行政删失时间 u
# 教学数据：12 人，4 例 DLT（时间 2,4,6,7.5），其余随访到 T=8 无 DLT
time <- c(2.0, 4.0, 6.0, 7.5, rep(8.0, 8))
delta <- c(1, 1, 1, 1, rep(0, 8))
km_s <- function(time, delta, t) {
  ev <- sort(unique(time[delta == 1]))
  if (length(ev) == 0) return(1)
  S <- 1
  for (e in ev) {
    if (e > t) break
    d <- sum(time == e & delta == 1)
    n <- sum(time >= e)
    S <- S * (1 - d / n)
  }
  S
}
cat("\n[3] KM 重加权小例子（12 人，8 例删失）\n")
cat("  S_hat(u=0.5T) =", round(km_s(time, delta, 0.5 * T), 4),
    " S_hat(T) =", round(km_s(time, delta, T), 4), "\n")
for (uu in c(0.25, 0.5, 0.75)) {
  Su <- km_s(time, delta, uu * T); St <- km_s(time, delta, T)
  qh <- ifelse(Su > 0, (Su - St) / Su, 0)
  cat("  u/T=", uu, ": q_hat =", round(qh, 4), "\n", sep = "")
}
cat("  （若当前没有任何事件，S_hat(t)=1，q_hat=0——这正是 fCRM 需要启动阶段的原因。）\n")

## ---- 4. lambda*T 与暂停/连续入组时长（图 8.3、练习 8.7） ----
timing <- function(lam, T, n, batch = 3) {
  batches <- ceiling(n / batch)
  c(t_pause = batches * T,
    t_cont = batches * (batch / lam) + T,
    pending = max(0, lam * T - batch))
}
cat("\n[4] 入组速率与悬置人数（n=24, batch=3）\n")
for (cfg in list(c(1, 8), c(2, 8), c(4, 16))) {
  r <- timing(cfg[1], cfg[2], 24)
  cat("  lambda=", cfg[1], ", T=", cfg[2], ": 暂停=",
      round(r["t_pause"], 1), " 周, 连续=", round(r["t_cont"], 1),
      " 周, 快", round(r["t_pause"] / r["t_cont"], 2),
      " 倍, 悬置=", round(r["pending"], 1), " 人\n", sep = "")
}

## ---- 5. m 个悬置者的后验（图 8.2 的数值版） ----
crm_post <- function(m, mode) {
  if (mode == "pause") { ev <- 0; noev <- 1 }
  if (mode == "fCRM")  { ev <- m * qC; noev <- 1 + m * (1 - qC) }
  if (mode == "TITE")  { ev <- 0; noev <- 1 + m * 0.5 }
  if (mode == "naive") { ev <- 0; noev <- 1 + m }
  llL <- log(pL[j]) + ev * log(pL[j]) + noev * log(1 - pL[j])
  llH <- log(pH[j]) + ev * log(pH[j]) + noev * log(1 - pH[j])
  wL <- 1 / (1 + exp(llH - llL))
  post <- wL * pL + (1 - wL) * pH
  c(p3 = post[j], best = which.min(abs(post - phi)))
}
cat("\n[5] m 个悬置者（u/T=0.5）的 d3 后验与选中剂量\n")
cat("  m   暂停       fCRM      TITE      当作无DLT\n")
for (m in c(0, 3, 6, 12)) {
  vals <- sapply(c("pause", "fCRM", "TITE", "naive"), function(md) crm_post(m, md))
  cat(sprintf("  %2d  %.4f(d%d)  %.4f(d%d)  %.4f(d%d)  %.4f(d%d)\n", m,
              vals["p3", "pause"], vals["best", "pause"],
              vals["p3", "fCRM"], vals["best", "fCRM"],
              vals["p3", "TITE"], vals["best", "TITE"],
              vals["p3", "naive"], vals["best", "naive"]))
}

cat("\n完成。\n")
