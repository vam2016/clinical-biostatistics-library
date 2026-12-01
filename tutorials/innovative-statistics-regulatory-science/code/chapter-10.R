# 第 10 章 教学实现：敏感度指数（sensitivity index）与外推
# 不是原书代码，也不是 SAS 输出；原书未附程序。
# 运行：Rscript ch10.R

cat("R version:", R.version.string, "\n\n")

# ---------- 1. 定义与表 10.1 ----------
Delta <- function(eps, mu0, C) (1 + eps / mu0) / C

cat("== 1. 表 10.1 复算：Delta = (1 + eps/mu0) / C ==\n")
cat(sprintf("%8s %10s %10s\n", "eps/mu0", "C=1.2", "C=0.8"))
for (e in c(-.20, -.10, -.05, 0, .05, .10, .20)) {
  cat(sprintf("%8.0f%% %10.3f %10.3f\n", 100*e, Delta(e, 1, 1.2), Delta(e, 1, 0.8)))
}
cat("\n掩蔽效应：\n")
cat(sprintf("  eps/mu0=+20%%, C=1.2 -> Delta=%.3f（均值+20%% 被 SD+20%% 抵消）\n",
            Delta(.2, 1, 1.2)))
cat(sprintf("  eps/mu0=-20%%, C=0.8 -> Delta=%.3f（均值-20%% 被 SD-20%% 抵消）\n",
            Delta(-.2, 1, .8)))
cat(sprintf("  Delta=1.20, C=0.8 -> eps/mu0=%.3f（即使均值低 4%%，C=0.8 仍把 Delta 拉回 1.2）\n", 1.20*.8 - 1))

# ---------- 2. 定理 10.1 数值验证 ----------
cat("\n== 2. 定理 10.1：mu ~ N(mu_mu, sigma_mu^2)，x|mu ~ N(mu, sigma^2) ==\n")
set.seed(20261117)
B <- 400000
mu_mu <- .32; s_mu <- .04; s <- .143
x1 <- rnorm(B, rnorm(B, mu_mu, s_mu), s)
cat(sprintf("均值：模拟 %.4f，理论 %.4f\n", mean(x1), mu_mu))
cat(sprintf("方差：模拟 %.5f，理论 %.5f\n", var(x1), s^2 + s_mu^2))
cat(sprintf("偏度 %.4f（理论 0）；峰度 %.4f（理论 3）\n",
            mean((x1-mean(x1))^3)/sd(x1)^3,
            mean((x1-mean(x1))^4)/sd(x1)^4))

# ---------- 3. 定理 10.2 数值验证 ----------
cat("\n== 3. 定理 10.2：sigma^2 ~ IG(alpha,beta)，x|sigma^2 ~ N(mu,sigma^2) ==\n")
alpha <- 8; beta <- 1; mu <- .32
s2 <- beta / rgamma(B, alpha)
x2 <- rnorm(B, mu, sqrt(s2))
cat(sprintf("均值：模拟 %.4f，理论 %.4f\n", mean(x2), mu))
cat(sprintf("方差：模拟 %.4f，理论 beta/(alpha-1)=%.4f\n", var(x2), beta/(alpha-1)))
cat(sprintf("等价于自由度 2*alpha=%d、位置 %.2f、尺度 sqrt(beta/alpha)=%.4f 的 t 分布\n",
            2*alpha, mu, sqrt(beta/alpha)))

# ---------- 4. 定理 10.3 数值验证 ----------
cat("\n== 4. 定理 10.3：sigma^2 ~ IG(alpha,beta)，mu|sigma^2 ~ N(mu_mu,sigma^2/nu) ==\n")
nu <- 5; a3 <- 8; b3 <- 1
s2b <- b3 / rgamma(B, a3)
x3 <- rnorm(B, rnorm(B, .32, sqrt(s2b/nu)), sqrt(s2b))
cat(sprintf("均值：模拟 %.4f，理论 %.4f\n", mean(x3), .32))
cat(sprintf("方差：模拟 %.4f\n", var(x3)))
cat(sprintf("书 p.250 公式 beta*(nu+1)/(alpha*nu) = %.4f\n", b3*(nu+1)/(a3*nu)))
cat(sprintf("按 t 分布推导的正确值 beta*(nu+1)/(nu*(alpha-1)) = %.4f\n",
            b3*(nu+1)/(nu*(a3-1))))
cat(sprintf("模拟支持正确值；书公式少除了 (alpha-1)，见问题条。\n"))

# ---------- 5. 例子复算 ----------
cat("\n== 5. 书 10.5 三个例子的 Delta 复算（用书中报告的估计值）==\n")
case <- data.frame(
  case = 1:3,
  mu_new = c(.3107, .3136, .3173),
  sd_new = c(.1370, .1546, .3024),
  mu0 = c(.3471, .3280, .3533),
  sd0 = c(.1652, .1546, .1591),
  book = c(1.0791, 1.0566, .4726)
)
for (i in 1:3) {
  D <- (case$mu_new[i]/case$mu0[i]) / (case$sd_new[i]/case$sd0[i])
  cat(sprintf("Case %d: 直接比 (mu_new/mu0)/(sd_new/sd0)=%.4f；书 %.4f\n",
              i, D, case$book[i]))
}
cat(sprintf("Case 2 反推：若 mu0=%.4f，则 mu_new 需为 %.4f 才得 1.0566；\n",
            case$mu0[2], 1.0566*case$mu0[2]))
cat(sprintf("或若 mu_new=%.4f，则 mu0 需为 %.4f。二者均与书中报告值不符。\n",
            case$mu_new[2], case$mu_new[2]/1.0566))

# ---------- 6. 教学近似：log(Delta) 的区间 ----------
cat("\n== 6. 点估计不够：log(Delta) 的粗略 90% 区间（教学近似）==\n")
cat("假设：两组独立、n0=N1=40；用 delta 方法；情形 1 对分段聚类做设计效应修正。\n")
cat("这不是书中信息矩阵的精确方差；真实 CI 以原书模型/软件为准。\n")
se_logD <- function(mu_new, sd_new, mu0, sd0, n0=40, n1=40,
                    de_new=1, de0=1) {
  v <- sd0^2/(n0*mu0^2)*de0 + sd_new^2/(n1*mu_new^2)*de_new +
       1/(2*(n0-1)) + 1/(2*(n1-1))
  sqrt(v)
}
# 情形 1：m=5, n=8, sigma_mu=.04, sigma^2=sd_new^2-sigma_mu^2
rho1 <- .04^2/case$sd_new[1]^2
de1 <- 1 + (8-1)*rho1
# 情形 3：nu=5 -> rho=1/(nu+1)
de3 <- 1 + (8-1)*(1/6)
se <- c(se_logD(case$mu_new[1], case$sd_new[1], case$mu0[1], case$sd0[1], de_new=de1),
        se_logD(case$mu_new[2], case$sd_new[2], case$mu0[2], case$sd0[2]),
        se_logD(case$mu_new[3], case$sd_new[3], case$mu0[3], case$sd0[3], de_new=de3))
z90 <- qnorm(.95)
for (i in 1:3) {
  ld <- log((case$mu_new[i]/case$mu0[i])/(case$sd_new[i]/case$sd0[i]))
  lo <- exp(ld - z90*se[i]); hi <- exp(ld + z90*se[i])
  cat(sprintf("Case %d: Delta=%.3f，SE(log Delta)=%.3f，90%% CI=(%.3f, %.3f) -> %s\n",
              i, exp(ld), se[i], lo, hi,
              if (lo >= .8 && hi <= 1.2) "完全落在 80%-120% 内" else "未完全落在界内"))
}
cat("\n若要 Case 1 的 90% CI 上端不超过 1.2，所需样本量约为：\n")
# 以现有 SE 与所需 SE 比较，按方差 ~ 1/n 粗估
need_se <- (log(1.2) - log(case$book[1]))/z90
cat(sprintf("  所需 SE <= %.3f；现有 %.3f；n 需约放大 %.1f 倍 -> 每组约 %.0f 人\n",
            need_se, se[1], (se[1]/need_se)^2, 40*(se[1]/need_se)^2))

# ---------- 7. EM 演示：混合正态（教学构造） ----------
cat("\n== 7. EM 演示（教学构造，不是书中数据）==\n")
set.seed(11)
m <- 5; n <- 8
mu_true <- c(.40, .35, .31, .31, .35)
seg <- rep(1:m, each=n)
xnew <- rnorm(m*n, rep(mu_true, each=n), .14)
x0 <- rnorm(40, .34, .15)
xall <- c(x0, xnew); sid <- c(rep(0,40), seg)
em_mix <- function(x, sid, iters=300) {
  K <- max(sid)
  mu_mu <- mean(x); sig2_mu <- var(x)/2; sig2 <- var(x)/2
  for (t in 1:iters) {
    xbar <- tapply(x, sid, mean); nseg <- tapply(x, sid, length)
    pv <- 1/(nseg/sig2 + 1/sig2_mu)
    pm <- pv*(nseg*xbar/sig2 + mu_mu/sig2_mu)
    mu_mu_new <- mean(pm)
    sig2_mu_new <- mean((pm-mu_mu_new)^2 + pv)
    ss <- sum((x - pm[as.character(sid)])^2) + sum(nseg*pv)
    sig2_new <- ss/length(x)
    if (max(abs(c(sig2_new-sig2, mu_mu_new-mu_mu, sig2_mu_new-sig2_mu))) < 1e-10) break
    mu_mu <- mu_mu_new; sig2_mu <- sig2_mu_new; sig2 <- sig2_new
  }
  list(mu_mu=mu_mu, sig2_mu=sig2_mu, sig2=sig2, iters=t, pm=pm)
}
em <- em_mix(xall, sid)
cat(sprintf("EM 迭代 %d 次：mu_mu=%.4f，sigma_mu^2=%.5f，sigma^2=%.5f\n",
            em$iters, em$mu_mu, em$sig2_mu, em$sig2))
cat(sprintf("段均值（原值/后验）：%s\n",
            paste(sprintf("%.3f/%.3f", mu_true, em$pm[1:5]), collapse=", ")))
cat("EM 的价值：段均值被向总体均值收缩；收缩量由段内样本量与 sigma_mu^2/sigma^2 决定。\n")

# ---------- 8. 图数据：等高线位置 ----------
cat("\n== 8. 图 10.1 的等高线（Delta=0.8,1.0,1.2）==\n")
for (D in c(.8, 1, 1.2)) {
  cat(sprintf("Delta=%.1f: eps/mu0 = %.1f*C - 1；例如 C=0.8 -> %.0f%%，C=1.2 -> %.0f%%\n",
              D, D, 100*(D*.8-1), 100*(D*1.2-1)))
}

# ---------- 9. 图 10.3 的曲线（90% CI 准则 vs z 规则） ----------
cat("\n== 9. 图 10.3：区间准则 vs 与 1 无显著差异 ==\n")
se_logD_n <- function(D, n) {
  mu0 <- .34; sd0 <- .15
  sqrt(sd0^2/(n*mu0^2) + sd0^2/(n*(mu0*D)^2) + 1/(n-1))
}
pow_ci <- function(D, n) {
  se <- se_logD_n(D, n)
  # 90% CI 完全落在 (0.8,1.2)：上端 < 1.2 且下端 > 0.8
  pnorm((log(1.2)-log(D))/se - 1.645) - pnorm((log(.8)-log(D))/se + 1.645)
}
pow_z <- function(D, n) {
  se <- se_logD_n(D, n)
  z <- log(D)/se
  pnorm(1.96-z) - pnorm(-1.96-z)
}
Ds <- seq(.60, 1.40, by=.02)
for (n in c(150, 500, 1000)) {
  cat(sprintf("n=%d: P(CI in 0.8-1.2) at D=1: %.3f; P(|z|<1.96) at D=1: %.3f\n",
              n, pow_ci(1,n), pow_z(1,n)))
  cat(sprintf("        at D=0.9: %.3f / %.3f; at D=1.1: %.3f / %.3f\n",
              pow_ci(.9,n), pow_z(.9,n), pow_ci(1.1,n), pow_z(1.1,n)))
}
cat("\nn=500 的完整曲线（供图 10.3 对照；图内 JS 逐点重算）：\n")
cat("D: ", paste(sprintf("%.2f", Ds), collapse=", "), "\n")
cat("CI:", paste(sprintf("%.3f", sapply(Ds, pow_ci, n=500)), collapse=", "), "\n")
cat("Z: ", paste(sprintf("%.3f", sapply(Ds, pow_z, n=500)), collapse=", "), "\n")
cat("\nn=150 的曲线（用于说明「小 n 时区间准则急剧下降」）：\n")
cat("CI:", paste(sprintf("%.3f", sapply(Ds, pow_ci, n=150)), collapse=", "), "\n")
cat("Z: ", paste(sprintf("%.3f", sapply(Ds, pow_z, n=150)), collapse=", "), "\n")
