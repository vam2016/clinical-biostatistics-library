# 第 3 章 R 复算：可忽略性的分解、观测信息与贝叶斯后验
# 教学实现，不是原书代码。所有模拟均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 观测数据似然的分解：MAR vs NMAR ==\n")
cells <- expand.grid(y1 = c(1, 0), y2 = c(1, 0))
cells$p <- c(0.30, 0.15, 0.20, 0.35)   # (1,1),(0,1),(1,0),(0,0)
stopifnot(abs(sum(cells$p) - 1) < 1e-12)
p11 <- cells$p[1]; p01 <- cells$p[2]; p10 <- cells$p[3]; p00 <- cells$p[4]

n <- 4000
idx <- sample(1:4, n, replace = TRUE, prob = cells$p)
y1 <- cells$y1[idx]; y2 <- cells$y2[idx]

r_mar <- ifelse(y1 == 1, 0.9, 0.5)
a <- uniroot(function(a) sum(cells$p * plogis(a + 0.8 * cells$y1 + 1.2 * cells$y2)) - 0.7,
             c(-5, 5))$root
r_nmar <- plogis(a + 0.8 * y1 + 1.2 * y2)

# 观测数据对数似然：显式传入 r 在四格的值
loglik_obs <- function(r11, r01, r10, r00, R) {
  s <- 0
  for (i in 1:n) {
    if (R[i] == 1) {
      pcell <- if (y1[i] == 1 && y2[i] == 1) p11 else
               if (y1[i] == 0 && y2[i] == 1) p01 else
               if (y1[i] == 1 && y2[i] == 0) p10 else p00
      rcell <- if (y1[i] == 1 && y2[i] == 1) r11 else
               if (y1[i] == 0 && y2[i] == 1) r01 else
               if (y1[i] == 1 && y2[i] == 0) r10 else r00
      s <- s + log(pcell * rcell)
    } else {
      if (y1[i] == 1) s <- s + log(p11 * (1 - r11) + p10 * (1 - r10))
      else             s <- s + log(p01 * (1 - r01) + p00 * (1 - r00))
    }
  }
  s
}

loglik_theta <- function(R) {
  s <- 0
  for (i in 1:n) {
    if (R[i] == 1) {
      pcell <- if (y1[i] == 1 && y2[i] == 1) p11 else
               if (y1[i] == 0 && y2[i] == 1) p01 else
               if (y1[i] == 1 && y2[i] == 0) p10 else p00
      s <- s + log(pcell)
    } else {
      s <- s + log(if (y1[i] == 1) p11 + p10 else p01 + p00)
    }
  }
  s
}

cat("-- MAR：R 只依赖 Y1 --\n")
set.seed(11); R <- rbinom(n, 1, r_mar)
L_obs <- loglik_obs(0.9, 0.5, 0.9, 0.5, R)
L_theta <- loglik_theta(R)
L_psi <- sum(log(ifelse(R == 1, ifelse(y1 == 1, 0.9, 0.5), ifelse(y1 == 1, 0.1, 0.5))))
cat(sprintf("log L(θ,ψ)=%.4f；log L(θ)+log L(ψ)=%.4f；差=%.6f\n",
            L_obs, L_theta + L_psi, L_obs - L_theta - L_psi))

cat("-- NMAR：R 还依赖 Y2 --\n")
set.seed(12); R <- rbinom(n, 1, r_nmar)
r11 <- plogis(a + 0.8 + 1.2); r01 <- plogis(a + 1.2)
r10 <- plogis(a + 0.8);       r00 <- plogis(a)
L_obs <- loglik_obs(r11, r01, r10, r00, R)
L_theta <- loglik_theta(R)
r1_marg <- (p11 * r11 + p10 * r10) / (p11 + p10)
r0_marg <- (p01 * r01 + p00 * r00) / (p01 + p00)
L_psi <- sum(log(ifelse(R == 1, ifelse(y1 == 1, r1_marg, r0_marg),
                       ifelse(y1 == 1, 1 - r1_marg, 1 - r0_marg))))
cat(sprintf("log L(θ,ψ)=%.4f；log L(θ)+log L(ψ_marg)=%.4f；差=%.4f（与「R 只依赖 Y1」模型的似然差）\n",
            L_obs, L_theta + L_psi, L_obs - L_theta - L_psi))

cat("-- MAR 让加权修正生效，NMAR 让修正失效 --\n")
cat("   目标量 E[Y2] = 0.45；完整病例均值与按 Y1 的 IPW 均值（解析期望）\n")
for (delta in c(0, 0.6, 1.2, 1.8)) {
  a2 <- uniroot(function(a) sum(cells$p * plogis(a + 0.8 * cells$y1 + delta * cells$y2)) - 0.7,
                c(-8, 8))$root
  rr <- plogis(a2 + 0.8 * cells$y1 + delta * cells$y2)
  r11 <- rr[1]; r01 <- rr[2]; r10 <- rr[3]; r00 <- rr[4]
  r1m <- (p11 * r11 + p10 * r10) / (p11 + p10)
  r0m <- (p01 * r01 + p00 * r00) / (p01 + p00)
  cc  <- (p11 * r11 + p01 * r01) / 0.7
  ipw <- p11 * r11 / r1m + p01 * r01 / r0m
  cat(sprintf("δ=%.1f：r11=%.3f, r10=%.3f；完整病例=%.4f（偏差%+.4f）；IPW=%.4f（偏差%+.4f）\n",
              delta, r11, r10, cc, cc - 0.45, ipw, ipw - 0.45))
}

cat("\n== 2. 观测信息 vs 期望信息（正态均值，σ 已知）==\n")
n2 <- 100; sigma <- 1
for (m in c(0, 20, 50, 80)) {
  nobs <- n2 * (1 - m / 100)
  se_obs <- sigma / sqrt(nobs)
  se_exp <- sigma / sqrt(n2)
  cat(sprintf("缺失 %2d%%：观测信息=%.1f，期望信息=%.1f；SE(观测)=%.3f，SE(期望)=%.3f，比值=%.3f\n",
              m, nobs / sigma^2, n2 / sigma^2, se_obs, se_exp, se_exp / se_obs))
}

cat("\n== 3. 贝叶斯可忽略分析：先验的影响 ==\n")
ybar <- 0.40; nobs <- 60; sigma <- 1; mu0 <- 0
for (tau in c(Inf, 1, 0.5, 0.2)) {
  prec <- if (is.infinite(tau)) 0 else 1 / tau^2
  post_prec <- prec + nobs / sigma^2
  post_mean <- (prec * mu0 + nobs * ybar / sigma^2) / post_prec
  post_sd <- 1 / sqrt(post_prec)
  cat(sprintf("先验 sd=%4s：后验均值=%.3f，后验 sd=%.3f，95%% CI=(%.3f, %.3f)\n",
              if (is.infinite(tau)) "Inf" else format(tau),
              post_mean, post_sd, post_mean - 1.96 * post_sd, post_mean + 1.96 * post_sd))
}
