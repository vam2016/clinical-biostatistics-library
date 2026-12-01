# chapter-07.R — 第 7 章 自适应随机化
# 复算最小化表 7.1、表 7.2、表 7.3（固定参考与移动参考两列）、最优分配比、
# 非应答者减少百分比与疗效-毒性权衡。
# 仅使用 base R。运行：Rscript code/chapter-07.R

t0 <- Sys.time()
cat("R version:", R.version.string, "\n")
cat("Start:", format(t0, "%Y-%m-%d %H:%M:%S"), "\n\n")
set.seed(20260701)

## ------------------------------------------------------------------
## 1. 简单随机化与置换区组
## ------------------------------------------------------------------
cat("== 7.2 简单随机化：n=100 的失衡概率 ==\n")
for (d in c(5, 10, 20)) {
  p <- 2 * pbinom(50 - d, 100, 0.5)
  cat(sprintf("P(|n1-n2| >= %2d) = %.4f\n", d, p))
}

cat("\n== 7.3 区组置换 ==\n")
seqs <- c("AABB", "ABAB", "ABBA", "BBAA", "BABA", "BAAB")
cat("2 臂、区组 4 的 6 个序列：", paste(seqs, collapse = ", "), "\n")
cat("已知前 3 位时，最后一位可预测的概率 = 1（若区组长度已知）\n")

## ------------------------------------------------------------------
## 2. 表 7.1：最小化法的 40 人表
## ------------------------------------------------------------------
cat("\n== 表 7.1：最小化 ==\n")
# 行：因素水平；A、B 人数
tab <- data.frame(
  factor = c("Sex", "Sex", "Race", "Race", "Stage", "Stage", "Stage"),
  level  = c("Male", "Female", "Caucasian", "Hispanic", "I", "II", "III"),
  A = c(10, 9, 11, 8, 7, 9, 3),
  B = c(8, 13, 12, 9, 6, 12, 3)
)
tab$g <- abs(tab$A - tab$B)
print(tab, row.names = FALSE)
cat("Total G =", sum(tab$g), "\n")

# 只对这位新患者所在的三个因素水平计算 g_i（不是对表内所有水平求和）
add <- function(arm) {
  rows <- c(1, 4, 6)  # Male, Hispanic, Stage II
  a <- tab$A[rows]; b <- tab$B[rows]
  if (arm == "A") a <- a + 1 else b <- b + 1
  sum(abs(a - b))
}
cat("Assign to A: G =", add("A"), "; assign to B: G =", add("B"), "\n")
cat("Therefore P(A)=0.75, P(B)=0.25\n\n")

## ------------------------------------------------------------------
## 3. 有偏硬币与选赢家
## ------------------------------------------------------------------
cat("== 7.6 BCD：p=2/3，1000 次模拟的最大失衡 ==\n")
bcd <- function(n, p, seed) {
  set.seed(seed)
  na <- nb <- 0; mx <- 0
  for (i in 1:n) {
    pa <- if (na < nb) p else if (na > nb) 1 - p else 0.5
    if (runif(1) < pa) na <- na + 1 else nb <- nb + 1
    mx <- max(mx, abs(na - nb))
  }
  c(na = na, nb = nb, max_abs = mx)
}
res <- t(replicate(1000, bcd(100, 2/3, sample.int(1e6, 1))))
cat("mean |nA-nB| at end =", round(mean(abs(res[, "na"] - res[, "nb"])), 2),
    "; mean max |nA-nB| during trial =", round(mean(res[, "max_abs"]), 2), "\n")

# 对照：简单随机与可变区组（2/4/6/8）在 n=100 时的最大失衡
maxdev <- function(gen) {
  replicate(2000, { d <- cumsum(gen()); max(abs(d)) })
}
simple_gen <- function() ifelse(runif(100) < 0.5, 1, -1)
block_gen <- function() {
  out <- c()
  while (length(out) < 100) {
    s <- sample(c(2, 4, 6, 8), 1)
    out <- c(out, sample(rep(c(1, -1), each = s / 2)))
  }
  out[1:100]
}
set.seed(123)
ms <- maxdev(simple_gen); mb <- maxdev(block_gen)
cat(sprintf("simple: mean max = %.2f, P(max>=10) = %.3f\n", mean(ms), mean(ms >= 10)))
cat(sprintf("block : mean max = %.2f, P(max>=10) = %.3f\n", mean(mb), mean(mb >= 10)))
cat("\n")

cat("== 7.7 选赢家：表 7.2 序列与极限比例 ==\n")
# 表 7.2 的 10 位序列
assign <- c("A","A","A","B","B","B","B","A","A","B")
resp   <- c("S","S","F","S","S","S","F","S","F","F")
cat("Table 7.2:\n")
print(data.frame(patient = 1:10, arm = assign, response = resp), row.names = FALSE)
for (p in list(c(.4,.6), c(.3,.5))) {
  target <- (1 - p[2]) / ((1 - p[1]) + (1 - p[2]))
  cat(sprintf("pA=%.1f, pB=%.1f -> target A share = %.3f\n", p[1], p[2], target))
}
# 随机化 PW 模拟（alpha=1, beta=0，瓮初始各 1 球）
pw <- function(n, pA, pB, seed) {
  set.seed(seed); a <- b <- 1; na <- nb <- 0
  for (i in 1:n) {
    toB <- runif(1) < b / (a + b)
    if (toB) { nb <- nb + 1; succ <- runif(1) < pB; if (succ) b <- b + 1 else a <- a + 1 }
    else     { na <- na + 1; succ <- runif(1) < pA; if (succ) a <- a + 1 else b <- b + 1 }
  }
  c(na = na, nb = nb)
}
for (p in list(c(.4,.6), c(.3,.5))) {
  r <- pw(20000, p[1], p[2], 7)
  cat(sprintf("pA=%.1f, pB=%.1f -> simulated A share = %.3f\n",
              p[1], p[2], r["na"] / sum(r)))
}
cat("\n")

## ------------------------------------------------------------------
## 4. 弃输家：直接实现书中 urn 的警示
## ------------------------------------------------------------------
cat("== 7.8 弃输家：瓮模型 ==\n")
# 规则：抽到治疗球即给该治疗；成功则把球放回（球数不变），
# 失败则弃去该球（球数减 1）。抽到迁入球时放回，并各加 1 个 A、B 球后重抽。
dl <- function(n, pA, pB, seed) {
  set.seed(seed); a <- b <- 1; imm <- 1; na <- nb <- 0
  for (i in 1:n) {
    repeat {
      u <- runif(1) * (a + b + imm)
      if (u < a) { arm <- 0; break }
      if (u < a + b) { arm <- 1; break }
      a <- a + 1; b <- b + 1  # immigration: add one A and one B, redraw
    }
    if (arm == 0) {
      na <- na + 1
      # success: return the drawn ball (no change); failure: discard it
      if (runif(1) >= pA) a <- max(0, a - 1)
    } else {
      nb <- nb + 1
      if (runif(1) >= pB) b <- max(0, b - 1)
    }
  }
  c(na = na, nb = nb, a = a, b = b)
}
for (p in list(c(.5,.5), c(.4,.6), c(.3,.5))) {
  r <- dl(20000, p[1], p[2], 11)
  target <- (1 - p[2]) / ((1 - p[1]) + (1 - p[2]))
  cat(sprintf("pA=%.1f, pB=%.1f -> A share = %.3f (target %.3f); final balls A=%d B=%d\n",
              p[1], p[2], r["na"] / sum(r[1:2]), target, r["a"], r["b"]))
}
cat("注：弃输家的治疗球数稳定在 1/(1-p) 量级，比例目标与选赢家相同。\n\n")

## ------------------------------------------------------------------
## 5. 最优分配比
## ------------------------------------------------------------------
cat("== 7.9 最优分配比 ==\n")
cat("Binary p1=.4,p2=.3: Neyman =", round(sqrt(.4*.6/(.3*.7)), 3),
    "; optimal =", round(sqrt(.4/.3), 3), "\n")
cat("Continuous s1=1,s2=2,mu1=.1,mu2=.2: Neyman =", round(1/2, 3),
    "; optimal (smaller better) =", round((1/2)*sqrt(.2/.1), 3), "\n")
cat("Survival l1=.1,l2=.2,d1=d2=.8: Neyman =", round((.1/.2)*sqrt(.8/.8), 3),
    "; optimal =", round(sqrt(.1*.8/(.2*.8)), 3), "\n")
c0 <- 1
cat("Time-c optimal, c=1:",
    round((.1/.2)*sqrt(.8*(1-exp(-.2*c0))/(.8*(1-exp(-.1*c0)))), 3), "\n\n")

## ------------------------------------------------------------------
## 6. 双重自适应有偏硬币
## ------------------------------------------------------------------
cat("== 7.10 双重自适应 BCD ==\n")
g <- function(x, rho, gamma) {
  if (x <= 0 || x >= 1) return(1 - x)
  rho * (rho / x)^gamma /
    (rho * (rho / x)^gamma + (1 - rho) * ((1 - rho) / (1 - x))^gamma)
}
cat("rho=.6, x=.3, gamma=2: g =", round(g(.3, .6, 2), 3), "\n")
cat("rho=.6, x=.8, gamma=2: g =", round(g(.8, .6, 2), 3), "\n\n")

## ------------------------------------------------------------------
## 7. 贝叶斯自适应随机化：表 7.3 的移动参考列
## ------------------------------------------------------------------
cat("== 7.11 贝叶斯 AR：表 7.3 的八种情形 ==\n")
# 每次随机化时从 Beta 后验抽 draws 个样本；移动参考用同一组样本算 pbar。
# 固定参考按 7.11.2 的第二种写法：以第 1 组为参考，lambda_1 = 0.5，
# lambda_k = Pr(p_k > p_1 | D)，gamma = 1。
bayes_ar <- function(n, ptrue, mode = c("moving", "fixed1"),
                     gamma = 2, draws = 60, seed = 1) {
  mode <- match.arg(mode)
  set.seed(seed)
  K <- length(ptrue); y <- m <- rep(0, K)
  for (i in 1:n) {
    post <- lapply(1:K, function(k) c(1 + y[k], 1 + m[k] - y[k]))
    D <- sapply(post, function(ab) rbeta(draws, ab[1], ab[2]))
    if (mode == "fixed1") {
      lam <- c(0.5, sapply(2:K, function(k) mean(D[, k] > D[, 1])))
      w <- lam^gamma
      pi <- w / sum(w)
    } else {
      S <- 1:K; pi <- rep(0, K); spent <- 0
      while (length(S)) {
        pbar <- rowMeans(D[, S, drop = FALSE])
        lam <- sapply(S, function(k) mean(D[, k] > pbar))
        ell <- S[which.min(lam)]
        w <- lam^gamma
        share <- if (sum(w) > 0) w[which(S == ell)] / sum(w) else 1 / length(S)
        pi[ell] <- (1 - spent) * share
        spent <- spent + pi[ell]
        S <- setdiff(S, ell)
      }
    }
    arm <- sample.int(K, 1, prob = pi)
    m[arm] <- m[arm] + 1
    if (runif(1) < ptrue[arm]) y[arm] <- y[arm] + 1
  }
  m
}
scenarios <- list(c(.1,.2,.3), c(.2,.1,.3), c(.3,.1,.2), c(.1,.3,.6),
                  c(.3,.6,.1), c(.6,.3,.1), c(.01,.4,.6), c(.01,.01,.5))
cat("Sc  p1/p2/p3       fixed(arm1 ref, g=1)   moving(g=2)\n")
for (j in seq_along(scenarios)) {
  sc <- scenarios[[j]]
  resf <- t(replicate(200, bayes_ar(100, sc, "fixed1", gamma = 1,
                                    draws = 60, seed = sample.int(1e6, 1))))
  resm <- t(replicate(200, bayes_ar(100, sc, "moving", gamma = 2,
                                    draws = 60, seed = sample.int(1e6, 1))))
  cat(sprintf("%d   %s   %s   %s\n", j,
              paste(sprintf("%.2f", sc), collapse = "/"),
              paste(sprintf("%5.1f", colMeans(resf)), collapse = " "),
              paste(sprintf("%5.1f", colMeans(resm)), collapse = " ")))
}
cat("\n")

## ------------------------------------------------------------------
## 8. 非应答者减少百分比（图 7.7）
## ------------------------------------------------------------------
cat("== 7.13 非应答者减少（AR vs ER，K=1） ==\n")
red <- function(p1, p2, K = 1) {
  if (abs(p1 - p2) < 1e-12) return(0)
  a <- sqrt(p1) * (1 - p1) + sqrt(p2) * (1 - p2)
  den <- (p1 * (1 - p1) + K * p2 * (1 - p2)) *
    (K * (1 - p1) + 1 - p2)
  1 - K * a^2 / den
}
for (p2 in c(.1, .3, .5)) {
  cat("p2 =", p2, ":",
      paste(sprintf("p1=%.2f -> %.2f%%", c(p2, 1.5*p2, 2*p2),
                    100 * sapply(c(p2, 1.5*p2, 2*p2), red, p2 = p2)),
            collapse = "; "), "\n")
}
cat("\n")

## ------------------------------------------------------------------
## 9. 疗效-毒性权衡：Weibull 生存曲线
## ------------------------------------------------------------------
cat("== 7.12 疗效-毒性 ==\n")
tau <- 1.5
etaA <- -log(0.3) / tau^1.2
etaB <- -log(0.3) / tau^0.7
SA <- function(t) exp(-etaA * t^1.2)
SB <- function(t) exp(-etaB * t^0.7)
aucA <- integrate(SA, 0, tau)$value
aucB <- integrate(SB, 0, tau)$value
pEA <- SA(tau) * aucA / tau
pEB <- SB(tau) * aucB / tau
cat(sprintf("A: eta=%.4f, AUC=%.4f, pE=%.4f\n", etaA, aucA, pEA))
cat(sprintf("B: eta=%.4f, AUC=%.4f, pE=%.4f\n", etaB, aucB, pEB))
pTA <- .1; pTB <- .2
lamA <- pEA / pTA; lamB <- pEB / pTB
cat(sprintf("lambda_A=%.3f, lambda_B=%.3f, pi_A=%.3f, pi_B=%.3f\n",
            lamA, lamB, lamA/(lamA+lamB), lamB/(lamA+lamB)))
cat("\n")

## ------------------------------------------------------------------
## 10. 案例：表 7.1 之后 10 位患者的最小化分配
## ------------------------------------------------------------------
cat("== 案例：续接表 7.1 的 10 位患者 ==\n")
A <- c(10, 9, 11, 8, 7, 9, 3)   # 男, 女, 白人, 西裔, I, II, III
B <- c(8, 13, 12, 9, 6, 12, 3)
# 每位患者的因素水平（行号）：性别、种族、分期
profiles <- list(
  c(1, 3, 5), c(2, 4, 6), c(1, 4, 7), c(2, 3, 6), c(1, 3, 7),
  c(2, 4, 5), c(1, 3, 6), c(2, 3, 7), c(1, 4, 5), c(2, 3, 6)
)
labels <- c("男/白人/I", "女/西裔/II", "男/西裔/III", "女/白人/II", "男/白人/III",
            "女/西裔/I", "男/白人/II", "女/白人/III", "男/西裔/I", "女/白人/II")
set.seed(20260701)
cat("id  profile          G_A G_B  P(A)  assigned\n")
for (i in 1:10) {
  rows <- profiles[[i]]
  gA <- sum(abs((A[rows] + 1) - B[rows]))
  gB <- sum(abs(A[rows] - (B[rows] + 1)))
  pA <- if (gA < gB) 0.75 else if (gA > gB) 0.25 else 0.5
  arm <- if (runif(1) < pA) "A" else "B"
  if (arm == "A") A[rows] <- A[rows] + 1 else B[rows] <- B[rows] + 1
  cat(sprintf("%2d  %-15s  %3d %3d  %.2f  %s\n", i, labels[i], gA, gB, pA, arm))
}
cat("Final counts:\n")
print(data.frame(level = c("Male","Female","Caucasian","Hispanic","I","II","III"),
                 A = A, B = B, g = abs(A - B)), row.names = FALSE)
cat("\n")

cat("Runtime:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 3),
    "s\n")
