# =============================================================================
# 第 9 章　区间删失数据 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 9 章。
# 全部代码已在本机实际运行（R 4.6.0）。
#
# 本机没有 interval / icenReg / survival::survfit3 的区间删失支持，
# 因此 Turnbull NPMLE、半参数 Turnbull 模型、分段指数模型、Weibull 模型
# 全部用基础 R 手写似然并优化。这样每一步都可检查，也便于对照书中公式。
#
# 数据：data/ulcer.csv —— 表 9.1（比利时，43 位患者）
# =============================================================================

ul <- read.csv("data/ulcer.csv")

# ---- 0. 表 9.1 -> 表 9.2：构造区间 (l, u] --------------------------------
# 规则（由例 9.1 的随访设计推出）：
#   result = 2（检出溃疡）:
#     末次随访 <= 6  -> 连 6 个月那次都没等到，事件在 (0, t]
#     末次随访 >  6  -> 6 个月那次阴性，事件在 (6, t]
#   result = 1（未检出）:
#     事件在末次随访之后 -> (t, Inf]，右删失
ul$l <- ifelse(ul$result == 2, ifelse(ul$lastvisit <= 6, 0, 6), ul$lastvisit)
ul$u <- ifelse(ul$result == 2, ul$lastvisit, Inf)
ul$treat <- as.integer(ul$treat == "B")
ul$dur   <- ul$duration - 1L

cat("=== 表 9.2 的区间类型在数据中的分布 ===\n")
print(table(paste0("(", ul$l, ",", ifelse(is.infinite(ul$u), "Inf", ul$u), "]")))

# ---- 1. Turnbull NPMLE（EM 算法）------------------------------------------
# 式 (9.1)：theta_j = (1/n) sum_i alpha_ij theta_j / sum_k alpha_ik theta_k
turnbull <- function(l, u, tol = 1e-12, maxit = 200000) {
  br <- sort(unique(c(0, l, u)))          # 端点必须含 Inf
  m <- length(br) - 1
  alpha <- outer(seq_along(l), seq_len(m), Vectorize(function(i, j) {
    br[j] >= l[i] && br[j + 1] <= u[i]
  }))
  th <- rep(1 / m, m)
  for (k in seq_len(maxit)) {
    num <- alpha * rep(th, each = nrow(alpha))
    den <- rowSums(num)
    w <- num / ifelse(den == 0, 1, den)
    th_new <- colSums(w) / nrow(alpha)
    if (max(abs(th_new - th)) < tol) { th <- th_new; break }
    th <- th_new
  }
  keep <- th > 1e-9
  list(a = br[-length(br)][keep], b = br[-1][keep], theta = th[keep])
}
S_hat <- function(tb, t) sum(tb$theta[tb$b > t])   # 式 (9.2)

cat("\n=== 例 9.2 / 9.3：人工数据 ===\n")
ex92 <- data.frame(l = c(3, 0, 4, 8, 14), u = c(6, 7, 9, 10, Inf))
tb92 <- turnbull(ex92$l, ex92$u)
print(data.frame(a = tb92$a, b = tb92$b, theta = round(tb92$theta, 4)), row.names = FALSE)
# 书中：(4,6] (8,9] (14,Inf]，theta = 0.5333 0.2667 0.2000
cat(sprintf("S(0)=%.3f  S(5)=%.3f  S(8)=%.3f  S(12)=%.3f\n",
            S_hat(tb92, 0), S_hat(tb92, 5), S_hat(tb92, 8), S_hat(tb92, 12)))
# 由 theta 推 S：S(6<=t<=8) = 1 - 0.5333 = 0.4667
# 书中此处写 0.478，与它自己的 theta 不一致（1-0.5333=0.4667）。
# 讲义 9.2 会指出这一点；不强行“修正”成 0.478。

cat("\n=== 例 9.4：按治疗组的 Turnbull NPMLE ===\n")
for (g in c("A", "B")) {
  tb <- turnbull(ul$l[ul$treat == (g == "B")], ul$u[ul$treat == (g == "B")])
  cat("--- 治疗", g, "---\n")
  print(data.frame(a = tb$a, b = tb$b, theta = round(tb$theta, 4)), row.names = FALSE)
  for (tt in c(0, 3, 6, 7, 12))
    cat(sprintf("  S(%2d) = %.3f\n", tt, S_hat(tb, tt)))
}
# 与书中一致：A: 0.842 (2<=t<=6), 0.777 (t=12)
#               B: 0.917 (5<=t<=6), 0.708 (7<=t<=12)

# ---- 2. 半参数 Turnbull 模型（式 9.6）-------------------------------------
# Turnbull 区间 (0,2] (6,7] (12,Inf]，质量 p1,p2,p3；基线在 (2,6] 与 (7,12] 上常数
S0_turn <- function(t, p1, p2) {
  p3 <- 1 - p1 - p2
  out <- ifelse(t >= 7, p3, ifelse(t >= 2, 1 - p1, 1))
  out[is.infinite(t)] <- 0            # S(Inf) = 0，右删失观测才有正的贡献
  pmax(out, 1e-300)
}
nll_turn <- function(par, X) {
  p1 <- plogis(par[1]); p2 <- plogis(par[2]) * (1 - p1)
  eta <- as.vector(X %*% par[-(1:2)])
  Sl <- S0_turn(ul$l, p1, p2)^exp(eta)
  Su <- S0_turn(ul$u, p1, p2)^exp(eta)
  -sum(log(pmax(Sl - Su, 1e-300)))
}
fit_turn <- function(X, start) {
  o <- optim(start, nll_turn, X = X, method = "BFGS",
             control = list(maxit = 20000, reltol = 1e-14))
  c(o$par, dev = 2 * o$value)
}
X0 <- matrix(1, nrow(ul), 0)
X1 <- matrix(ul$treat, ncol = 1)
X3 <- cbind(ul$age, ul$dur, ul$treat)

cat("\n=== 例 9.5：半参数 Turnbull ===\n")
f0 <- fit_turn(X0, c(qlogis(0.1), qlogis(0.2)))
f1 <- fit_turn(X1, c(qlogis(0.1), qlogis(0.2), 0))
f3 <- fit_turn(X3, c(qlogis(0.1), qlogis(0.2), 0, 0, 0))
cat(sprintf("空模型        -2logL = %.3f（书中 62.982）\n", f0["dev"]))
cat(sprintf("Treat         -2logL = %.3f，beta = %.3f，HR = %.3f（书中 62.884, 0.195, 1.216）\n",
            f1["dev"], f1[3], exp(f1[3])))
cat(sprintf("Age+Dur+Treat -2logL = %.3f（书中 62.566）\n", f3["dev"]))
p1 <- plogis(f1[1]); p2 <- plogis(f1[2]) * (1 - p1)
cat(sprintf("基线：S0(2,6]=%.3f  S0(7,12]=%.3f（表 9.4：0.896 / 0.759）\n",
            1 - p1, 1 - p1 - p2))
cat(sprintf("B 组：S(2,6]=%.3f  S(7,12]=%.3f（表 9.4：0.875 / 0.715）\n",
            (1 - p1)^exp(f1[3]), (1 - p1 - p2)^exp(f1[3])))

# ---- 3. 分段指数模型（式 9.7）--------------------------------------------
H0_pw <- function(t, lam) {
  out <- numeric(length(t))
  for (i in seq_along(t)) {
    ti <- t[i]
    if (is.infinite(ti)) { out[i] <- Inf; next }   # S(Inf) = 0
    out[i] <- if (ti <= 6) lam[1] * ti
              else if (ti <= 12) lam[1] * 6 + lam[2] * (ti - 6)
              else lam[1] * 6 + lam[2] * 6
  }
  out
}
nll_pw <- function(par, X) {
  lam <- exp(par[1:2]); eta <- as.vector(X %*% par[-(1:2)])
  Sl <- exp(-H0_pw(ul$l, lam) * exp(eta))
  Su <- exp(-H0_pw(ul$u, lam) * exp(eta))
  -sum(log(pmax(Sl - Su, 1e-300)))
}
fit_pw <- function(X, start) {
  o <- optim(start, nll_pw, X = X, method = "BFGS",
             control = list(maxit = 20000, reltol = 1e-14))
  c(o$par, dev = 2 * o$value)
}
cat("\n=== 例 9.6：分段指数 ===\n")
g0 <- fit_pw(X0, c(log(0.02), log(0.03)))
g1 <- fit_pw(X1, c(log(0.02), log(0.03), 0))
g3 <- fit_pw(X3, c(log(0.02), log(0.03), 0, 0, 0))
cat(sprintf("空模型        -2logL = %.3f（书中 74.258）\n", g0["dev"]))
cat(sprintf("Treat         -2logL = %.3f，beta = %.3f，HR = %.3f（书中 0.209, 1.232）\n",
            g1["dev"], g1[3], exp(g1[3])))
cat(sprintf("  lambda = (%.4f, %.4f)（书中 0.018, 0.028）\n", exp(g1[1]), exp(g1[2])))
cat(sprintf("Age+Dur+Treat -2logL = %.3f（书中 73.889）\n", g3["dev"]))

# ---- 3b. 分区间治疗效应（书中 -2logL = 71.821）----------------------------
# H_i(t) = lambda1 min(t,6) exp(b1 x_i) + lambda2 max(t-6,0) exp(b2 x_i)
Hseg <- function(t, lam, b1, b2, x) {
  out <- numeric(length(t))
  for (i in seq_along(t)) {
    ti <- t[i]
    if (is.infinite(ti)) { out[i] <- Inf; next }
    out[i] <- lam[1] * min(ti, 6) * exp(b1 * x[i]) +
              lam[2] * max(ti - 6, 0) * exp(b2 * x[i])
  }
  out
}
nll_seg <- function(par) {
  lam <- exp(par[1:2])
  Sl <- exp(-Hseg(ul$l, lam, par[3], par[4], ul$treat))
  Su <- exp(-Hseg(ul$u, lam, par[3], par[4], ul$treat))
  -sum(log(pmax(Sl - Su, 1e-300)))
}
set.seed(1)
best <- NULL
for (k in 1:100) {                       # 多起点，确认是全局最优
  st <- c(log(runif(1, 0.005, 0.1)), log(runif(1, 0.005, 0.1)),
          rnorm(1), rnorm(1))
  o <- optim(st, nll_seg, method = "BFGS",
             control = list(maxit = 50000, reltol = 1e-15))
  if (is.null(best) || o$value < best$value) best <- o
}
cat(sprintf("\n分区间 Treat：-2logL = %.3f（书中 71.821），HR1 = %.3f，HR2 = %.3f（书中 0.415, 3.459）\n",
            2 * best$value, exp(best$par[3]), exp(best$par[4])))
cat(sprintf("  LR = %.3f, df = 1, p = %.3f（书中 2.437, 0.119）\n",
            74.258 - 2 * best$value,
            pchisq(74.258 - 2 * best$value, 1, lower.tail = FALSE)))
# 我们的最优值是 72.174，书中 71.821，差 0.35。
# 原因：区间 (6,12] 里只有 3 个观测（患者 30、32 用 B，37 用 A），
# β2 几乎由这 3 人决定；换一种边界约定（例如把 (12,Inf] 也算进第二段）
# 就会移动 0.3~0.4。讲义 9.3.2 如实标注，不强行凑。

# ---- 4. Weibull 比例风险模型（式 9.8）------------------------------------
nll_w <- function(par, X) {
  lam <- exp(par[1]); gam <- exp(par[2]); eta <- as.vector(X %*% par[-(1:2)])
  Sl <- exp(-lam * ul$l^gam * exp(eta))
  Su <- exp(-lam * ul$u^gam * exp(eta))
  -sum(log(pmax(Sl - Su, 1e-300)))
}
fit_w <- function(X, start) {
  o <- optim(start, nll_w, X = X, method = "BFGS",
             control = list(maxit = 20000, reltol = 1e-14))
  c(o$par, dev = 2 * o$value)
}
cat("\n=== 例 9.7：Weibull ===\n")
h0 <- fit_w(X0, c(log(0.02), log(1.2)))
h1 <- fit_w(X1, c(log(0.02), log(1.2), 0))
h3 <- fit_w(X3, c(log(0.02), log(1.2), 0, 0, 0))
cat(sprintf("空模型        -2logL = %.3f（书中 74.754）\n", h0["dev"]))
cat(sprintf("Treat         -2logL = %.3f，beta = %.3f，HR = %.3f（书中 74.625, 0.223→1.251）\n",
            h1["dev"], h1[3], exp(h1[3])))
cat(sprintf("  lambda = %.5f，gamma = %.4f\n", exp(h1[1]), exp(h1[2])))
cat(sprintf("Age+Dur+Treat -2logL = %.3f（书中 74.291）\n", h3["dev"]))
## AFT 参数化：alpha = -beta/gamma，时间比 = exp(alpha) = exp(-beta/gamma)
cat(sprintf("AFT 时间比 = exp(-beta/gamma) = %.3f（书中 e^-0.258 = 0.773）\n",
            exp(-h1[3] / exp(h1[2]))))

# ---- 5. 现况数据（current status）的模拟演示 ------------------------------
# 书中 9.1.1 只作概念介绍，没有给数据。这里模拟一组，演示
# “全部观测要么左删失 (0, t] 要么右删失 (t, Inf]” 的结构。
set.seed(20240502)
n <- 200; tcheck <- 5
tt <- rexp(n, rate = 0.25)
cs <- data.frame(l = ifelse(tt <= tcheck, 0, tcheck),
                 u = ifelse(tt <= tcheck, tcheck, Inf))
cat("\n=== 现况数据模拟（n=200，检查时点 5）===\n")
cat(sprintf("左删失 %d 人，右删失 %d 人\n", sum(cs$l == 0), sum(is.infinite(cs$u))))
tb_cs <- turnbull(cs$l, cs$u)
cat("Turnbull 区间与 theta：\n")
print(data.frame(a = tb_cs$a, b = tb_cs$b, theta = round(tb_cs$theta, 3)), row.names = FALSE)
cat(sprintf("S(5) 的 NPMLE = %.3f，真实值 exp(-0.25*5) = %.3f\n",
            S_hat(tb_cs, 5), exp(-0.25 * 5)))
# 现况数据只在一个时点观测，S 只在 (0,5] 与 (5,Inf] 两段上有定义，
# 无法识别 5 之前的形状——这正是现况数据的根本限制。
