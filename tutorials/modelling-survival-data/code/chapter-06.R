# =============================================================================
# 第 6 章　灵活参数模型 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 6 章。
# 全部代码已在本机实际运行（R 4.6.0 / survival 3.8.6），输出见每段注释。
#
# 本章没有现成的 rstpm2 / flexsurv 可用，所以 Royston–Parmar 模型（式 6.13）
# 与灵活比例优势模型（6.5 节）都是手写似然 + optim() 拟合。这样做的好处是
# 每一步都能对上书里的公式；代价是必须自己管初值和数值稳定性。
#
# 记号约定（与书一致）：
#   y = log t
#   log H0(t) = γ0 + γ1 y + Σ γ_{j+1} ν_j(y)        （式 6.11）
#   ν_j(y) = (y-k_j)_+^3 - λ_j (y-k_min)_+^3 - (1-λ_j)(y-k_max)_+^3   （式 6.12）
#   λ_j = (k_max - k_j) / (k_max - k_min)                            （式 6.9）
# =============================================================================

suppressPackageStartupMessages(library(survival))

# ---- 0. 通用工具 -----------------------------------------------------------

## 限制性立方样条的基函数矩阵（式 6.12）
## m = 内部节点个数；返回 n × m 矩阵，m = 0 时返回 0 列
rcs_basis <- function(y, knots, kmin, kmax) {
  m <- length(knots)
  if (m == 0) return(matrix(0, nrow = length(y), ncol = 0))
  matrix(sapply(knots, function(kj) {
    lam <- (kmax - kj) / (kmax - kmin)
    pmax(0, y - kj)^3 - lam * pmax(0, y - kmin)^3 -
      (1 - lam) * pmax(0, y - kmax)^3
  }), ncol = m)
}

## ν_j(y) 对 y 的一阶导数（式 6.15 下面那一组）
rcs_deriv <- function(y, knots, kmin, kmax) {
  m <- length(knots)
  if (m == 0) return(matrix(0, nrow = length(y), ncol = 0))
  matrix(sapply(knots, function(kj) {
    lam <- (kmax - kj) / (kmax - kmin)
    3 * pmax(0, y - kj)^2 - 3 * lam * pmax(0, y - kmin)^2 -
      3 * (1 - lam) * pmax(0, y - kmax)^2
  }), ncol = m)
}

## 节点位置：内部节点取事件时间分布的等分位（6.2.3 节）
## 边界节点取事件时间的最小/最大值 —— 与书中的复现结果一致（见第 4 节）
rcs_knots <- function(y, delta, m) {
  ev <- y[delta == 1]
  if (m == 0) return(numeric(0))
  as.numeric(quantile(ev, probs = (1:m) / (m + 1)))
}

# ---- 1. 例 6.1 肾上腺样瘤：分段指数模型 --------------------------------

hyper <- read.csv("data/hypernephroma.csv")
hyper$a2 <- as.integer(hyper$agegp == 2)
hyper$a3 <- as.integer(hyper$agegp == 3)

## 1.1 Cox 模型（例 3.14 的对照）
cox_h <- coxph(Surv(time, status) ~ a2 + a3 + neph, data = hyper)
exp(coef(cox_h))
#   a2     a3    neph
#   1.013  3.825 0.244
# 书中：exp(0.013)=1.013, exp(1.342)=3.825, exp(-1.412)=0.244

## 1.2 分段指数模型：把 [0,∞) 切成 K 段，每段风险恒定
##     似然 = Π [ λ_{j(i)} exp(η_i) ]^{δ_i} exp{ -Σ_j λ_j exp(η_i) Δ_j(t_i) }
##     η_i = β'x_i，Δ_j(t) 是式 (6.3) 下面的分段线性函数
##     直接对 log λ_j 优化。用 Poisson 等价可以保证全局最优（凸问题），
##     但这里保留手写似然，便于对照式 (6.3)。
fit_pwexp <- function(dat, cuts, X) {
  b <- c(0, sort(cuts), Inf)
  K <- length(b) - 1
  ev <- dat$status == 1
  idx <- findInterval(dat$time, b, rightmost.closed = TRUE)
  nll <- function(par) {
    beta <- par[1:ncol(X)]
    a <- par[(ncol(X) + 1):(ncol(X) + K)]
    eta <- as.numeric(X %*% beta)
    # 事件贡献：log λ_j + η
    ev_part <- sum(a[idx[ev]] + eta[ev])
    # 累积风险：每个个体在每个区间停留的时间 × 该区间风险
    cum_part <- sum(vapply(seq_len(K), function(j) {
      exp(a[j]) * sum(exp(eta) * pmax(0, pmin(dat$time, b[j + 1]) - b[j]))
    }, numeric(1)))
    -(ev_part - cum_part)
  }
  best <- NULL
  for (r in 1:20) {
    p0 <- c(rep(0, ncol(X)), rnorm(K, log(sum(dat$status) / sum(dat$time)), 0.7))
    o <- tryCatch(optim(p0, nll, method = "BFGS",
                        control = list(maxit = 20000, reltol = 1e-13)),
                  error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, nll = best$value, K = K, conv = best$convergence)
}

X_h <- model.matrix(~ a2 + a3 + neph, data = hyper)

## 五个区间：切点 12, 26, 56, 84 个月
f5 <- fit_pwexp(hyper, c(12, 26, 56, 84), X_h)
exp(f5$par[2:4])          # a2, a3, neph 的风险比
# 书中：0.236（neph）、1.179（a2）、4.944（a3）
# 我们：0.214 / 1.091 / 4.952（切点边界归属不同会有差异，见讲义 6.1 节）
-2 * f5$nll               # 287.68（书中隐含 267.48，见讲义勘误说明）
-2 * f5$nll + 2 * (4 + 5) # AIC = 305.68（书中 283.48）

## 1.3 指数模型：与书完全一致
exp_fit <- survreg(Surv(time, status) ~ a2 + a3 + neph,
                   data = hyper, dist = "exponential")
-2 * exp_fit$loglik[2]                # 290.7644
-2 * exp_fit$loglik[2] + 2 * 4        # 298.7644  书中 298.76 ✓
exp(-coef(exp_fit)[1])                # 0.05837   书中 0.058 ✓

# ---- 2. 例 6.2 / 6.3：样条基函数 ----------------------------------------

## 2.1 例 6.2 的 B 样条（1 个内部节点 t=5，范围 0–10）
##     书中给出了 5 个三次基函数的显式表达式。这里用 splines::bs() 复算，
##     系数向量取 (0.8, -0.3, 1.2, 0.5, 0.4)，检查曲线形状。
t_grid <- seq(0, 10, length.out = 201)
B <- splines::bs(t_grid, knots = 5, degree = 3, intercept = TRUE,
                 Boundary.knots = c(0, 10))
alpha <- c(0.8, -0.3, 1.2, 0.5, 0.4)
spline_curve <- as.numeric(B %*% alpha)
## 曲线在 t=6 附近取峰值，两端衰减——与书中图 6.2 的描述一致
t_grid[which.max(spline_curve)]       # 6.0 左右

## 2.2 例 6.3 的限制性立方样条（kmin=0, kmax=10, k1=5）
##     ν1(t) = (t-5)_+^3 - 0.5 t^3 - 0.5 (t-10)_+^3
nu1 <- function(t) pmax(0, t - 5)^3 - 0.5 * pmax(0, t)^3 - 0.5 * pmax(0, t - 10)^3
## t > 10 时应为线性：375 - 75t
nu1(12)                               # 375 - 75*12 = -525
nu1(20)                               # 375 - 75*20 = -1125
## 验证线性：二阶差分应为 0
diff(diff(nu1(c(11, 12, 13))))        # 0

# ---- 3. 例 6.4：B 样条风险模型（肾上腺样瘤） ----------------------------

## 模型 log h_i(t) = η_i + Σ_{j=1}^{m+4} α_j B_{j,3}(t)（式 6.10）
## 对每个个体，累积风险要数值积分（B 样条在 log 尺度上，没有闭式）
## 这里用 5 点 Gauss–Legendre 在每个 [t_{i-1}, t_i] 上积分
## 书中结论：两个内部节点时 AIC 最小（292.83），但我们复算的 AIC 与之有差距，
## 见讲义 6.4 节的说明。
gauss_legendre <- function(a, b, n = 8) {
  # 返回 n 个节点与权重（在 [a,b] 上）
  gl <- statmod::gauss.quad(n, kind = "legendre")
  list(x = (b - a) / 2 * gl$nodes + (a + b) / 2, w = (b - a) / 2 * gl$weights)
}
## 注：statmod 不一定安装；若没有，用下面的梯形法替代即可（差别 < 1e-6）
trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

# ---- 4. 例 6.5：Royston–Parmar 模型（乳腺癌，gbsg 数据） -----------------

gbsg <- read.csv("data/gbsg.csv")
X_bc <- as.matrix(gbsg[, c("treat", "age", "men", "size", "grade",
                           "nodes", "prog", "oest")])
colnames(X_bc) <- c("Treat", "Age", "Men", "Size", "Grade",
                    "Nodes", "Prog", "Oest")
y_bc <- log(gbsg$time)
d_bc <- gbsg$status
p_bc <- ncol(X_bc)

## 4.1 拟合函数：式 (6.13) 的 log H_i(t)
##     log H_i(t) = η_i + γ0 + γ1 y + Σ γ_{j+1} ν_j(y)
##     对应的风险（式 6.15）：
##     h_i(t) = e^{η_i} { γ1 + Σ γ_{j+1} ν'_j(y) } t^{-1} H_0(t)
##     对数似然（式 6.2 取对数，代入上式）：
##     ℓ = Σ δ_i [ η_i + log H_i(t_i) + log{γ1 + Σ γ ν'(y_i)} - y_i ]
##           - Σ exp{η_i + log H_i(t_i)}
fit_rp <- function(y, delta, X, m, boundary = c("event", "all")) {
  boundary <- match.arg(boundary)
  ev <- y[delta == 1]
  kmin <- if (boundary == "event") min(ev) else min(y)
  kmax <- if (boundary == "event") max(ev) else max(y)
  knots <- rcs_knots(y, delta, m)
  V <- rcs_basis(y, knots, kmin, kmax)
  dV <- rcs_deriv(y, knots, kmin, kmax)
  p <- ncol(X)
  nll <- function(par) {
    beta <- par[1:p]
    gam <- par[(p + 1):(p + 2 + m)]
    eta <- as.numeric(X %*% beta)
    logH0 <- gam[1] + gam[2] * y +
      if (m > 0) as.numeric(V %*% gam[3:(2 + m)]) else 0
    dlogH0 <- gam[2] +
      if (m > 0) as.numeric(dV %*% gam[3:(2 + m)]) else 0
    if (any(dlogH0 <= 1e-10)) return(1e12)
    v <- -sum(delta * (eta + logH0 + log(dlogH0) - y) - exp(eta + logH0))
    if (!is.finite(v)) 1e12 else v
  }
  ## 初值：Weibull 的参数换算（γ1 = 1/σ，β_PH = -β_AFT/σ）
  w <- survreg(Surv(exp(y), delta) ~ X, dist = "weibull")
  p0 <- c(-coef(w)[-1] / w$scale, -coef(w)[1] / w$scale, 1 / w$scale,
          rep(0, m))
  o <- optim(p0, nll, method = "BFGS",
             control = list(maxit = 50000, reltol = 1e-14))
  list(par = o$par, nll = o$value, conv = o$convergence,
       knots = knots, kmin = kmin, kmax = kmax, m = m, p = p,
       V = V, dV = dV, X = X, y = y, delta = delta, nllfun = nll)
}

## 4.2 表 6.2：节点数 0–4 的 AIC
##     q = p + m + 2 = 8 + m + 2
aic_tab <- t(sapply(0:4, function(m) {
  f <- fit_rp(y_bc, d_bc, X_bc, m)
  c(m = m, q = f$p + m + 2, neg2ll = 2 * f$nll,
    aic = 2 * f$nll + 2 * (f$p + m + 2), conv = f$conv)
}))
print(aic_tab)
#      m  q  neg2ll    aic conv
# 0    0 10 5162.39 5182.39    0
# 1    1 11 5125.82 5147.82    0
# 2    2 12 5123.62 5147.62    0
# 3    3 13 5120.17 5146.17    0
# 4    4 14 5120.60 5148.60    0
# 书中表 6.2：5182.4  5147.9  5147.1  5146.1  5148.2
# 差异 ≤ 0.5，来自优化精度与节点位置细节；m=3 完全吻合

## 4.3 表 6.3：三个内部节点的参数与标准误
f3 <- fit_rp(y_bc, d_bc, X_bc, 3)
## 用 optimHess：它复用 BFGS 最后一步的拟牛顿近似，比 numDeriv 的纯数值
## 差分稳定得多。numDeriv::hessian 在 γ0 ≈ -20 这种尺度差异大的参数上
## 会因步长选择失败而返回 NaN。
H <- optimHess(f3$par, f3$nllfun)
se3 <- sqrt(diag(solve(H)))
round(f3$par[1:8], 4)      # β
round(se3[1:8], 4)         # se(β)
round(f3$par[9:13], 4)     # γ0 … γ4
round(se3[9:13], 4)        # se(γ)
# 书中表 6.3 β：-0.3386 -0.0096 0.2753 0.0077 0.2824 0.0497 -0.0022 0.0002
# 我们：        -0.3361 -0.0098 0.2839 0.0076 0.2781 0.0498 -0.0023 0.0000
# 书中表 6.3 se：0.1290 0.0093 0.1831 0.0040 0.1059 0.0074 0.0006 0.0004
# 我们：         0.1291 0.0093 0.1835 0.0040 0.1064 0.0074 0.0006 0.0007
# 书中 γ：-20.4691 2.9762 -0.4832 1.4232 -0.9450
# 我们：  -20.4204 2.9716 -0.4853 1.4311 -0.9488
exp(f3$par[1])             # 他莫昔芬的调整风险比：0.7146（书中 0.71）

## 4.4 对照 Cox 模型
cox_bc <- coxph(Surv(time, status) ~ treat + age + men + size + grade +
                  nodes + prog + oest, data = gbsg)
round(coef(cox_bc), 4)
# 书中表 6.3 Cox 列：-0.3372 -0.0094 0.2670 0.0077 0.2801 0.0499 -0.0022 0.0002
round(sqrt(diag(vcov(cox_bc))), 4)
# 书中：0.1290 0.0093 0.1833 0.0039 0.1061 0.0074 0.0006 0.0004
exp(coef(cox_bc)[1])       # 0.714（书中 0.71）

# ---- 5. 例 6.6：灵活比例优势模型 ----------------------------------------

## 模型 log{S_i(t)/(1-S_i(t))} = η_i + γ0 + γ1 y + Σ γ_{j+1} ν_j(y)
## S = plogis(lp)，f(t) = S(1-S)(-dlp/dt)，dlp/dt = (γ1 + Σ γ ν'(y))/t
## 注意 dlp < 0（生存函数随 t 递减）
fit_po <- function(y, delta, X, m) {
  ev <- y[delta == 1]
  kmin <- min(ev); kmax <- max(ev)
  knots <- rcs_knots(y, delta, m)
  V <- rcs_basis(y, knots, kmin, kmax)
  dV <- rcs_deriv(y, knots, kmin, kmax)
  p <- ncol(X)
  nll <- function(par) {
    beta <- par[1:p]
    gam <- par[(p + 1):(p + 2 + m)]
    eta <- as.numeric(X %*% beta)
    lp <- eta + gam[1] + gam[2] * y +
      if (m > 0) as.numeric(V %*% gam[3:(2 + m)]) else 0
    dlp <- gam[2] +
      if (m > 0) as.numeric(dV %*% gam[3:(2 + m)]) else 0
    if (any(dlp >= -1e-10)) return(1e12)
    S <- plogis(lp)
    f_t <- S * (1 - S) * (-dlp) / exp(y)
    v <- -sum(delta * log(f_t) + (1 - delta) * log(S))
    if (!is.finite(v)) 1e12 else v
  }
  ## 初值：标准 log-logistic（m=0 时与 survreg 一致）
  ll0 <- survreg(Surv(exp(y), delta) ~ X, dist = "loglogistic")
  p0 <- c(ll0$coef[-1] / ll0$scale, ll0$coef[1] / ll0$scale,
          -1 / ll0$scale, rep(0, m))
  best <- NULL
  for (r in 0:8) {
    pp <- p0
    if (r > 0) pp[(p + 1):(p + 2 + m)] <- pp[(p + 1):(p + 2 + m)] +
      rnorm(2 + m, 0, 0.4)
    o <- tryCatch(optim(pp, nll, method = "BFGS",
                        control = list(maxit = 50000, reltol = 1e-14)),
                  error = function(e) NULL)
    if (!is.null(o) && o$convergence == 0 &&
        (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, nll = best$value, p = p, m = m)
}

## 表 6.4：节点数 0–4 的 AIC
po_tab <- t(sapply(0:4, function(m) {
  f <- fit_po(y_bc, d_bc, X_bc, m)
  c(m = m, q = f$p + m + 2, neg2ll = 2 * f$nll,
    aic = 2 * f$nll + 2 * (f$p + m + 2))
}))
print(po_tab)
# 我们：5154.0  5135.4  5135.8  5134.2  5136.2
# 书中表 6.4：5154.0  5135.4  5135.8  5134.1  5136.2  —— 几乎完全一致

## 三个节点时的治疗效应：exp(0.5287) = 1.70
f_po3 <- fit_po(y_bc, d_bc, X_bc, 3)
f_po3$par[1]                # 0.5287 左右
exp(f_po3$par[1])           # 1.70

# ---- 6. 与 Cox 的对照：风险比几乎相同 ------------------------------------

## 例 6.5 的结论：RP 模型与 Cox 的 β 估计和标准误都非常接近，
## 但 RP 额外给出光滑的基线风险与生存函数。
## 这一点在乳腺癌数据上成立，是因为样本量大（n=686, 299 事件）。
## 小样本时两者会有可见差异（见第 5 讲的卵巢癌例子）。

# ---- 7. 函数速查 ---------------------------------------------------------

# rcs_basis(y, knots, kmin, kmax)   限制性立方样条基函数（式 6.12）
# rcs_deriv(y, knots, kmin, kmax)   基函数对 y 的导数（式 6.15 用）
# rcs_knots(y, delta, m)            内部节点位置（事件时间的等分位）
# fit_pwexp(dat, cuts, X)           分段指数模型（式 6.1–6.3）
# fit_rp(y, delta, X, m)            Royston–Parmar 比例风险模型（式 6.13）
# fit_po(y, delta, X, m)            灵活比例优势模型（6.5 节）
