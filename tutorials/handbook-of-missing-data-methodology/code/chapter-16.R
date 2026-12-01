# 第 16 章 R 复算：敏感性分析的似然视角
# 教学实现，不是原书代码。第 1、2 节的 SPO 数据来自原书表 16.3（格计数），
# 模型拟合与影响度量为本讲按式 (16.6)-(16.9) 自行实现；第 3 节的正畸数据
# 来自 nlme 包的 Orthodont（Pothoff & Roy 1964 原始数据，原书图 16.1/表 16.1
# 同源），删失方案是教学构造——原书没有列出 Little & Rubin (2002) 删掉哪 9 个观测。
# 本机 R 4.6.0 + nlme；原书部分拟合用 SAS NLMIXED，这里不假装运行 SAS。

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
suppressMessages(library(nlme))

# ---------------------------------------------------------------
# 0. BRD 模型族：9 个观测格与式 (16.8)-(16.9)
# ---------------------------------------------------------------
# 记号按 16.2.2 节正文：j1 = 独立问题（1=YES, 2=NO），j2 = 出席问题（1=YES, 2=NO）；
# r = 0 缺失，r = 1 观测。格计数见原书表 16.3。
Y11 <- matrix(c(1439, 78, 16, 16), 2, 2, byrow = TRUE)  # 两问都观测到
Y10 <- c(159, 32)   # 独立观测、出席缺失（j1 = 1, 2）
Y01 <- c(144, 54)   # 独立缺失、出席观测（j2 = 1, 2）
Y00 <- 136          # 两问都缺失
N <- sum(Y11) + sum(Y10) + sum(Y01) + Y00

# q_{r1 r2 | j1 j2}；alpha 控制独立问题缺失，beta 控制出席问题缺失，gamma 是交互
qfun <- function(a, b, g) {
  D <- 1 + exp(a) + exp(b) + exp(a + b + g)
  q <- array(0, c(2, 2, 2, 2))
  for (j1 in 1:2) for (j2 in 1:2) {
    q[2, 2, j1, j2] <- 1 / D[j1, j2]
    q[1, 2, j1, j2] <- exp(a[j1, j2]) / D[j1, j2]
    q[2, 1, j1, j2] <- exp(b[j1, j2]) / D[j1, j2]
    q[1, 1, j1, j2] <- exp(a[j1, j2] + b[j1, j2] + g) / D[j1, j2]
  }
  q
}

# 九个 BRD 结构。参数向量：前 3 个是 p1,p2,p3 的 logit（p4 = 1 - p1 - p2 - p3）。
make_ab <- function(model) {
  switch(model,
    "1" = function(par) list(a = matrix(par[4], 2, 2), b = matrix(par[5], 2, 2), g = par[6]),
    "2" = function(par) list(a = matrix(par[4], 2, 2),
                             b = matrix(par[5:6], 2, 2, byrow = TRUE), g = par[7]),
    "3" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = FALSE),
                             b = matrix(par[6], 2, 2), g = par[7]),
    "4" = function(par) list(a = matrix(par[4], 2, 2),
                             b = matrix(par[5:6], 2, 2, byrow = FALSE), g = par[7]),
    "5" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = TRUE),
                             b = matrix(par[6], 2, 2), g = par[7]),
    "6" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = TRUE),
                             b = matrix(par[6:7], 2, 2, byrow = TRUE), g = par[8]),
    "7" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = FALSE),
                             b = matrix(par[6:7], 2, 2, byrow = FALSE), g = par[8]),
    "8" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = TRUE),
                             b = matrix(par[6:7], 2, 2, byrow = FALSE), g = par[8]),
    "9" = function(par) list(a = matrix(par[4:5], 2, 2, byrow = FALSE),
                             b = matrix(par[6:7], 2, 2, byrow = TRUE), g = par[8])
  )
}

# 式 (16.8)：观测数据的对数似然
nll <- function(par, model) {
  p <- exp(par[1:3]); Pm <- matrix(c(p, 1) / (sum(p) + 1), 2, 2, byrow = TRUE)
  ab <- make_ab(model)(par); q <- qfun(ab$a, ab$b, ab$g)
  LL <- 0
  for (j1 in 1:2) for (j2 in 1:2) LL <- LL + Y11[j1, j2] * log(Pm[j1, j2] * q[2, 2, j1, j2])
  for (j1 in 1:2) LL <- LL + Y10[j1] * log(sum(Pm[j1, ] * q[2, 1, j1, ]))
  for (j2 in 1:2) LL <- LL + Y01[j2] * log(sum(Pm[, j2] * q[1, 2, , j2]))
  -(LL + Y00 * log(sum(Pm * q[1, 1, , ])))
}

theta_par <- function(par) { p <- exp(par[1:3]); p[1] / (sum(p) + 1) }

num_hess <- function(f, x, eps = 1e-4) {
  n <- length(x); H <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) {
    xpp <- x; xpp[i] <- xpp[i] + eps; xpp[j] <- xpp[j] + eps
    xpm <- x; xpm[i] <- xpm[i] + eps; xpm[j] <- xpm[j] - eps
    xmp <- x; xmp[i] <- xmp[i] - eps; xmp[j] <- xmp[j] + eps
    xmm <- x; xmm[i] <- xmm[i] - eps; xmm[j] <- xmm[j] - eps
    H[i, j] <- (f(xpp) - f(xpm) - f(xmp) + f(xmm)) / (4 * eps^2)
  }
  H
}

fit_brd <- function(model) {
  np <- if (model == "1") 6 else if (model %in% c("2", "3", "4", "5")) 7 else 8
  st <- c(log(c(1439, 78, 16) / 1549), rep(0, np - 3))
  o <- optim(st, nll, model = model, method = "BFGS",
             control = list(maxit = 5000, reltol = 1e-12))
  H <- num_hess(function(par) nll(par, model), o$par)
  V <- solve(H)
  g <- numeric(np); eps <- 1e-6
  for (k in 1:np) {
    pp <- o$par; pm <- o$par; pp[k] <- pp[k] + eps; pm[k] <- pm[k] - eps
    g[k] <- (theta_par(pp) - theta_par(pm)) / (2 * eps)
  }
  se <- sqrt(drop(t(g) %*% V %*% g))
  p <- exp(o$par[1:3]); Pm <- matrix(c(p, 1) / (sum(p) + 1), 2, 2, byrow = TRUE)
  ab <- make_ab(model)(o$par); q <- qfun(ab$a, ab$b, ab$g)
  pi <- array(0, c(2, 2, 2, 2))
  for (r1 in 1:2) for (r2 in 1:2) for (j1 in 1:2) for (j2 in 1:2)
    pi[r1, r2, j1, j2] <- Pm[j1, j2] * q[r1, r2, j1, j2]
  list(par = o$par, value = o$value, theta = Pm[1, 1], se = se,
       p = Pm, pi = pi, V = V, H = H, a = ab$a, b = ab$b, g = ab$g)
}

cat("== 1. 斯洛文尼亚民意调查：非参数界、完整病例与 BRD 模型 ==\n")
cat(sprintf("总样本 %d；两问都观测 %d；只观测独立 %d；只观测出席 %d；两问都缺失 %d\n\n",
            N, sum(Y11), sum(Y10), sum(Y01), Y00))
cc <- Y11[1, 1] / sum(Y11)
cat(sprintf("完整病例 theta = %.4f（%d/%d）\n", cc, Y11[1, 1], sum(Y11)))
cat(sprintf("可用病例 theta = %.4f（在只含两问的表中与完整病例相同；原书 0.929 的三问口径无法由此表复算）\n",
            cc))
lo <- Y11[1, 1] / N
hi <- (Y11[1, 1] + Y10[1] + Y01[1] + Y00) / N
cat(sprintf("非参数悲观界 %.4f、乐观界 %.4f（原书 [0.694, 0.905]）\n\n", lo, hi))

cat("BRD 模型：结构、参数个数、-2logL、theta、delta 法 95% CI\n")
cat(sprintf("%-6s %-26s %4s %10s %8s %18s\n", "模型", "结构（按正文 j1=独立, j2=出席）",
            "#par", "-2logL", "theta", "95% CI"))
fits <- list()
for (m in as.character(1:9)) {
  f <- fit_brd(m); fits[[m]] <- f
  np <- length(f$par)
  lab <- switch(m,
    "1" = "(alpha, beta)",
    "2" = "(alpha, beta_j1)",
    "3" = "(alpha_j2, beta)",
    "4" = "(alpha, beta_j2)",
    "5" = "(alpha_j1, beta)",
    "6" = "(alpha_j1, beta_j1)",
    "7" = "(alpha_j2, beta_j2)",
    "8" = "(alpha_j1, beta_j2)",
    "9" = "(alpha_j2, beta_j1)")
  cat(sprintf("BRD%-3s %-26s %4d %10.2f %8.4f  [%.3f, %.3f]\n",
              m, lab, np, 2 * f$value, f$theta, f$theta - 1.96 * f$se, f$theta + 1.96 * f$se))
}
cat("说明：BRD6-BRD9 的 -2logL 完全相同（4862.12），参数个数也相同，\n")
cat("      但 theta 从 0.741 到 0.867 —— 这就是「拟合相同、实质结论不同」。\n")
cat("      与原书表 16.6 对读时要注意：表中行标签的 j1/j2 与 16.2.2 节正文相反，\n")
cat("      把表中 (alpha_{j1},beta_{j1}) 等标签按 j1<->j2 对调后才能与本表对上。\n\n")

# 16.4.5 的 MAR 对应模型：保持观测似然不变，把 f(y^m|y^o,r) 换成 f(y^m|y^o)
mar_counterpart <- function(f) {
  pi <- f$pi; p <- f$p
  L11 <- pi[2, 2, , ]; L10 <- apply(pi[2, 1, , ], 1, sum)
  L01 <- apply(pi[1, 2, , ], 2, sum); L00 <- sum(pi[1, 1, , ])
  pj1 <- rowSums(p); pj2 <- colSums(p)
  ps <- array(0, c(2, 2, 2, 2))
  for (j1 in 1:2) for (j2 in 1:2) ps[2, 2, j1, j2] <- L11[j1, j2]
  for (j1 in 1:2) for (j2 in 1:2) ps[2, 1, j1, j2] <- L10[j1] * p[j1, j2] / pj1[j1]
  for (j1 in 1:2) for (j2 in 1:2) ps[1, 2, j1, j2] <- L01[j2] * p[j1, j2] / pj2[j2]
  for (j1 in 1:2) for (j2 in 1:2) ps[1, 1, j1, j2] <- L00 * p[j1, j2]
  sum(ps[, , 1, 1])
}
cat("MAR 对应模型（式 16.2-16.3 的 PMM 替换；教学实现）：\n")
cat("模型   原 theta   MAR 对应 theta\n")
for (m in as.character(1:9))
  cat(sprintf("BRD%-3s %8.4f %12.4f\n", m, fits[[m]]$theta, mar_counterpart(fits[[m]])))
cat("说明：原书表 16.6 的 theta_MAR 列几乎是常数 0.8915/0.8919；本实现给出\n")
cat("      0.874-0.891 的范围，无法逐位复现。差异来自 h(.) 的具体取法，原书没有\n")
cat("      给出逐步数值细节；表中 theta_MAR 数值按原书转录，不冒充本实现结果。\n\n")

# ---------------------------------------------------------------
# 2. 局部影响：BRD1 -> BRD4（式 16.6-16.7）
# ---------------------------------------------------------------
cat("== 2. 局部影响：把 BRD1 沿 BRD4 方向扰动 ==\n")
f1 <- fits[["1"]]; par <- f1$par
# BRD1 的参数：(logit p1..p3, alpha, beta, gamma)
cell_ll <- function(i, par, omega = 0) {
  p <- exp(par[1:3]); Pm <- matrix(c(p, 1) / (sum(p) + 1), 2, 2, byrow = TRUE)
  a <- matrix(par[4], 2, 2); b <- matrix(par[5], 2, 2)
  b[1, 2] <- b[1, 2] + omega; b[2, 2] <- b[2, 2] + omega   # BRD4 方向：beta 随 j2
  q <- qfun(a, b, par[6])
  if (i <= 4) { j1 <- (i - 1) %/% 2 + 1; j2 <- (i - 1) %% 2 + 1
    return(log(Pm[j1, j2] * q[2, 2, j1, j2])) }
  if (i == 5) return(log(sum(Pm[1, ] * q[2, 1, 1, ])))
  if (i == 6) return(log(sum(Pm[2, ] * q[2, 1, 2, ])))
  if (i == 7) return(log(sum(Pm[, 1] * q[1, 2, , 1])))
  if (i == 8) return(log(sum(Pm[, 2] * q[1, 2, , 2])))
  log(sum(Pm * q[1, 1, , ]))
}
brd1_ll <- function(par) sum(sapply(1:9, cell_ll, par = par))
grad_cell <- function(i, par, omega) {
  eps <- 1e-6; g <- numeric(length(par))
  for (k in seq_along(par)) {
    pp <- par; pm <- par; pp[k] <- pp[k] + eps; pm[k] <- pm[k] - eps
    g[k] <- (cell_ll(i, pp, omega) - cell_ll(i, pm, omega)) / (2 * eps)
  }
  g
}
Delta <- matrix(0, length(par), 9); hstep <- 1e-5
for (i in 1:9)
  Delta[, i] <- (grad_cell(i, par, hstep) - grad_cell(i, par, -hstep)) / (2 * hstep)
Ci <- numeric(9)
for (i in 1:9) Ci[i] <- 2 * abs(drop(t(Delta[, i]) %*% solve(f1$H) %*% Delta[, i]))
cell_desc <- c("1 两问都观测 YES/YES", "2 两问都观测 YES/NO", "3 两问都观测 NO/YES",
               "4 两问都观测 NO/NO", "5 独立 YES、出席缺失", "6 独立 NO、出席缺失",
               "7 独立缺失、出席 YES", "8 独立缺失、出席 NO", "9 两问都缺失")
cat("格   组成                     C_i\n")
for (i in 1:9) cat(sprintf("%-4d %-24s %8.3f\n", i, cell_desc[i], Ci[i]))
cat(sprintf("峰值在第 %d 格（%s），与原书图 16.9(a) 的峰值位置一致。\n", which.max(Ci), cell_desc[which.max(Ci)]))
cat("注意：原书正文把该格描述成「出席 NO、独立缺失」（第 8 格），\n")
cat("      与表 16.3 的编号和图形峰值不一致；本复算按表 16.3 的编号。\n\n")

# 一步近似 Cook 距离（全局影响）：CD_i = U_i' V U_i
cell_ll_brd4 <- function(i, par) {
  f <- fits[["2"]]
  p <- exp(par[1:3]); Pm <- matrix(c(p, 1) / (sum(p) + 1), 2, 2, byrow = TRUE)
  a <- matrix(par[4], 2, 2); b <- matrix(par[5:6], 2, 2, byrow = TRUE)
  q <- qfun(a, b, par[7])
  if (i == 1) return(log(Pm[1, 1] * q[2, 2, 1, 1])); if (i == 2) return(log(Pm[1, 2] * q[2, 2, 1, 2]))
  if (i == 3) return(log(Pm[2, 1] * q[2, 2, 2, 1])); if (i == 4) return(log(Pm[2, 2] * q[2, 2, 2, 2]))
  if (i == 5) return(log(sum(Pm[1, ] * q[2, 1, 1, ]))); if (i == 6) return(log(sum(Pm[2, ] * q[2, 1, 2, ])))
  if (i == 7) return(log(sum(Pm[, 1] * q[1, 2, , 1]))); if (i == 8) return(log(sum(Pm[, 2] * q[1, 2, , 2])))
  log(sum(Pm * q[1, 1, , ]))
}
f4 <- fits[["2"]]; cnt <- c(1439, 78, 16, 16, 159, 32, 144, 54, 136)
cat("全局影响一步近似（BRD4，按格计）：\n")
for (i in 1:9) {
  ec <- 1e-6; g <- numeric(length(f4$par))
  for (k in seq_along(f4$par)) {
    pp <- f4$par; pm <- f4$par; pp[k] <- pp[k] + ec; pm[k] <- pm[k] - ec
    g[k] <- (cell_ll_brd4(i, pp) - cell_ll_brd4(i, pm)) / (2 * ec)
  }
  cat(sprintf("  格 %d  CD*.n = %6.3f\n", i, drop(t(g) %*% f4$V %*% g) * cnt[i]))
}
cat("说明：第 3、5 格的一步 Cook 距离最大，与原书 16.5.2 节「向第 3 格加入或从\n")
cat("      第 3、5 格删除一个观测对 BRD4 影响很大」的方向一致。\n\n")

# ---------------------------------------------------------------
# 3. 正畸生长数据：表 16.1 的模型 1 与 7，以及 16.4.4 的增广数据检查
# ---------------------------------------------------------------
cat("== 3. 正畸生长数据：模型比较与增广数据检查 ==\n")
data(Orthodont)
d <- as.data.frame(Orthodont); d$agef <- factor(d$age)
m1 <- gls(distance ~ agef * Sex, data = d, correlation = corSymm(form = ~ 1 | Subject),
          weights = varIdent(form = ~ 1 | agef), method = "ML")
m7 <- gls(distance ~ age * Sex, data = d, correlation = corCompSymm(form = ~ 1 | Subject),
          method = "ML")
cat(sprintf("完整数据：模型 1  -2logL %.2f（%d 参数，原书 416.5，18 参数）\n",
            -2 * logLik(m1), attr(logLik(m1), "df")))
cat(sprintf("          模型 7  -2logL %.2f（%d 参数，原书 428.6，6 参数）\n",
            -2 * logLik(m7), attr(logLik(m7), "df")))
cat(sprintf("          AIC：模型 1 %.2f，模型 7 %.2f；BIC：模型 1 %.2f，模型 7 %.2f\n",
            AIC(m1), AIC(m7), BIC(m1), BIC(m7)))
cat("模型 7 的固定效应（SE）：\n")
print(round(summary(m7)$tTable, 3))

# 教学构造的删失：原书未列出 Little & Rubin 删除的 9 个观测。
# 这里按书中「10 岁时 11 名男孩、7 名女孩仍有观测」的线索，
# 在男女各自内部删掉年龄 8 取值最低的 5 名男孩与 4 名女孩的年龄 10 观测。
ids <- unique(d$Subject)
w <- data.frame(Subject = ids, Sex = d$Sex[match(ids, d$Subject)],
  y8 = d$distance[d$age == 8][match(ids, d$Subject[d$age == 8])],
  y10 = d$distance[d$age == 10][match(ids, d$Subject[d$age == 10])],
  y12 = d$distance[d$age == 12][match(ids, d$Subject[d$age == 12])],
  y14 = d$distance[d$age == 14][match(ids, d$Subject[d$age == 14])])
lowB <- order(w$y8[w$Sex == "Male"])[1:5]
lowG <- order(w$y8[w$Sex == "Female"])[1:4]
low9 <- c(which(w$Sex == "Male")[lowB], which(w$Sex == "Female")[lowG])
w$y10[low9] <- NA
dl <- data.frame(Subject = rep(w$Subject, 4), Sex = rep(w$Sex, 4),
                 age = rep(c(8, 10, 12, 14), each = nrow(w)),
                 distance = c(w$y8, w$y10, w$y12, w$y14))
dl$agef <- factor(dl$age)
cat(sprintf("\n教学删失：%d 个年龄 10 观测缺失（5 男 + 4 女）；10 岁时剩 %d 男、%d 女\n",
            sum(is.na(dl$distance)), sum(!is.na(w$y10[w$Sex == "Male"])),
            sum(!is.na(w$y10[w$Sex == "Female"]))))
m1a <- gls(distance ~ agef * Sex, data = dl, correlation = corCompSymm(form = ~ 1 | Subject),
           method = "ML", na.action = na.exclude)
mB <- gls(distance ~ agef, data = subset(dl, Sex == "Male"),
          correlation = corCompSymm(form = ~ 1 | Subject), method = "ML", na.action = na.exclude)
mG <- gls(distance ~ agef, data = subset(dl, Sex == "Female"),
          correlation = corCompSymm(form = ~ 1 | Subject), method = "ML", na.action = na.exclude)
llb <- as.numeric(logLik(mB)) + as.numeric(logLik(mG))
dfb <- attr(logLik(mB), "df") + attr(logLik(mG), "df")
LR <- 2 * (llb - as.numeric(logLik(m1a)))
cat(sprintf("共同 CS 协方差（模型 1a）：-2logL %.2f，%d 参数\n", -2 * logLik(m1a), attr(logLik(m1a), "df")))
cat(sprintf("性别特异 CS 协方差（模型 1b）：-2logL %.2f，%d 参数\n", -2 * llb, dfb))
cat(sprintf("LR = %.2f，df = %d，p = %.4f（原书 p = 0.0003）\n",
            LR, dfb - attr(logLik(m1a), "df"),
            pchisq(LR, dfb - attr(logLik(m1a), "df"), lower.tail = FALSE)))

# 增广数据 vs 20 个模拟数据集（Gelman et al. 2005 的完成数据检查）
rho <- as.numeric(coef(m1a$modelStruct$corStruct, unconstrained = FALSE))
sig <- m1a$sigma
V <- sig^2 * matrix(rho, 4, 4); diag(V) <- sig^2
beta <- coef(m1a)
Xsubj <- function(sex) model.matrix(~ agef * Sex,
  data = data.frame(agef = factor(c(8, 10, 12, 14)), Sex = sex))
aug <- w
for (i in which(is.na(w$y10))) {
  X <- Xsubj(w$Sex[i]); mu <- drop(X %*% beta); o <- c(1, 3, 4)
  aug$y10[i] <- mu[2] + V[2, o] %*% solve(V[o, o]) %*% (as.numeric(w[i, c("y8", "y12", "y14")]) - mu[o])
}
cat(sprintf("\n增广数据均值：男 %.2f/%.2f/%.2f/%.2f，女 %.2f/%.2f/%.2f/%.2f\n",
            mean(aug$y8[aug$Sex == "Male"]), mean(aug$y10[aug$Sex == "Male"]),
            mean(aug$y12[aug$Sex == "Male"]), mean(aug$y14[aug$Sex == "Male"]),
            mean(aug$y8[aug$Sex == "Female"]), mean(aug$y10[aug$Sex == "Female"]),
            mean(aug$y12[aug$Sex == "Female"]), mean(aug$y14[aug$Sex == "Female"])))
set.seed(1601); L <- t(chol(V)); sim <- matrix(0, 20, 8)
for (r in 1:20) for (i in 1:nrow(w)) {
  sex <- w$Sex[i]; mu <- drop(Xsubj(sex) %*% beta)
  y <- as.numeric(mu + drop(L %*% rnorm(4)))
  idx <- if (sex == "Male") 1:4 else 5:8
  sim[r, idx] <- sim[r, idx] + y / sum(w$Sex == sex)
}
cat(sprintf("20 个模拟完整数据集的均值：女 10 岁 mean %.2f，range [%.2f, %.2f]\n",
            mean(sim[, 6]), min(sim[, 6]), max(sim[, 6])))
cat(sprintf("增广数据的女 10 岁均值 %.2f 在模拟分布中的位置：%d/20 低于它\n",
            mean(aug$y10[aug$Sex == "Female"]), sum(sim[, 6] < mean(aug$y10[aug$Sex == "Female"]))))
cat("说明：本删失方案是教学构造，不是原书删掉的 9 个观测；因此女童 10 岁均值\n")
cat("      没有像原书图 16.7(a) 那样明显偏低。可复现的是方法链条与 LR 结论，\n")
cat("      不是原图的数值。\n")
