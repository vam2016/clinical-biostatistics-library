# 第 23 章　运用估计目标框架应对临床试验中断
# 复算：
#   1. 策略分解：治疗策略 / 假设策略 / 完成者分析
#   2. 模拟验证 1 的三条线（含选择偏倚）
#   3. 伴发事件率相等时，治疗策略分析为什么保护零假设
#   4. 人群漂移：入组构成变化带来的偏倚
#   5. 竞争风险：COVID 死亡占比把总生存 HR 拉向 1
#   6. 信息性删失与 IPCW
#   7. 漏服阈值：把一个伴发事件拆成两个
#   8. 缺失比例：偏倚、方差，以及为什么没有阈值
# 使用 base R + survival。运行环境：R 4.6.0 (2026-04-24)。
suppressPackageStartupMessages(library(survival))

# ---------------------------------------------------------------
# 1. 三个估计目标的代数
#    两类伴发事件：
#      操作性（O）：中心关停、出行限制、无法到访   → 比例 piO，效应 dO
#      健康状态（H）：COVID 感染、因 COVID 停药     → 比例 piH，效应 dH
#    加法模型下：
#      不调整（全治疗策略） theta_TP = tau + piO*dO + piH*dH
#      估计目标 1/2（操作性用假设、健康用治疗策略）
#                           theta_E12 = tau + piH*dH
#      估计目标 3（全部用假设） theta_E3 = tau
#    tau 为「无伴发事件」时的治疗效应（直接效应）
# ---------------------------------------------------------------
cat("== 1. 三个估计目标的代数 ==\n")
tau <- 0.30; piO <- 0.25; piH <- 0.10; dO <- -0.20; dH <- -0.30

thetaTP  <- function(tau, piO, piH, dO, dH) tau + piO * dO + piH * dH
thetaE12 <- function(tau, piH, dH) tau + piH * dH
thetaE3  <- function(tau) tau

cat(sprintf("默认：tau=%.2f, piO=%.2f (dO=%+.2f), piH=%.2f (dH=%+.2f)\n",
            tau, piO, dO, piH, dH))
cat(sprintf("  全治疗策略        = %.4f\n", thetaTP(tau, piO, piH, dO, dH)))
cat(sprintf("  估计目标 1/2      = %.4f\n", thetaE12(tau, piH, dH)))
cat(sprintf("  估计目标 3        = %.4f\n", thetaE3(tau)))
cat(sprintf("  1/2 与 3 的差     = %+.4f  (= piH*dH)\n", thetaE12(tau, piH, dH) - thetaE3(tau)))
cat(sprintf("  全治疗策略与 1/2  = %+.4f  (= piO*dO)\n", thetaTP(tau, piO, piH, dO, dH) - thetaE12(tau, piH, dH)))

cat("\n只动操作性伴发事件比例 piO（piH 固定 0.10）：\n")
cat(sprintf("%6s %12s %12s %12s\n", "piO", "全治疗策略", "估计目标1/2", "估计目标3"))
for (p in seq(0, 0.6, by = 0.1)) {
  cat(sprintf("%6.2f %12.4f %12.4f %12.4f\n", p,
              thetaTP(tau, p, piH, dO, dH), thetaE12(tau, piH, dH), thetaE3(tau)))
}
cat("（piO 只推动「全治疗策略」那一行；两个假设型估计目标纹丝不动。）\n")

cat("\n只动健康状态伴发事件比例 piH（piO 固定 0.25）：\n")
cat(sprintf("%6s %12s %12s %12s\n", "piH", "全治疗策略", "估计目标1/2", "估计目标3"))
for (p in seq(0, 0.4, by = 0.1)) {
  cat(sprintf("%6.2f %12.4f %12.4f %12.4f\n", p,
              thetaTP(tau, piO, p, dO, dH), thetaE12(tau, p, dH), thetaE3(tau)))
}
cat("（piH 同时推动前两行；只有估计目标 3 不动——因为它把健康事件也假设掉了。）\n")
cat("（这就是三个估计目标的全部差别：谁被假设掉、人群是谁。）\n")

# ---------------------------------------------------------------
# 2. 模拟验证 1
#    U ~ N(0,1)；伴发事件 = 1{U > qnorm(1-p_A)}，故 P(ICE|A=a) = p_a
#    Y = tau*A + delta*ICE + gamma*U + eps
#    完成者均值含选择项 gamma*E[U | U <= qnorm(1-p_a)]
# ---------------------------------------------------------------
cat("\n== 2. 模拟验证：三条线与解析式 ==\n")
p0 <- 0.30; dp <- 0.10; tau <- 0.20; delta <- 0.20; dhat <- 0.10; gamma <- 0.50
oneRep <- function(seed, N = 400000) {
  set.seed(seed)
  A <- rbinom(N, 1, 0.5)
  pA <- ifelse(A == 1, p0 - dp, p0)
  U <- rnorm(N)
  ICE <- as.integer(U > qnorm(1 - pA))
  Y <- tau * A + delta * ICE + gamma * U + rnorm(N)
  c(TP  = mean(Y[A == 1]) - mean(Y[A == 0]),
    IMP = mean((Y - dhat * ICE)[A == 1]) - mean((Y - dhat * ICE)[A == 0]),
    CC  = mean(Y[A == 1 & ICE == 0]) - mean(Y[A == 0 & ICE == 0]))
}
R <- 8
res <- sapply(20261101:(20261101 + R - 1), oneRep)

eU <- function(p) -dnorm(qnorm(1 - p)) / (1 - p)   # E[U | U <= qnorm(1-p)]，即 E[U | ICE=0]
predTP  <- tau + delta * ((p0 - dp) - p0)
predIMP <- tau + (delta - dhat) * ((p0 - dp) - p0)
predCC  <- tau + gamma * (eU(p0 - dp) - eU(p0))

cat(sprintf("参数：p0=%.2f, 治疗使伴发事件率降低 %.2f, tau=%.2f, delta=%.2f, delta_hat=%.2f, gamma=%.2f\n",
            p0, dp, tau, delta, dhat, gamma))
cat(sprintf("%12s %10s %10s %10s %10s\n", "", "模拟均值", "模拟SD", "解析", "差"))
for (k in 1:3) {
  nm <- c("治疗策略", "填补(dhat)", "完成者")[k]
  pred <- c(predTP, predIMP, predCC)[k]
  cat(sprintf("%12s %10.4f %10.4f %10.4f %+10.4f\n",
              nm, mean(res[k, ]), sd(res[k, ]), pred, mean(res[k, ]) - pred))
}
cat(sprintf("（每组 %d 次重复、每次 N = 400000。假设策略真值 tau = %.4f。）\n", R, tau))
cat("（治疗策略估的是 tau + delta*(p1-p0)；填补估的是 tau + (delta-dhat)*(p1-p0)；\n")
cat("  完成者分析在伴发事件者被剔除后，两臂的条件分布不同：\n")
cat("  治疗组伴发事件率低，留下的高 U（预后差）者更多，\n")
cat("  完成者均值差 = tau + gamma*(E[U|无ICE,1]-E[U|无ICE,0])，第二项是选择偏倚。\n")
cat("  注意它不含 delta 项——完成者分析把伴发事件整个丢掉了，不是处理掉了。）\n")

# ---------------------------------------------------------------
# 3. 伴发事件率相等时，治疗策略分析保护零假设
#    真值 tau = 0（无直接效应）；检验 Y 的臂间差
#    dp = 0 时三条路都回到 0；dp > 0 时治疗策略拒绝率上升
#    —— 这不是 I 类错误膨胀，而是「治疗策略估计目标本身不为零」
#    为了隔离机制，Y 里不放 U 的选择项：Y = delta*ICE + eps
# ---------------------------------------------------------------
cat("\n== 3. 伴发事件率相等与零假设 ==\n")
rejRate <- function(dp, N = 2000, B = 3000, delta = 0.50, seed = 20261102) {
  set.seed(seed)
  rejTP <- rejIMP <- rejCC <- 0
  for (b in seq_len(B)) {
    A <- rbinom(N, 1, 0.5)
    pA <- ifelse(A == 1, 0.30 - dp, 0.30)
    U <- rnorm(N)
    ICE <- as.integer(U > qnorm(1 - pA))
    Y <- delta * ICE + rnorm(N)            # 无选择项：完成者分析只受 ICE 比例影响
    rejTP  <- rejTP  + (t.test(Y ~ A)$p.value < 0.05)
    Yi <- Y - delta * ICE
    rejIMP <- rejIMP + (t.test(Yi ~ A)$p.value < 0.05)
    Yc <- Y[A == 1 & ICE == 0]; Yc0 <- Y[A == 0 & ICE == 0]
    rejCC  <- rejCC  + (t.test(Yc, Yc0)$p.value < 0.05)
  }
  c(TP = rejTP / B, IMP = rejIMP / B, CC = rejCC / B)
}
cat(sprintf("%6s %10s %10s %10s\n", "dp", "治疗策略", "正确填补", "完成者"))
for (dp in c(0, 0.05, 0.10, 0.20)) {
  r <- rejRate(dp)
  cat(sprintf("%6.2f %10.4f %10.4f %10.4f\n", dp, r[1], r[2], r[3]))
}
cat("（真值：直接效应 tau = 0。dp = 0 时三者都约 5%；\n")
cat("  dp > 0 时治疗策略的拒绝率上升——因为治疗策略估计目标 = delta*dp 不再为零，\n")
cat("  这不是 I 类错误膨胀，而是「治疗策略问题本身」的答案不为零。\n")
cat("  完成者分析在三行里都守在 5% 附近：Y 不含 U 项时，剔除 ICE=1 者不改变剩余者的分布，\n")
cat("  所以它守住的也是一个真实为零的对比——只是那个对比不是治疗策略问题。\n")
cat("  正确填补（减去 delta*ICE）始终守住 5%，且回答的是 tau = 0。\n")
cat("  三种分析的差别，是「它们各自回答哪个问题」，不是「哪个更保守」。）\n")

# ---------------------------------------------------------------
# 4. 人群漂移
#    目标人群：重症占 w，效应 tau1；轻症占 1-w，效应 tau0
#    疫情使轻症入组减少比例 r，入组构成变为 w' = w / (w + (1-r)(1-w))
#    偏倚 = (w' - w) * (tau1 - tau0)
# ---------------------------------------------------------------
cat("\n== 4. 人群漂移 ==\n")
w <- 0.40; tau1 <- 0.50; tau0 <- 0.20
cat(sprintf("目标人群：重症占 %.0f%%，效应 %.2f；轻症效应 %.2f；目标效应 %.4f\n",
            100 * w, tau1, tau0, w * tau1 + (1 - w) * tau0))
cat(sprintf("%6s %10s %12s %10s\n", "r", "入组重症占比", "试验估计", "偏倚"))
for (r in c(0, 0.2, 0.4, 0.5, 0.6, 0.8)) {
  wp <- w / (w + (1 - r) * (1 - w))
  est <- wp * tau1 + (1 - wp) * tau0
  cat(sprintf("%6.1f %10.4f %12.4f %+10.4f\n", r, wp, est,
              est - (w * tau1 + (1 - w) * tau0)))
}
cat("（入组的轻症越少，试验估计越靠近重症效应；这是人群要素变了，不是缺失数据问题。）\n")

# ---------------------------------------------------------------
# 5. 竞争风险：COVID 死亡占比把总生存 HR 拉向 1
#    死因 1：癌症死亡，风险 lam1 * exp(b1*A)
#    死因 2：COVID 死亡，风险 lam2 * exp(b2*A)
#    两臂生存均为指数，风险成比例，Cox HR = (lam1*e^b1 + lam2*e^b2) / (lam1 + lam2)
#    = w*HR1 + (1-w)*HR2，w = lam1/(lam1+lam2)
# ---------------------------------------------------------------
cat("\n== 5. 竞争风险：总生存 HR 是两因 HR 的加权平均 ==\n")
HR1 <- 0.70; HR2 <- 1.00; lam1 <- 0.06
cat(sprintf("HR1=%.2f（癌症死亡），HR2=%.2f（COVID 死亡）\n", HR1, HR2))
cat(sprintf("%8s %10s %12s %10s\n", "lam2", "w", "解析 HR_OS", "模拟 HR_OS"))
for (lam2 in c(0, 0.01, 0.02, 0.04, 0.08, 0.20)) {
  ww <- lam1 / (lam1 + lam2)
  hr <- ww * HR1 + (1 - ww) * HR2
  # 模拟核对（lam2 = 0 时 T2 取 Inf）
  set.seed(20261103)
  N <- 200000
  A <- rbinom(N, 1, 0.5)
  T1 <- rexp(N, lam1 * HR1^A)
  T2 <- if (lam2 == 0) rep(Inf, N) else rexp(N, lam2 * HR2^A)
  T <- pmin(T1, T2)
  d <- data.frame(T = T, A = A)
  hrSim <- exp(unname(coef(coxph(Surv(T, rep(1, N)) ~ A, data = d))["A"]))
  cat(sprintf("%8.2f %10.4f %12.4f %10.4f\n", lam2, ww, hr, hrSim))
}
cat("（COVID 死亡占比越高，总生存 HR 越靠近 1；\n")
cat("  若在 COVID 死亡处删失，得到的是癌症死亡的风险比 HR1 = 0.70，不随占比变化。）\n")

# 删失核对：在 COVID 死亡处删失
cat("\n在 COVID 死亡处删失（假设策略）：\n")
for (lam2 in c(0.01, 0.04, 0.20)) {
  set.seed(20261104)
  N <- 200000
  A <- rbinom(N, 1, 0.5)
  T1 <- rexp(N, lam1 * HR1^A)
  T2 <- rexp(N, lam2 * HR2^A)
  ev <- as.integer(T1 <= T2)
  hrC <- exp(unname(coef(coxph(Surv(pmin(T1, T2), ev) ~ A))["A"]))
  cat(sprintf("  lam2=%.2f -> Cox HR = %.4f\n", lam2, hrC))
}
cat("（删失后回到 0.70：删失掉的是另一个死因，不是信息性删失。）\n")

# ---------------------------------------------------------------
# 6. 信息性删失与 IPCW
#    U 为预后分层（1 或 2，P(U=2)=0.3），死亡风险 lam*U*exp(beta*A)
#    换药时间 P ~ Exp(nu * U^gamma_A)，gamma_1 = 2, gamma_0 = 1：
#    试验组里高危者更早换药 → 删失与预后相关，且两臂不同
#    两个目标：
#      条件 HR exp(beta)（按 U 分层）
#      边际 HR（U 混合后，Cox 极限）
#    关键：Cox 的权重必须用 G(t)，不是 G(T)
# ---------------------------------------------------------------
cat("\n== 6. 信息性删失与 IPCW ==\n")
set.seed(20261112)
N <- 400000
beta <- log(0.70); lam <- 0.05; nu <- 0.02
A <- rbinom(N, 1, 0.5)
U <- ifelse(runif(N) < 0.3, 2, 1)
Td <- rexp(N, lam * U * exp(beta * A))
gam <- ifelse(A == 1, 2, 1)
P <- rexp(N, nu * U^gam)
Tobs <- pmin(Td, P); ev <- as.integer(Td <= P)
Gt <- function(t, a, u) exp(-nu * u^ifelse(a == 1, 2, 1) * t)

# 边际 HR 的真值：同一机制、不做任何删失
set.seed(20261113)
A2 <- rbinom(N, 1, 0.5); U2 <- ifelse(runif(N) < 0.3, 2, 1)
T2 <- rexp(N, lam * U2 * exp(beta * A2))
hrMarg <- exp(unname(coef(coxph(Surv(T2, rep(1, N)) ~ A2))["A2"]))

cat(sprintf("删失比例 %.3f；条件 HR = %.4f；边际 HR = %.4f\n",
            mean(ev == 0), exp(beta), hrMarg))
cat(sprintf("  不分层 Cox（未加权）      HR = %.4f  ← 两个目标都不对\n",
            exp(unname(coef(coxph(Surv(Tobs, ev) ~ A))["A"]))))
cat(sprintf("  按 U 分层 Cox（未加权）   HR = %.4f  ← 条件 HR\n",
            exp(unname(coef(coxph(Surv(Tobs, ev) ~ A + strata(U)))["A"]))))

# 错误做法：用终点时刻的 G(Tobs) 作固定权重
d <- data.frame(Tobs = Tobs, ev = ev, A = A, U = U)
d$wFix <- 1 / Gt(Tobs, A, U)
cat(sprintf("  IPCW 固定权重 1/G(T)      HR = %.4f  ← 偏，权重不随时间更新\n",
            exp(unname(coef(coxph(Surv(Tobs, ev) ~ A, data = d, weights = wFix))["A"]))))

# 正确做法：时变权重 1/G(t)
br <- unique(quantile(Tobs, seq(0.001, 0.995, length.out = 60)))
sp <- survSplit(Surv(Tobs, ev) ~ ., data = d[, c("Tobs", "ev", "A", "U")],
                cut = br, episode = "ep")
sp <- sp[sp$Tobs > sp$ep, ]
sp$w <- 1 / Gt(sp$ep, sp$A, sp$U)
cat(sprintf("  IPCW 时变权重，不分层     HR = %.4f  ← 边际 HR\n",
            exp(unname(coef(coxph(Surv(ep, Tobs, ev) ~ A, data = sp, weights = w))["A"]))))
cat("（未加权 Cox 同时受两件事影响：U 的不可合并性 + 两臂不同的信息性删失。\n")
cat("  按 U 分层（未加权）恢复条件 HR；时变 IPCW 不分层恢复边际 HR。\n")
cat("  用 G(T) 作固定权重是常见错误：Cox 的风险集在时刻 t，权重必须是 1/G(t)。\n")
cat("  边际 HR 与无删失数据的 0.7166 相差约 2%，不是偏倚：边际 HR 在非比例风险下\n")
cat("  本身随观察窗变化。同一机制、行政删失在不同时点截断：\n")
for (tm in c(5, 10, 15, 25)) {
  T1 <- pmin(Td, tm); e1 <- as.integer(Td <= tm)
  cat(sprintf("    观察至 t=%2d：边际 Cox HR = %.4f\n", tm,
              exp(unname(coef(coxph(Surv(T1, e1) ~ A))["A"]))))
}
cat("  这正是第 20 讲说的「边际 HR 不是单一常数」。）\n")

# ---------------------------------------------------------------
# 7. 漏服阈值
#    D ~ Poisson(lam_a)；每漏服一剂使结局变化 delta
#    D <= k 用治疗策略（计入 delta*D），D > k 用假设策略（不计）
#    theta(k) = dmu + delta * ( lam1*P(D1<=k-1) - lam0*P(D0<=k-1) )
# ---------------------------------------------------------------
cat("\n== 7. 漏服阈值：把一个伴发事件拆成两个 ==\n")
thetaK <- function(k, dmu, delta, lam1, lam0) {
  dmu + delta * (lam1 * ppois(k - 1, lam1) - lam0 * ppois(k - 1, lam0))
}
dmu <- -0.30; delta <- 0.10; lam1 <- 1.0; lam0 <- 2.0
cat(sprintf("dmu=%.2f, delta=%.2f, lam1=%.1f, lam0=%.1f\n", dmu, delta, lam1, lam0))
cat(sprintf("k=0（全部假设策略）  theta = %.4f\n", thetaK(0, dmu, delta, lam1, lam0)))
for (k in 1:6) {
  cat(sprintf("k=%d                  theta = %.4f\n", k, thetaK(k, dmu, delta, lam1, lam0)))
}
cat(sprintf("k=Inf（全部治疗策略） theta = %.4f\n", dmu + delta * (lam1 - lam0)))
cat("（theta(k) 不是从一端到另一端的单调插值：\n")
cat("  小 k 时试验组漏服人数更多，计入的损害更多，估计先靠近零；\n")
cat("  k 增大后对照组的长尾占优，估计越过起点。阈值改变了问题本身。）\n")

# ---------------------------------------------------------------
# 8. 缺失比例：偏倚、方差与「没有阈值」
#    假设策略下填补：每个被填补者带 bias delta；总偏倚 = pi*delta
#    方差膨胀近似 1/(1-pi)
# ---------------------------------------------------------------
cat("\n== 8. 缺失比例与假设敏感度 ==\n")
cat(sprintf("%6s %12s %12s %12s\n", "pi", "偏倚(delta=.1)", "偏倚(delta=.2)", "SE 膨胀"))
for (pi in c(0.05, 0.10, 0.20, 0.30, 0.40, 0.50)) {
  cat(sprintf("%6.2f %12.3f %12.3f %12.3f\n", pi, pi * 0.1, pi * 0.2, 1 / sqrt(1 - pi)))
}
cat("（偏倚项取决于你信不信那个 delta，方差项只取决于 pi。\n")
cat("  所以不存在一个「超过就失效」的 pi 阈值：阈值随 delta 变。）\n")

# ---------------------------------------------------------------
# 9. 缺失比例相同、缺失机制不同
#    Y ~ N(0,1)，两臂真值相同（真差 0）
#    观测概率 logit P(obs|Y,A) = a_A + b_A * Y
#    对照组 b_0 = 0（完全随机缺失），试验组 b_1 = b
#    两臂的 a 都调成「边际观测率 = 80%」——缺失比例完全相同
#    偏倚 = E[Y|obs,1] - E[Y|obs,0]
# ---------------------------------------------------------------
cat("\n== 9. 缺失比例相同、缺失机制不同 ==\n")
obsMean <- function(a, b) {
  num <- integrate(function(y) y * plogis(a + b * y) * dnorm(y), -8, 8, rel.tol = 1e-10)$value
  den <- integrate(function(y) plogis(a + b * y) * dnorm(y), -8, 8, rel.tol = 1e-10)$value
  num / den
}
rateOf <- function(a, b) {
  integrate(function(y) plogis(a + b * y) * dnorm(y), -8, 8, rel.tol = 1e-10)$value
}
solveA <- function(b, target = 0.80) {
  uniroot(function(a) rateOf(a, b) - target, c(-12, 12), tol = 1e-10)$root
}
cat(sprintf("两臂边际观测率都固定为 80%%；对照组 b_0 = 0\n"))
cat(sprintf("%8s %10s %10s %10s\n", "b_1", "a_1", "观测率", "偏倚"))
for (b in c(0, 0.5, 1.0, 1.5, 2.0, 3.0)) {
  a1 <- solveA(b)
  cat(sprintf("%8.1f %10.4f %10.4f %+10.4f\n", b, a1, rateOf(a1, b),
              obsMean(a1, b) - obsMean(solveA(0), 0)))
}
cat("（缺失比例一模一样，偏倚从 0 长到 0.30 个标准差。\n")
cat("  「缺失 20%，还在可接受范围」这句话没有信息量——要看的是缺失与结局的关系。）\n")
