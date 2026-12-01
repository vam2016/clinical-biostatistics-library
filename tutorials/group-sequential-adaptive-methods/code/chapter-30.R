# ============================================================
# 第 30 章  应答自适应治疗分配
# Jennison & Turnbull (2026), Chapter 30, 印刷页 551-562
# R 4.6.0, 2026-11-05
#
# 本脚本复算 / 教学模拟：
#   1. 目标分配比 w(theta)=a^{theta/(2 delta)} 与目标样本量；
#   2. 五阶段 RAR 设计：延迟一组 vs 即时应答，
#      分层分析、按 (30.12) 逐组分配；
#   3. 若允许分配依赖 W_{k-1}，两阶段设计 I 类错误如何膨胀；
#   4. 不同 a 值下 ITN 与 ASN 的权衡。
#
# 设定：sigma^2 取使固定样本 100 例/组在 delta=1 时
# 达到 alpha=0.025（单侧）与功效 0.9；I_f=10.5074，
# I_5=I_f（无提前停止的 RAR 设计），五等分信息。
# 所有随机模拟固定种子 20261105。
# ============================================================

set.seed(20261105)

alpha <- 0.025
delta <- 1
If <- (qnorm(1 - alpha) + qnorm(0.9))^2   # 10.5074
I5 <- If
K <- 5
sig2 <- 100 / (2 * If)                     # 4.7585，使 100 例/组对应 I_f
dI <- I5 / K
s2dI <- sig2 * dI

wfun <- function(theta, a = 4) a^(theta / (2 * delta))

# ------------------------------------------------------------
# 1. 目标分配：n_A/n_B = w(theta)，且满足信息 I5
#    n_A = sig2 I5 (r+1), n_B = sig2 I5 (1+1/r)
# ------------------------------------------------------------
theta_grid <- seq(-0.5, 2, by = 0.1)
target <- data.frame(
  theta = theta_grid,
  ratio = wfun(theta_grid),
  nA = sig2 * I5 * (wfun(theta_grid) + 1),
  nB = sig2 * I5 * (1 + 1 / wfun(theta_grid))
)
target$avg <- (target$nA + target$nB) / 2

cat("== 目标分配（a=4, delta=1, I5=I_f）==\n")
print(target[target$theta %in% c(-0.5, 0, 0.5, 1, 1.5, 2), ], row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 2. 五阶段 RAR 模拟
#    delay=TRUE：第 k 次分析只有第 1,...,k-1 组应答；
#                 第 1、2 组等分配，第 3 组起用 theta hat。
#    delay=FALSE：即时应答，第 2 组起即可调整。
#    每组按 (30.12) 的增量信息 dI 分配：
#      m_Ak = sig2 dI (r+1), m_Bk = sig2 dI (1+1/r)
# ------------------------------------------------------------
sim_rar <- function(theta, B = 2e5, a = 4, delay = TRUE) {
  m1 <- 2 * s2dI
  d1 <- rnorm(B, theta, sqrt(2 * sig2 / m1))
  v1 <- 2 * sig2 / m1

  if (delay) {
    m2 <- 2 * s2dI
    d2 <- rnorm(B, theta, sqrt(2 * sig2 / m2))
    v2 <- 2 * sig2 / m2

    r3 <- wfun(d1, a)
    mA3 <- s2dI * (r3 + 1); mB3 <- s2dI * (1 + 1 / r3)
    d3 <- rnorm(B, theta, sqrt(sig2 / mA3 + sig2 / mB3))
    v3 <- sig2 / mA3 + sig2 / mB3

    th3 <- (d1 / v1 + d2 / v2) / (1 / v1 + 1 / v2)
    r4 <- wfun(th3, a)
    mA4 <- s2dI * (r4 + 1); mB4 <- s2dI * (1 + 1 / r4)
    d4 <- rnorm(B, theta, sqrt(sig2 / mA4 + sig2 / mB4))
    v4 <- sig2 / mA4 + sig2 / mB4

    th4 <- (d1 / v1 + d2 / v2 + d3 / v3) / (1 / v1 + 1 / v2 + 1 / v3)
    r5 <- wfun(th4, a)
    mA5 <- s2dI * (r5 + 1); mB5 <- s2dI * (1 + 1 / r5)

    nA <- m1 + m2 + mA3 + mA4 + mA5
    nB <- m1 + m2 + mB3 + mB4 + mB5
  } else {
    r2 <- wfun(d1, a)
    m2A <- s2dI * (r2 + 1); m2B <- s2dI * (1 + 1 / r2)
    d2 <- rnorm(B, theta, sqrt(sig2 / m2A + sig2 / m2B))
    v2 <- sig2 / m2A + sig2 / m2B

    r3 <- wfun(d1, a)
    mA3 <- s2dI * (r3 + 1); mB3 <- s2dI * (1 + 1 / r3)
    d3 <- rnorm(B, theta, sqrt(sig2 / mA3 + sig2 / mB3))
    v3 <- sig2 / mA3 + sig2 / mB3

    th3 <- (d1 / v1 + d2 / v2) / (1 / v1 + 1 / v2)
    r4 <- wfun(th3, a)
    mA4 <- s2dI * (r4 + 1); mB4 <- s2dI * (1 + 1 / r4)
    d4 <- rnorm(B, theta, sqrt(sig2 / mA4 + sig2 / mB4))
    v4 <- sig2 / mA4 + sig2 / mB4

    th4 <- (d1 / v1 + d2 / v2 + d3 / v3) / (1 / v1 + 1 / v2 + 1 / v3)
    r5 <- wfun(th4, a)
    mA5 <- s2dI * (r5 + 1); mB5 <- s2dI * (1 + 1 / r5)

    nA <- m1 + m2A + mA3 + mA4 + mA5
    nB <- m1 + m2B + mB3 + mB4 + mB5
  }

  itn <- if (theta > 1e-12) nB else if (theta < -1e-12) nA else 0 * nA
  c(ENA = mean(nA), ENB = mean(nB), ASN = mean(nA + nB),
    EITN = mean(itn), Eavg = mean((nA + nB) / 2))
}

cat("\n== RAR 模拟（每格 20 万次）==\n")
rar <- data.frame(theta = theta_grid)
for (v in c("delay", "immediate")) {
  res <- t(vapply(theta_grid, function(th) {
    sim_rar(th, a = 4, delay = (v == "delay"))
  }, numeric(5)))
  rar[[paste0(v, "_ENA")]] <- res[, "ENA"]
  rar[[paste0(v, "_ENB")]] <- res[, "ENB"]
  rar[[paste0(v, "_ASN")]] <- res[, "ASN"]
  rar[[paste0(v, "_EITN")]] <- res[, "EITN"]
}
print(rar[rar$theta %in% c(-0.5, 0, 0.5, 1, 1.5, 2), ], row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 3. 若分配依赖 W_{k-1}：两阶段反例
#    第 1 阶段 n_A1=n_B1=20，sigma^2=1，theta=0。
#    第 2 阶段在 (n_A2,n_B2)=(10,60) 与 (60,10) 之间选择：
#      若 W_1>0 取 (10,60)，否则取 (60,10)。
#    两种分配的累计信息相同，但 W_1 的系数符号相反，
#    于是 S_2-S_1 被系统性地推高。
# ------------------------------------------------------------
sim_w_dependent <- function(B = 1e6, n1 = 20, a2 = 10, b2 = 60) {
  xbarA1 <- rnorm(B, 0, 1 / sqrt(n1))
  xbarB1 <- rnorm(B, 0, 1 / sqrt(n1))
  xA2 <- rnorm(B, 0, 1 / sqrt(a2))
  xB2 <- rnorm(B, 0, 1 / sqrt(b2))
  W1 <- n1 * (xbarA1 + xbarB1)

  # 有效规则：始终 (a2,b2)
  cumA <- (n1 * xbarA1 + a2 * xA2) / (n1 + a2)
  cumB <- (n1 * xbarB1 + b2 * xB2) / (n1 + b2)
  I2 <- 1 / (1 / (n1 + a2) + 1 / (n1 + b2))
  Zvalid <- (cumA - cumB) * sqrt(I2)

  # 违规规则：按 W1 的符号交换分配
  swap <- W1 <= 0
  a2i <- ifelse(swap, b2, a2)
  b2i <- ifelse(swap, a2, b2)
  xA2i <- rnorm(B, 0, 1 / sqrt(a2i))
  xB2i <- rnorm(B, 0, 1 / sqrt(b2i))
  cumAi <- (n1 * xbarA1 + a2i * xA2i) / (n1 + a2i)
  cumBi <- (n1 * xbarB1 + b2i * xB2i) / (n1 + b2i)
  I2i <- 1 / (1 / (n1 + a2i) + 1 / (n1 + b2i))
  Zinvalid <- (cumAi - cumBi) * sqrt(I2i)

  list(valid = Zvalid, invalid = Zinvalid)
}
inv <- sim_w_dependent()
cat("\n== W 依赖分配的两阶段反例 ==\n")
cat(sprintf("有效规则：I 类 %.5f，均值 %.5f\n", mean(inv$valid >= 1.96), mean(inv$valid)))
cat(sprintf("违规规则：I 类 %.5f，均值 %.5f\n", mean(inv$invalid >= 1.96), mean(inv$invalid)))
cat(sprintf("均值差：%.5f\n", mean(inv$invalid - inv$valid)))

# 直方图数据（用于图 30.4）
br <- seq(floor(min(c(inv$valid, inv$invalid))) - 0.2,
          ceiling(max(c(inv$valid, inv$invalid))) + 0.2, by = 0.2)
h_valid <- hist(inv$valid, breaks = br, plot = FALSE)$density
h_invalid <- hist(inv$invalid, breaks = br, plot = FALSE)$density
mid <- (br[-1] + br[-length(br)]) / 2

# ------------------------------------------------------------
# 4. 不同 a 的 ITN-ASN 权衡（theta=0.5 与 1.0）
# ------------------------------------------------------------
a_grid <- c(1, 2, 4, 8)
trade <- data.frame()
for (aa in a_grid) {
  for (th in c(0.5, 1.0)) {
    r <- sim_rar(th, B = 1e5, a = aa, delay = TRUE)
    trade <- rbind(trade, data.frame(a = aa, theta = th,
                                     ENA = r["ENA"], ENB = r["ENB"],
                                     ASN = r["ASN"], EITN = r["EITN"]))
  }
}
cat("\n== a 的权衡 ==\n")
print(trade, row.names = FALSE, digits = 3)

# ------------------------------------------------------------
# 5. 导出
# ------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
write.csv(target, "data/ch30-target.csv", row.names = FALSE)
write.csv(rar, "data/ch30-rar.csv", row.names = FALSE)
write.csv(trade, "data/ch30-trade.csv", row.names = FALSE)
write.csv(data.frame(z = mid, valid = h_valid, invalid = h_invalid),
          "data/ch30-wdependent.csv", row.names = FALSE)

json_target <- list(
  theta = target$theta, ratio = target$ratio,
  nA = target$nA, nB = target$nB
)
json_rar <- list(
  theta = rar$theta,
  delay = list(ENA = rar$delay_ENA, ENB = rar$delay_ENB,
               ASN = rar$delay_ASN, EITN = rar$delay_EITN),
  immediate = list(ENA = rar$immediate_ENA, ENB = rar$immediate_ENB,
                   ASN = rar$immediate_ASN, EITN = rar$immediate_EITN)
)
json_w <- list(
  z = mid, valid = h_valid, invalid = h_invalid,
  typeI = c(valid = mean(inv$valid >= 1.96), invalid = mean(inv$invalid >= 1.96)),
  meanZ = c(valid = mean(inv$valid), invalid = mean(inv$invalid))
)
json_trade <- list(
  a = trade$a, theta = trade$theta, ENA = trade$ENA,
  ENB = trade$ENB, ASN = trade$ASN, EITN = trade$EITN
)

js <- c(
  "/* 由 code/chapter-30.R 生成；2026-11-05；教学模拟，非原书数据 */",
  "window.CH30 = {",
  "  alpha: 0.025, delta: 1, If: 10.5074,",
  sprintf("  target: %s,", jsonlite::toJSON(json_target, auto_unbox = TRUE, digits = 6)),
  sprintf("  rar: %s,", jsonlite::toJSON(json_rar, auto_unbox = TRUE, digits = 6)),
  sprintf("  wdependent: %s,", jsonlite::toJSON(json_w, auto_unbox = TRUE, digits = 6)),
  sprintf("  trade: %s", jsonlite::toJSON(json_trade, auto_unbox = TRUE, digits = 6)),
  "};"
)
writeLines(js, "assets/ch30-data.js")

cat("\n已写出 data/ch30-target.csv、ch30-rar.csv、ch30-trade.csv、ch30-wdependent.csv 与 assets/ch30-data.js\n")
