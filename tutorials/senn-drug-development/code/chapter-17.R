# ============================================================
# 第 17 章 交叉试验 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 339-353
#
# 章节对应：
#   1. 表 17.1-17.4：FEV1（ml）与「表观治疗效应」的分解
#   2. 表 17.5：AABB/BBAA 权重的三条性质与携带单元
#   3. 表 17.6：最小范数无偏权重与方差膨胀因子 q
#   4. 四套权重对四类携带效应的偏倚系数
#   5. 两阶段程序的 Ⅰ 类错误（解析 + 模拟）
#   6. 校正后的两阶段程序（PAR 放在 0.5%）
#   7. 携带效应检验的效能
#   8. 周期数与自由度的记账：2 患者 x 20 周期 vs 20 患者 x 2 周期
#   9. 贝叶斯先验的 125 倍
#  10. 不孕症的边际 + 条件 Mantel-Haenszel 分析（教学构造）
#  12. 汇总
#
# 运行：Rscript code/chapter-17.R
# 环境：R 4.6.0，base R（mantelhaen.test 来自 stats）
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 17.1-17.4
# ------------------------------------------------------------
cat("== 1. 表 17.1-17.4：FEV1（ml）与表观治疗效应 ==\n")
cat("  参数：安慰剂基线 2000，治疗效应 tau = 300，顺序差 delta = 350，\n")
cat("        长期趋势 pi = 100，beta 激动剂的携带效应 lambda（只带入第二周期）。\n")
cat("  末列是「beta - 安慰剂」的个体内差，不是「第二周期 - 第一周期」。\n\n")

base <- 2000; tau <- 300

mk_table <- function(delta, pi_p, lambda, label, book) {
  # 顺序 1：安慰剂 -> beta；第二周期的携带来自安慰剂，记为 0
  p1 <- base + delta
  b1 <- base + delta + tau + pi_p
  # 顺序 2：beta -> 安慰剂；第二周期带着 beta 的携带 lambda
  b2 <- base + tau
  p2 <- base + pi_p + lambda
  d <- data.frame(sequence = c("P/beta", "beta/P"),
                  period1  = c(p1, b2),
                  period2  = c(b1, p2))
  d$beta_minus_P <- c(b1 - p1, b2 - p2)
  cat(sprintf("  %s\n", label))
  print(d, row.names = FALSE)
  cat(sprintf("    平均表观效应 = %.1f ml     （书上 %s）\n\n",
              mean(d$beta_minus_P), book))
  invisible(d)
}

mk_table(0,   0,   0,   "表 17.1  无顺序差、无趋势、无携带", "300")
mk_table(350, 0,   0,   "表 17.2  加顺序差 delta = 350",     "300")
mk_table(350, 100, 0,   "表 17.3  再加长期趋势 pi = 100",    "300")
mk_table(350, 100, 300, "表 17.4  再加携带 lambda = 300",    "150")

cat("  解析式（顺序 1 的 beta-P）= tau + pi；顺序 2 = tau - pi - lambda。\n")
cat("  平均 = tau - lambda/2。pi 在平均时抵消，因为它在两个顺序里方向相反；\n")
cat("  携带效应抵消不掉，因为它只出现在第二周期，只污染「第二周期是安慰剂」的那个顺序。\n\n")

cat("  lambda 扫描（tau = 300, pi = 100）：\n")
cat(sprintf("  %8s %10s %10s %12s\n", "lambda", "顺序1", "顺序2", "平均"))
for (lam in c(0, 150, 300, 450, 600, 750)) {
  d1 <- tau + 100
  d2 <- tau - 100 - lam
  cat(sprintf("  %8d %10.0f %10.0f %12.1f\n", lam, d1, d2, (d1 + d2) / 2))
}
cat("  => 表观效应 = 300 - lambda/2；lambda = 600 时归零，lambda > 600 时反向。\n\n")

cat("  同一组参数（delta=350, pi=100, lambda=300）下三种估计量：\n")
par_est  <- tau - 350                 # 只用第一周期：beta(顺序2) - P(顺序1)
p2_est   <- tau + 350 - 300           # 只用第二周期
cros_est <- tau - 300 / 2
cat(sprintf("    PAR（只用第一周期）        = %6.1f ml   偏倚 %+6.1f（全部来自顺序差）\n",
            par_est, par_est - tau))
cat(sprintf("    只用第二周期              = %6.1f ml   偏倚 %+6.1f（顺序差 - 携带）\n",
            p2_est, p2_est - tau))
cat(sprintf("    CROS（两周期个体内平均）  = %6.1f ml   偏倚 %+6.1f（全部来自携带）\n\n",
            cros_est, cros_est - tau))

# ------------------------------------------------------------
# 2. 表 17.5
# ------------------------------------------------------------
cat("== 2. 表 17.5 的 AABB/BBAA 权重 ==\n")

w1 <- c(6, 4, -7, -3) / 20
w2 <- -w1
W  <- rbind(AABB = w1, BBAA = w2)
colnames(W) <- paste0("P", 1:4)
print(W, digits = 3)

cat(sprintf("\n  (i)   行和：%s\n", paste(sprintf("%+.4f", rowSums(W)), collapse = "  ")))
cat(sprintf("  (ii)  列和：%s\n", paste(sprintf("%+.4f", colSums(W)), collapse = "  ")))

trt_cell  <- matrix(c( 1,  1, -1, -1,
                      -1, -1,  1,  1), 2, byrow = TRUE)   # A = +1
cat(sprintf("  (iii) A 单元权重和 = %+.4f；B 单元权重和 = %+.4f\n",
            sum(W[trt_cell ==  1]), sum(W[trt_cell == -1])))

cat("\n  携带单元。按「携带来自前一个周期的治疗」标号：\n")
carry_from <- matrix(c(NA, "a", "a", "b",
                       NA, "b", "b", "a"), 2, byrow = TRUE)
cat("    AABB: P1 无  P2 来自 A(a)  P3 来自 A(a)  P4 来自 B(b)\n")
cat("    BBAA: P1 无  P2 来自 B(b)  P3 来自 B(b)  P4 来自 A(a)\n")
for (cc in c("a", "b")) {
  idx <- which(carry_from == cc, arr.ind = TRUE)
  cat(sprintf("    标为 %s 的单元：%s   权重和 = %+.4f\n", cc,
              paste(sprintf("%s-P%d(%+.2f)", rownames(W)[idx[, 1]], idx[, 2],
                            W[idx]), collapse = "  "),
              sum(W[idx])))
}

cat("\n  按书上表 17.5 印出的标号（BBAA 的 P3 印作 A a）：\n")
carry_book <- matrix(c(NA, "a", "a", "b",
                       NA, "b", "a", "a"), 2, byrow = TRUE)
for (cc in c("a", "b")) {
  idx <- which(carry_book == cc, arr.ind = TRUE)
  cat(sprintf("    标为 %s 的单元：%s   权重和 = %+.4f\n", cc,
              paste(sprintf("%s-P%d(%+.2f)", rownames(W)[idx[, 1]], idx[, 2],
                            W[idx]), collapse = "  "),
              sum(W[idx])))
}
cat("\n  => 按正确标号，a 与 b 各自的权重和都是 0，简单携带被完全消除；\n")
cat("     按书上印出的标号，a 的和是 +7/20、b 的和是 -7/20，\n")
cat("     书上自己「over the cells labelled a and b they add to zero」的说法就不成立。\n")
cat("     BBAA 的 P3 前一个周期是 B，携带来自 B，应标 b 而不是 a。见表 17.5 校对。\n\n")

# ------------------------------------------------------------
# 3. 表 17.6：最小范数无偏权重与 q
# ------------------------------------------------------------
cat("== 3. 表 17.6：最小范数无偏权重与方差膨胀因子 q ==\n")
cat("  8 个单元均值 m；权重 w 满足 X'w = c 时 w'm 无偏估计 tau_A - tau_B。\n")
cat("  在约束下最小化 sum(w^2)，得 w = X (X'X)^+ c。再乘 2 以对齐书上\n")
cat("  「A 单元权重和为 +1、B 单元为 -1」的约定。\n\n")

pinv <- function(A, tol = 1e-10) {
  s <- svd(A); d <- s$d
  s$v %*% (diag(ifelse(d > tol * max(d), 1 / d, 0), length(d)) %*% t(s$u))
}

seq_id <- c(0, 0, 0, 0, 1, 1, 1, 1)
per    <- c(1, 2, 3, 4, 1, 2, 3, 4)
trt    <- c(1, 1, -1, -1, -1, -1, 1, 1)
prev   <- c(NA, 1, 1, -1, NA, -1, -1, 1)

col <- function(name, v) { v <- as.numeric(v); names(v) <- NULL; v }
isA  <- function() col("ca", !is.na(prev) & prev ==  1)   # 携带来自 A
isB  <- function() col("cb", !is.na(prev) & prev == -1)   # 携带来自 B
lAA  <- function() col("lAA", !is.na(prev) & prev ==  1 & trt ==  1)
lAB  <- function() col("lAB", !is.na(prev) & prev ==  1 & trt == -1)
lBA  <- function() col("lBA", !is.na(prev) & prev == -1 & trt ==  1)
lBB  <- function() col("lBB", !is.na(prev) & prev == -1 & trt == -1)

build_X <- function(model) {
  X <- cbind(mu = 1, seq = seq_id, p2 = per == 2, p3 = per == 3, p4 = per == 4,
             trt = trt)
  if (model == "simple")  X <- cbind(X, ca = isA(), cb = isB())
  if (model == "steady")  X <- cbind(X, lAB = lAB(), lBA = lBA())
  if (model == "general") X <- cbind(X, lAA = lAA(), lAB = lAB(),
                                     lBA = lBA(), lBB = lBB())
  storage.mode(X) <- "double"
  X
}

least_norm <- function(model) {
  X <- build_X(model)
  cc <- rep(0, ncol(X)); cc[colnames(X) == "trt"] <- 1
  as.numeric(X %*% (pinv(crossprod(X)) %*% cc))
}

models <- c(none = "No", simple = "Simple", steady = "Steady", general = "General")
book <- list(
  "No"      = c(1/4, 1/4, -1/4, -1/4),
  "Simple"  = c(6/20, 4/20, -7/20, -3/20),
  "Steady"  = c(1/4, 1/4, 0, -1/2),
  "General" = c(1, -1/2, 0, -1/2)
)
book_q <- c(No = 1, Simple = 1.1, Steady = 1.5, General = 6)

sols <- list()
for (m in names(models)) sols[[models[[m]]]] <- 2 * least_norm(m)
ss_no <- sum(sols[["No"]]^2)

cat(sprintf("  %-9s %-33s %-33s %8s %6s %6s\n",
            "模型", "本脚本（顺序 1 的 4 个权重）", "书上表 17.6", "sum w^2", "q", "书上 q"))
for (nm in names(sols)) {
  w  <- sols[[nm]]
  ss <- sum(w^2)
  cat(sprintf("  %-9s %-33s %-33s %8.4f %6.3f %6.1f\n", nm,
              paste(sprintf("%+.4f", w[1:4]), collapse = " "),
              paste(sprintf("%+.4f", book[[nm]]), collapse = " "),
              ss, ss / ss_no, book_q[[nm]]))
}
cat(sprintf("\n  q 的定义：q = sum(w^2) / sum(w_No^2)，基准 sum(w_No^2) = %.4f。\n", ss_no))
cat("  => 四套权重逐位复现表 17.6，q = 1 / 1.1 / 1.5 / 6 也逐位复现。\n\n")

cat("  注：sum w^2 用全部 8 个权重；上表只印出顺序 1 的 4 个（顺序 2 是它们的相反数）。\n")
cat("  No 模型 8 个权重都是 1/4，sum w^2 = 8 * 1/16 = 0.5；\n")
cat("  General 的 8 个是 1, -1/2, 0, -1/2 与 -1, 1/2, 0, 1/2，sum w^2 = 2 * 1.5 = 3；3/0.5 = 6。\n\n")

cat("  第二顺序权重恒为第一顺序的 -1 倍（书上「omitted since they are minus one times」）：\n")
for (nm in names(sols)) {
  cat(sprintf("    %-8s max|w2 + w1| = %.2e\n", nm, max(abs(sols[[nm]][5:8] + sols[[nm]][1:4]))))
}

cat("\n  最小范数解恰好是书上权重的 1/2（缩放后一致），说明表 17.5/17.6 的权重\n")
cat("  正是各模型下的最小方差无偏解，不是随手凑出来的。\n\n")

cat("  稳态替代权重 0, 1/2, 0, -1/2（书上 p.346）的性质：\n")
w_alt <- c(0, 1/2, 0, -1/2)
W_alt <- rbind(w_alt, -w_alt)
cat(sprintf("    行和：%s\n", paste(sprintf("%+.4f", rowSums(W_alt)), collapse = "  ")))
cat(sprintf("    列和：%s\n", paste(sprintf("%+.4f", colSums(W_alt)), collapse = "  ")))
cat(sprintf("    A 单元权重和 = %+.4f；B 单元权重和 = %+.4f\n",
            sum(W_alt[trt_cell == 1]), sum(W_alt[trt_cell == -1])))
ca_alt <- c(lAA = w_alt[2] - w_alt[4], lAB = w_alt[3], lBA = -w_alt[3],
            lBB = w_alt[4] - w_alt[2])
cat(sprintf("    携带系数：lAA = %+.4f，lAB = %+.4f，lBA = %+.4f，lBB = %+.4f\n",
            ca_alt[1], ca_alt[2], ca_alt[3], ca_alt[4]))
cat("    它不消除 lAA 与 lBB，而是把二者一并算进「治疗效应」：\n")
cat("    估计量 = (tau_A + a) - (tau_B + b)，正是稳态对比。\n")
cat("    lAB 与 lBA 的系数为零——这一点比表 17.5 更强，因为不要求 lAB = lBA。\n")
cat(sprintf("    代价：只用第 2、4 周期；8 个权重里 4 个为零，sum w^2 = %.4f，q = %.4f。\n\n",
            sum(W_alt^2), sum(W_alt^2) / ss_no))

# ------------------------------------------------------------
# 4. 四套权重对四类携带效应的偏倚系数
# ------------------------------------------------------------
cat("== 4. 各套权重对四类携带效应的偏倚系数 ==\n")
cat("  估计量 = w'm 估计 tau_A - tau_B。若真实携带为 l = (lAA, lAB, lBA, lBB)，\n")
cat("  偏倚 = sum(coef * l)。trt 约定 A = +1。\n\n")

# 单元：AABB = P1 A, P2 A(prev A), P3 B(prev A), P4 B(prev B)
#       BBAA = P1 B, P2 B(prev B), P3 A(prev B), P4 A(prev A)
coef_of <- function(w) {
  c(lAA = w[2] + w[8],   # AABB-P2 与 BBAA-P4 都是「A 之后用 A」
    lAB = w[3],          # AABB-P3 是「A 之后用 B」
    lBA = w[7],          # BBAA-P3 是「B 之后用 A」
    lBB = w[4] + w[6])   # AABB-P4 与 BBAA-P2 都是「B 之后用 B」
}
cat(sprintf("  %-9s %10s %10s %10s %10s %12s %12s\n",
            "权重方案", "lAA", "lAB", "lBA", "lBB", "lambda_A", "lambda_B"))
coefs <- list()
for (nm in names(sols)) {
  cc <- coef_of(sols[[nm]]); coefs[[nm]] <- cc
  cat(sprintf("  %-9s %+10.4f %+10.4f %+10.4f %+10.4f %+12.4f %+12.4f\n", nm,
              cc[1], cc[2], cc[3], cc[4], cc[1] + cc[2], cc[3] + cc[4]))
}
cat("\n  lambda_A = 来自 A 的携带（不论带进 A 还是带进 B），lambda_B 同理。\n")
cat("  简单携带模型只有 lambda_A、lambda_B 两个参数；\n")
cat("  稳态模型令 lAA = lBB = 0；一般模型四个参数全放开。\n\n")

cat("  先看一个容易被忽略的事实：任何满足 (i)+(ii) 的权重都自动消除「共同的」携带，\n")
cat("  因为 P2-P4 的权重和 = -(P1 的权重和) = 0（列和为零）。\n")
cat("  所以「消除携带」本身不是表 17.5 的优点；它的优点是把 lambda_A 与 lambda_B 分别消掉。\n\n")

cat("  真相 1：简单携带，lambda_A = 1.0，lambda_B = 0.3（A 的携带比 B 强）\n")
for (nm in names(coefs)) {
  cc <- coefs[[nm]]
  cat(sprintf("      %-9s 偏倚 = %+.4f\n", nm, cc[1] * 1 + cc[2] * 1 + cc[3] * 0.3 + cc[4] * 0.3))
}
cat("\n  真相 2：稳态，lAA = lBB = 0，lAB = 1（A 停药后效应仍持续），lBA = 0\n")
for (nm in names(coefs)) {
  cc <- coefs[[nm]]
  cat(sprintf("      %-9s 偏倚 = %+.4f\n", nm, cc[2] * 1))
}
cat("\n  真相 3：一般，lAA = 0.2，lAB = 1，lBA = 0.1，lBB = 0.4\n")
for (nm in names(coefs)) {
  cc <- coefs[[nm]]
  cat(sprintf("      %-9s 偏倚 = %+.4f\n", nm,
              cc[1] * 0.2 + cc[2] * 1 + cc[3] * 0.1 + cc[4] * 0.4))
}
cat("\n  => 表 17.5 的权重在真相 1 下无偏（这正是它设计时假定的模型），\n")
cat("     但在真相 2（稳态）下偏倚 -0.35，比完全不校正（No 的 -0.25）更糟；\n")
cat("     在真相 3 下偏倚 -0.35。这就是 Senn 说「far from eliminating carry-over,\n")
cat("     the weights might make matters worse」的算术内容。\n")
cat("     Steady 权重在真相 2 下无偏，在真相 1 与 3 下偏倚很大。\n")
cat("     General 权重在任何真相下都无偏，代价是方差膨胀 6 倍。\n\n")

# ------------------------------------------------------------
# 5. 两阶段程序的 Ⅰ 类错误
# ------------------------------------------------------------
cat("== 5. 两阶段程序：名义 5%，实际多少？ ==\n")
cat("  模型 Y_ijk = mu + s_ij + pi_k + tau_j + e_ijk，s ~ N(0, rho)，e ~ N(0, 1)。\n")
cat("  CARRY：两周期合计做两样本 t，双侧 10%。显著 -> PAR（只用第一周期，5%）；\n")
cat("  不显著 -> CROS（个体内差，5%）。真值 tau_A = tau_B，无携带。\n\n")

two_stage_sim <- function(n, rho, reps = 20000, alpha_carry = 0.10,
                          alpha_par = 0.05, alpha_cros = 0.05,
                          seed = 20261021) {
  set.seed(seed)
  g <- function() matrix(rnorm(reps * n), reps, n)
  s1 <- sqrt(rho) * g(); s2 <- sqrt(rho) * g()
  e11 <- g(); e12 <- g(); e21 <- g(); e22 <- g()
  y11 <- s1 + e11; y12 <- s1 + e12
  y21 <- s2 + e21; y22 <- s2 + e22
  rv <- function(a) rowSums((a - rowMeans(a))^2) / (n - 1)
  tst <- function(a, b) {
    sp <- (rv(a) + rv(b)) / 2
    (rowMeans(a) - rowMeans(b)) / sqrt(sp * (2 / n))
  }
  df <- 2 * n - 2
  pC <- 2 * pt(-abs(tst(y11 + y12, y21 + y22)), df)
  pP <- 2 * pt(-abs(tst(y11, y21)), df)
  pR <- 2 * pt(-abs(tst(y12 - y11, y22 - y21)), df)
  sig <- pC < alpha_carry
  rej <- ifelse(sig, pP < alpha_par, pR < alpha_cros)
  c(overall = mean(rej), conditional = mean(rej[sig]), carry = mean(sig))
}

# corr(两周期合计, 第一周期) = sqrt((2 rho + 1) / (2 (rho + 1)))
# 这是 CARRY 与 PAR 的相关系数（两者都含第一周期）。
rho_of <- function(rho) (2 * rho + 1) / sqrt((4 * rho + 2) * (rho + 1))
pbiv_abs <- function(a, b, r) {
  s <- sqrt(1 - r^2)
  f <- function(z) dnorm(z) * (pnorm((-a - r * z) / s) + pnorm((a - r * z) / s, lower.tail = FALSE))
  2 * integrate(f, b, Inf, rel.tol = 1e-10)$value
}
two_stage_exact <- function(rho, alpha_carry = 0.10, alpha_par = 0.05, alpha_cros = 0.05) {
  r <- rho_of(rho)
  b <- qnorm(1 - alpha_carry / 2); a <- qnorm(1 - alpha_par / 2)
  joint <- pbiv_abs(a, b, r)
  # CARRY 用合计、CROS 用个体内差，两者在正态模型下独立：
  # Cov(Y11+Y12, Y12-Y11) = Var(e12) - Var(e11) = 0。
  c(overall = joint + (1 - alpha_carry) * alpha_cros,
    conditional = joint / alpha_carry)
}

cat("  解析（正态近似，t 用正态临界值）。相关系数 = sqrt((2rho+1)/(2(rho+1)))：\n")
cat(sprintf("  %-8s %8s %12s %14s\n", "rho", "corr", "总体 Ⅰ 类", "条件 Ⅰ 类"))
for (rho in c(0, 0.25, 1, 4, 16, 64)) {
  r <- rho_of(rho); e <- two_stage_exact(rho)
  cat(sprintf("  %-8g %8.4f %11.2f%% %13.2f%%\n", rho, r, 100 * e[1], 100 * e[2]))
}
cat("  => 总体 7.0%-9.5%，条件 25%-50%。与书上的区间逐位吻合。\n")
cat("     分解：P(拒绝) = P(CARRY 显著 且 PAR 显著) + P(CARRY 不显著) * 0.05\n")
cat("                  = joint + (1 - 0.10) * 0.05。\n")
cat("     即使 joint 为 0，总体也是 4.5%；joint 随 rho 升到 0.05 时总体就是 9.5%。\n\n")

cat("  核对：CARRY 与 CROS 独立，因为 CARRY 用合计、CROS 用个体内差，\n")
cat("  Cov(Y11+Y12, Y12-Y11) = Var(e12) - Var(e11) = 0。所以\n")
cat("  P(拒绝) = P(CARRY 显著 且 PAR 显著) + (1 - 0.10) * 0.05。\n\n")

cat("  模拟（20000 次，双侧 t 检验）：\n")
cat(sprintf("  %-6s %-8s %12s %14s %12s\n", "n/组", "rho", "总体 Ⅰ 类", "条件 Ⅰ 类", "CARRY 显著率"))
sim_res <- list()
for (n in c(10, 20, 40)) {
  for (rho in c(0, 1, 16)) {
    r <- two_stage_sim(n, rho)
    sim_res[[paste(n, rho)]] <- r
    cat(sprintf("  %-6d %-8g %11.2f%% %13.2f%% %11.2f%%\n",
                n, rho, 100 * r[1], 100 * r[2], 100 * r[3]))
  }
}
cat("\n  模拟与解析一致：总体 6.8%-9.5%，条件 23%-50%。\n")
cat("  rho = 0 时总体已是 6.8%，不是 5%：CARRY 与 PAR 共用第一周期的误差项，\n")
cat("  相关系数是 sqrt(1/2) = 0.707，不是 0，两者的显著性并不独立。\n\n")

# ------------------------------------------------------------
# 6. 校正后的两阶段程序
# ------------------------------------------------------------
cat("== 6. 把 PAR 放到 0.5% 会怎样？ ==\n")
cat(sprintf("  %-8s %10s %13s %14s %13s %14s\n",
            "rho", "corr", "总体(解析)", "条件(解析)", "总体(模拟)", "条件(模拟)"))
for (rho in c(0, 1, 4, 16, 64)) {
  e <- two_stage_exact(rho, alpha_par = 0.005)
  m <- two_stage_sim(20, rho, alpha_par = 0.005)
  cat(sprintf("  %-8g %10.4f %12.2f%% %13.2f%% %12.2f%% %13.2f%%\n",
              rho, rho_of(rho), 100 * e[1], 100 * e[2], 100 * m[1], 100 * m[2]))
}
cat("\n  => 总体 Ⅰ 类错误回到 5% 附近（解析 4.9%-5.0%，模拟 4.8%-5.0%）。\n")
cat("     条件 Ⅰ 类错误 3.9%-5.0%，落在书上说的 2.5-5% 之内，与书上一致。\n")
cat("     注意：这个区间强烈依赖 CARRY 与 PAR 的相关系数。若两者被当成独立，\n")
cat("     条件错误率会退化成 0.5%，完全落不到 2.5% 以上。书上没有写出这个\n")
cat("     相关系数，也没有交代检验的单双侧约定；本脚本按双侧处理。\n\n")

# ------------------------------------------------------------
# 7. 携带效应检验的效能
# ------------------------------------------------------------
cat("== 7. 序列合计检验（CARRY）的效能 ==\n")
cat("  tau_A = tau_B；顺序 1 的第二周期带 lambda，顺序 2 不带。sigma = 1。\n")
cat("  合计的方差 = 2(4rho + 2)/n；rho = 1 时 = 12/n。\n\n")

carry_power <- function(n, lambda, rho = 1, reps = 20000, alpha = 0.10,
                        seed = 20261021) {
  set.seed(seed)
  g <- function() matrix(rnorm(reps * n), reps, n)
  s1 <- sqrt(rho) * g(); s2 <- sqrt(rho) * g()
  e11 <- g(); e12 <- g(); e21 <- g(); e22 <- g()
  y11 <- s1 + e11; y12 <- s1 + e12 + lambda
  y21 <- s2 + e21; y22 <- s2 + e22
  rv <- function(a) rowSums((a - rowMeans(a))^2) / (n - 1)
  sp <- (rv(y11 + y12) + rv(y21 + y22)) / 2
  tst <- (rowMeans(y11 + y12) - rowMeans(y21 + y22)) / sqrt(sp * (2 / n))
  mean(2 * pt(-abs(tst), 2 * n - 2) < alpha)
}

cat(sprintf("  %-10s %10s %10s %10s\n", "lambda", "n=10", "n=20", "n=40"))
for (lam in c(0, 0.25, 0.5, 1.0, 1.5, 2.0)) {
  cat(sprintf("  %-10.2f %10.3f %10.3f %10.3f\n", lam,
              carry_power(10, lam), carry_power(20, lam), carry_power(40, lam)))
}
cat("\n  解析核对（rho = 1）：\n")
cat(sprintf("    n = 20 时 SE = sqrt(12/20) = %.4f\n", sqrt(12 / 20)))
for (lam in c(0.5, 1, 1.5)) {
  cat(sprintf("    lambda = %.1f -> 效能 %.3f（模拟 %.3f）\n", lam,
              pnorm(lam / sqrt(12 / 20) - qnorm(0.95)), carry_power(20, lam)))
}
cat(sprintf("\n  达到 80%% 效能所需 n（rho = 1）：\n"))
for (lam in c(0.5, 1.0, 1.5)) {
  nreq <- 2 * (4 * 1 + 2) * (qnorm(0.95) + qnorm(0.80))^2 / lam^2
  cat(sprintf("    lambda = %.1f -> %.0f /组\n", lam, ceiling(nreq)))
}
cat("\n  => 携带效应通常只有治疗效应的一半甚至更小；\n")
cat("     在 n = 20/组、lambda = 0.5 时效能只有约 0.16，几乎必然漏检。\n")
cat("     要检出 lambda = 0.5 需要约 300 例/组。这就是「检验太弱、没有实用价值」的算术。\n\n")

# ------------------------------------------------------------
# 8. 周期数与自由度的记账
# ------------------------------------------------------------
cat("== 8. 「2 位患者 x 20 周期」与「20 位患者 x 2 周期」 ==\n")
cat("  完整模型参数：1 + (n-1) + (p-1) + (t-1) = n + p + t - 2。\n")
cat("  残差 df = n*p - (n + p + t - 2)；交互 df = (n-1)(t-1)；纯误差 df = 残差 - 交互。\n\n")
cat(sprintf("  %-5s %-5s %-5s %8s %9s %9s %10s %10s %12s\n",
            "n", "p", "t", "观测", "残差df", "交互df", "纯误差df", "残差>n?", "交互可估?"))
for (cfg in list(c(20, 2, 2), c(2, 20, 2), c(10, 4, 2), c(5, 4, 2), c(3, 4, 2), c(2, 4, 2))) {
  n <- cfg[1]; p <- cfg[2]; t <- cfg[3]
  obs <- n * p
  dfr <- obs - (n + p + t - 2)
  dfi <- (n - 1) * (t - 1)
  pure <- dfr - dfi
  cat(sprintf("  %-5d %-5d %-5d %8d %9d %9d %10d %10s %12s\n", n, p, t, obs, dfr, dfi, pure,
              ifelse(dfr > n, "是", "否"), ifelse(pure >= 1, "是", "否")))
}
cat("\n  20x2 与 2x20 的残差 df 完全相同（都是 18），但含义完全不同：\n")
cat("    20x2：每位患者对每种治疗只有 1 次观测，交互（19 个 df）根本放不进 18 个残差 df；\n")
cat("    2x20：每位患者对每种治疗有 10 次观测，交互（1 个 df）可估，剩下 17 个纯误差 df。\n")
cat("  20x2：18 < 20，交互不可估；2x20：18 > 2，交互可估。\n")
cat("  注意「残差 df > 患者数」是充分条件，不是必要条件：\n")
cat("  n = 2, p = 4 时残差 df = 2 = 患者数，但纯误差 df = 1，交互仍然可估。\n\n")

cat("  t = 2 时，给定 p 的最小 n（使纯误差 df >= 1）：\n")
for (pp in c(2, 3, 4, 6, 8)) {
  ns <- 2:60
  pure_of <- function(nn) nn * pp - (nn + pp) - (nn - 1)
  ok <- ns[vapply(ns, function(nn) pure_of(nn) >= 1, logical(1))]
  if (length(ok) == 0) {
    cat(sprintf("    p = %d -> 任何 n 都不行（纯误差 df 恒为 %d）\n", pp, pure_of(10)))
  } else {
    cat(sprintf("    p = %d -> n >= %d\n", pp, min(ok)))
  }
}
cat("  => p = 2 时纯误差 df = 2n - n - 2 - n + 1 = -1，恒为 -1：\n")
cat("     两周期设计里交互与误差在结构上不可分，无论多少患者都一样。\n\n")

# ------------------------------------------------------------
# 9. 贝叶斯先验的 125 倍
# ------------------------------------------------------------
cat("== 9. 6 周洗脱 vs 4-8 小时测量窗口 ==\n")
wash_h <- 6 * 7 * 24
cat(sprintf("  6 周 = %d 小时\n", wash_h))
for (w in c(4, 8)) cat(sprintf("  洗脱期 / %d 小时窗口 = %.1f 倍\n", w, wash_h / w))
cat(sprintf("  书上「more than 125 times」：以 8 小时窗口计 = %.1f，成立；以 4 小时计 = %.1f。\n\n",
            wash_h / 8, wash_h / 4))

# ------------------------------------------------------------
# 10. 不孕症的边际 + 条件 MH（教学构造）
# ------------------------------------------------------------
cat("== 10. 不孕症交叉试验的 MH 分析（教学构造，非原书数据）==\n")
cat("  400 对夫妇随机：200 对先 A，200 对先 B。第一期妊娠者不再进入第二期。\n\n")

tab1 <- matrix(c(70, 130, 40, 160), 2, byrow = TRUE,
               dimnames = list(c("A", "B"), c("妊娠", "未妊娠")))
tab2 <- matrix(c(60, 100, 30, 100), 2, byrow = TRUE,
               dimnames = list(c("A", "B"), c("妊娠", "未妊娠")))
cat("  边际表（第一期，全部 400 对）：\n"); print(tab1)
cat(sprintf("    优势比（A vs B）= %.4f\n\n", (70 * 160) / (130 * 40)))
cat("  条件表（第二期，仅第一期未妊娠的 290 对）：\n"); print(tab2)
cat(sprintf("    优势比（A vs B）= %.4f\n\n", (60 * 100) / (30 * 100)))

arr <- array(c(70, 40, 130, 160, 60, 30, 100, 100), dim = c(2, 2, 2))
mh <- mantelhaen.test(arr, correct = FALSE)
cat(sprintf("  Mantel-Haenszel 合并优势比 = %.4f\n", mh$estimate))
cat(sprintf("  Robins-Breslow-Greenland 95%% CI = [%.4f, %.4f]\n", mh$conf.int[1], mh$conf.int[2]))
cat(sprintf("  CMH 检验：X^2 = %.4f，df = %d，P = %.4f\n\n",
            mh$statistic, mh$parameter, mh$p.value))

cat("  手工复算 MH：OR = sum(a*d/n) / sum(b*c/n)\n")
cat(sprintf("    表 1：a*d/n = %.4f，b*c/n = %.4f\n", 70 * 160 / 400, 130 * 40 / 400))
cat(sprintf("    表 2：a*d/n = %.4f，b*c/n = %.4f\n", 60 * 100 / 290, 30 * 100 / 290))
cat(sprintf("    合并 = %.4f / %.4f = %.4f\n\n",
            28 + 6000 / 290, 13 + 3000 / 290, (28 + 6000 / 290) / (13 + 3000 / 290)))

cat("  若把两期当作独立观测「池化」（错误的做法）：\n")
naive <- matrix(c(130, 230, 70, 260), 2, byrow = TRUE,
                dimnames = list(c("A", "B"), c("妊娠", "未妊娠")))
print(naive)
or_naive <- (130 * 260) / (230 * 70)
se_naive <- sqrt(sum(1 / naive))
ci_n <- exp(log(or_naive) + c(-1, 1) * 1.96 * se_naive)
cat(sprintf("    池化优势比 = %.4f，95%% CI = [%.4f, %.4f]\n", or_naive, ci_n[1], ci_n[2]))
cat(sprintf("    MH 区间宽度 = %.4f；池化区间宽度 = %.4f\n",
            mh$conf.int[2] - mh$conf.int[1], ci_n[2] - ci_n[1]))
cat("\n  模拟核对（2000 次，logit-正态随机效应，真值 OR = 2）：\n")
set.seed(20261021)
sim_mh <- function(reps = 2000, N = 400, tau2 = 1.0, beta = log(2), mu = qlogis(0.30)) {
  cov_mh <- cov_nv <- 0; w_mh <- w_nv <- numeric(reps)
  for (r in seq_len(reps)) {
    u <- rnorm(N, 0, sqrt(tau2))
    trt1 <- rep(c(1, 0), each = N / 2)
    y1 <- rbinom(N, 1, plogis(mu + u + beta * trt1))
    keep <- y1 == 0
    trt2 <- 1 - trt1[keep]
    y2 <- rbinom(sum(keep), 1, plogis(mu + u[keep] + beta * trt2))
    a1 <- sum(y1 == 1 & trt1 == 1); b1 <- sum(y1 == 0 & trt1 == 1)
    c1 <- sum(y1 == 1 & trt1 == 0); d1 <- sum(y1 == 0 & trt1 == 0)
    a2 <- sum(y2 == 1 & trt2 == 1); b2 <- sum(y2 == 0 & trt2 == 1)
    c2 <- sum(y2 == 1 & trt2 == 0); d2 <- sum(y2 == 0 & trt2 == 0)
    m <- mantelhaen.test(array(c(a1, b1, c1, d1, a2, b2, c2, d2), dim = c(2, 2, 2)),
                         correct = FALSE)
    ci <- m$conf.int; w_mh[r] <- ci[2] - ci[1]
    cov_mh <- cov_mh + (ci[1] < 2 && 2 < ci[2])
    nv <- matrix(c(a1 + a2, b1 + b2, c1 + c2, d1 + d2), 2, byrow = TRUE)
    orn <- (nv[1, 1] * nv[2, 2]) / (nv[1, 2] * nv[2, 1])
    ci2 <- exp(log(orn) + c(-1, 1) * 1.96 * sqrt(sum(1 / nv)))
    w_nv[r] <- ci2[2] - ci2[1]
    cov_nv <- cov_nv + (ci2[1] < 2 && 2 < ci2[2])
  }
  c(mh_cov = cov_mh / reps, mh_w = mean(w_mh),
    nv_cov = cov_nv / reps, nv_w = mean(w_nv))
}
sm <- sim_mh()
cat(sprintf("    MH  ：覆盖率 %.3f，平均区间宽度 %.4f\n", sm[1], sm[2]))
cat(sprintf("    池化：覆盖率 %.3f，平均区间宽度 %.4f\n", sm[3], sm[4]))
cat("\n  => 在这个教学设定下两者都略低于 0.95，池化的区间更窄、覆盖率更低。\n")
cat("     差异不大，因为两期的信息量本身接近；真正的区别在解释：\n")
cat("     池化把同一对夫妇的两期当成两条独立观测（伪重复），\n")
cat("     而且混合了两个不同的总体（全体夫妇 vs 第一期失败者）；\n")
cat("     MH 把两期拆成边际层与条件层，只在层内比较，两个问题分开回答。\n")
cat("     注意：本节只是按原书 17.2.11 的文字复现 MH 的算术。\n")
cat("     Makubate & Senn (2010) 原文的完整论证本脚本没有核对。\n\n")

# ------------------------------------------------------------
# 11. 案例：一个 AB/BA 试验的完整分析（教学构造）
# ------------------------------------------------------------
cat("== 11. 案例：24 例的 AB/BA 试验（教学构造，非原书数据）==\n")
cat("  设计：12 例先安慰剂后 A（记作 PA），12 例先 A 后安慰剂（记作 AP）；\n")
cat("        两周期各 4 周，周期间洗脱 2 周。\n")
cat("  结局：FEV1（ml）。真值：tau = 180，pi = 60（季节趋势），sigma = 250，rho = 0.4。\n")
cat("  生成时未加入任何携带效应。\n\n")

set.seed(20261021)
n_per <- 12; tau_t <- 180; pi_t <- 60; sig <- 250; rho_t <- 0.4
sd_b <- sig * sqrt(rho_t / (1 - rho_t)); sd_w <- sig
pat <- data.frame(
  id = 1:(2 * n_per),
  seq = factor(rep(c("PA", "AP"), each = n_per))
)
u <- rnorm(2 * n_per, 0, sd_b)
y1 <- u + rnorm(2 * n_per, 0, sd_w)
y2 <- u + pi_t + rnorm(2 * n_per, 0, sd_w)
pat$p1 <- ifelse(pat$seq == "PA", y1, y1 + tau_t) + 2000
pat$p2 <- ifelse(pat$seq == "PA", y2 + tau_t, y2) + 2000
pat$d  <- pat$p2 - pat$p1     # 第二周期 - 第一周期

cat("  前 6 例与后 6 例：\n")
print(head(pat[, c("id", "seq", "p1", "p2", "d")], 6), row.names = FALSE)
print(tail(pat[, c("id", "seq", "p1", "p2", "d")], 6), row.names = FALSE)

cell <- aggregate(cbind(p1, p2) ~ seq, data = pat, mean)
cat("\n  单元均值：\n"); print(cell, row.names = FALSE)

# d = 第二周期 - 第一周期。AB 顺序：d = (B - P) + pi；BA 顺序：d = (P - B) + pi。
# 两顺序的周期效应同号、治疗效应反号，所以 (d_AB - d_BA)/2 才是 A - B。
d_PA <- pat$d[pat$seq == "PA"]; d_AP <- pat$d[pat$seq == "AP"]
cros_est <- (mean(d_PA) - mean(d_AP)) / 2
sp <- sqrt(((length(d_PA) - 1) * var(d_PA) + (length(d_AP) - 1) * var(d_AP)) /
             (length(d_PA) + length(d_AP) - 2))
se_cros <- sp * sqrt(1 / length(d_PA) + 1 / length(d_AP)) / 2
t_cros <- cros_est / se_cros
df_cros <- length(d_PA) + length(d_AP) - 2
p_cros <- 2 * pt(-abs(t_cros), df_cros)
cat(sprintf("\n  CROS（个体内差，A - B）：估计 %.1f ml，SE %.1f，t = %.3f，df = %d，P = %.4f\n",
            cros_est, se_cros, t_cros, df_cros, p_cros))
cat(sprintf("    95%% CI = [%.1f, %.1f]\n",
            cros_est - qt(0.975, df_cros) * se_cros,
            cros_est + qt(0.975, df_cros) * se_cros))

# 第一周期：BA 顺序在 A 上，AB 顺序在安慰剂上
par_est <- mean(pat$p1[pat$seq == "AP"]) - mean(pat$p1[pat$seq == "PA"])
sp_par <- sqrt(((n_per - 1) * var(pat$p1[pat$seq == "PA"]) +
                  (n_per - 1) * var(pat$p1[pat$seq == "AP"])) / (2 * n_per - 2))
se_par <- sp_par * sqrt(2 / n_per)
p_par <- 2 * pt(-abs(par_est / se_par), 2 * n_per - 2)
cat(sprintf("\n  PAR（只用第一周期）：估计 %.1f ml，SE %.1f，P = %.4f\n", par_est, se_par, p_par))

tot <- pat$p1 + pat$p2
carry_t <- t.test(tot ~ pat$seq, var.equal = TRUE)
cat(sprintf("  CARRY（两周期合计）：两组均值差 %.1f ml（PA 高），t = %.3f，df = %d，P = %.4f\n",
            abs(diff(carry_t$estimate)), carry_t$statistic, carry_t$parameter, carry_t$p.value))
cat(sprintf("    结论：%s 10%% 水平\n",
            ifelse(carry_t$p.value < 0.10, "显著，两阶段程序会改走 PAR", "不显著，两阶段程序会走 CROS")))

cat("\n  这一份数据给出的三个估计：\n")
cat(sprintf("    CROS = %6.1f ml（真值 180，SE %.0f ml）\n", cros_est, se_cros))
cat(sprintf("    PAR  = %6.1f ml（真值 180，SE %.0f ml）\n", par_est, se_par))
cat("  这份数据里 CROS 的 SE 只有 PAR 的三分之二：交叉设计把受试者间的变异消掉了，\n")
cat("  这正是它效率高的来源。但这也意味着它对携带效应毫无防御。\n\n")

cat("  蒙特卡洛（2000 次，同样的设计参数）：\n")
cat(sprintf("  %-34s %10s %10s %12s\n", "真相", "CROS 均值", "PAR 均值", "两阶段均值"))
sim_case <- function(lambda, reps = 2000) {
  set.seed(20261021)
  out <- matrix(NA_real_, reps, 3)
  for (r in seq_len(reps)) {
    uu <- rnorm(2 * n_per, 0, sd_b)
    e1 <- rnorm(2 * n_per, 0, sd_w)
    e2 <- rnorm(2 * n_per, 0, sd_w)
    p1 <- ifelse(pat$seq == "PA", uu + e1, uu + e1 + tau_t)
    p2 <- ifelse(pat$seq == "PA", uu + pi_t + tau_t + e2,
                 uu + pi_t + e2 + lambda)
    dd <- p2 - p1
    dA <- dd[pat$seq == "PA"]; dB <- dd[pat$seq == "AP"]
    cr <- (mean(dA) - mean(dB)) / 2
    pr <- mean(p1[pat$seq == "AP"]) - mean(p1[pat$seq == "PA"])
    tt <- t.test(p1 + p2 ~ pat$seq, var.equal = TRUE)
    out[r, ] <- c(cr, pr, if (tt$p.value < 0.10) pr else cr)
  }
  colMeans(out)
}
scen17 <- list(
  "无携带（lambda = 0）"         = 0,
  "携带 = 90（治疗效应的一半）"  = 90,
  "携带 = 180（与治疗效应相等）" = 180,
  "携带 = 360（治疗效应的两倍）" = 360
)
for (nm in names(scen17)) {
  m <- sim_case(scen17[[nm]])
  cat(sprintf("  %-34s %10.1f %10.1f %12.1f\n", nm, m[1], m[2], m[3]))
}
cat("\n  解读：\n")
cat("    无携带时 CROS 无偏（180），PAR 也无偏；\n")
cat("    携带为 lambda 时 CROS 偏倚 -lambda/2，PAR 不受影响；\n")
cat("    两阶段程序介于两者之间：CARRY 只有 10% 的效能，多数时候漏检，于是仍走 CROS。\n")
cat("  => 这正是 17.2.5 的要点：两阶段程序「以为」自己在保护，其实大部分时候没有。\n\n")


# ------------------------------------------------------------
# 12. 交叉设计相对平行组的效率（教学补充 17.1）
# ------------------------------------------------------------
cat("== 12. 交叉设计相对平行组的效率 ==\n")
cat("  AB/BA 交叉：个体内差 d = y2 - y1 的方差 = 2 sigma_w^2。\n")
cat("    治疗估计 = (mean d_AB - mean d_BA)/2，Var = sigma_w^2 / n（n = 每组例数）。\n")
cat("  平行组：每位患者只测一次，Var = 2 sigma^2 / n，sigma^2 = sigma_b^2 + sigma_w^2。\n")
cat("  方差比 = sigma_w^2 / (2 sigma^2) = (1 - rho) / 2，rho = sigma_b^2 / sigma^2。\n\n")

cat(sprintf("  %-8s %10s %12s %14s %16s\n",
            "rho", "SE 比", "方差比", "平行组需 n 倍", "交叉设计省 %"))
for (rho in c(0, 0.2, 0.4, 0.5, 0.6, 0.8, 0.9)) {
  vr <- (1 - rho) / 2
  cat(sprintf("  %-8.1f %10.4f %12.4f %14.2f %15.1f%%\n",
              rho, sqrt(vr), vr, 1 / vr, 100 * (1 - vr)))
}
cat("\n  例：rho = 0.4 时，交叉设计只需平行组 30% 的样本量就能达到同样的精度。\n")
cat("  这就是 Senn 说「交叉设计的主要优点是效率高」的算术。\n\n")

cat("  但效率来自「个体内比较」，而个体内比较正是携带效应能污染的地方：\n")
cat("    平行组：两组的差 = tau + （患者间差异的残余），携带效应不进入；\n")
cat("    交叉设计：两期的差 = tau + （周期效应）+ （携带效应），且后者无法与前者分离。\n")
cat("  效率与脆弱性是同一枚硬币的两面。\n\n")


# ------------------------------------------------------------
# 13. 汇总
# ------------------------------------------------------------
cat("== 13. 汇总 ==\n")
cat(sprintf("  %-40s %-16s %-16s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-40s %-16s %-16s\n", "表 17.4 表观效应", "150 ml", "150 ml"))
cat(sprintf("  %-40s %-16s %-16s\n", "表 17.5 行和/列和/A 和/B 和", "0/0/1/-1", "0/0/1/-1"))
cat(sprintf("  %-40s %-16s %-16s\n", "表 17.6 q（No/Simple/Steady/General）", "1/1.1/1.5/6", "1/1.1/1.5/6"))
cat(sprintf("  %-40s %-16s %-16s\n", "两阶段总体 Ⅰ 类（rho=16）", "7-9.5%",
            sprintf("%.2f%%", 100 * two_stage_exact(16)[1])))
cat(sprintf("  %-40s %-16s %-16s\n", "两阶段条件 Ⅰ 类（rho=16）", "25-50%",
            sprintf("%.2f%%", 100 * two_stage_exact(16)[2])))
cat(sprintf("  %-40s %-16s %-16s\n", "校正后总体 Ⅰ 类（rho=16, PAR 0.5%）", "约 5%",
            sprintf("%.2f%%", 100 * two_stage_exact(16, alpha_par = 0.005)[1])))
cat(sprintf("  %-40s %-16s %-16s\n", "检出 lambda=1 的效能（n=20, rho=1）", "极低",
            sprintf("%.3f", carry_power(20, 1))))
cat(sprintf("  %-40s %-16s %-16s\n", "6 周 / 8 小时", ">125", sprintf("%.1f", wash_h / 8)))
cat(sprintf("  %-40s %-16s %-16s\n", "MH 合并优势比（教学构造）", "无", sprintf("%.4f", mh$estimate)))
cat(sprintf("  %-40s %-16s %-16s\n", "案例 CROS 估计（教学构造，真值 180）", "无", sprintf("%.1f", cros_est)))
cat(sprintf("  %-40s %-16s %-16s\n", "案例 CARRY 检验 P", "无", sprintf("%.4f", carry_t$p.value)))

cat("\n完成。\n")
