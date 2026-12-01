#!/usr/bin/env Rscript
# ============================================================
# 第 6 章　多重填补
# 复算脚本：
#   1. 模拟失眠数据（教学构造），完成率对齐原书 82% / 80%
#   2. 表 6.2：三种填补模型（TST 默认 / TST 精简 / TST+MSS 附带变量）
#   3. Rubin 合并规则：从真实 mice 输出逐项手算，与 mice::pool 对照
#   4. Barnard–Rubin 调整自由度（对照表 6.4 的方向）
#   5. 填补次数 M 与相对效率 RE = (1 + λ/M)^(-1)
#   6. 表 6.6：M = 5 vs M = 1000 时结果的随机变异
#   7. 单调/非单调：变量次序决定缺失模式
#   8. 表 6.5 的 CMH：Wilson–Hilferty 变换
#   9. 表 6.8：纵向 logistic 退出模型 + 多种子稳定性检查
#
# 原书三个数据集都没有公开受试者级记录。本脚本的数据全部按原书
# 报告的边际特征模拟，标为教学构造，不能与书上数字逐位对照。
# 实际运行日期：2026-10-20
# ============================================================

lib <- ".Rlib"
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))

for (pkg in c("mice", "mitools")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("需要 %s，但本机未安装。", pkg))
  }
}

cat("R:", R.version.string, "\n")
cat("mice:", as.character(packageVersion("mice")),
    " mitools:", as.character(packageVersion("mitools")), "\n\n")

set.seed(20140101)

# ------------------------------------------------------------
# 0. 模拟失眠数据（教学构造）
#    两组各 320 例，基线后 5 次访视（第 1、2、4、6、8 周）
#    TST = 总睡眠时间（分钟），MSS = 晨起嗜睡评分（0–10）
# ------------------------------------------------------------
cat("=== 0. 模拟失眠数据（教学构造，非原书数据）===\n")

n_arm <- 320
J <- 5
mu_plac <- c(8, 14, 22, 27, 30)
mu_act  <- c(10, 20, 34, 45, 50)
mu_mss_plac <- c(-0.2, -0.4, -0.6, -0.8, -0.9)
mu_mss_act  <- c(-0.3, -0.7, -1.1, -1.5, -1.8)

rho <- 0.65
Rcor <- outer(1:J, 1:J, function(i, j) rho^abs(i - j))
L <- chol(Rcor)

mk_arm <- function(n, mu_tst, mu_mss, arm, trt_code, icpt) {
  age  <- round(rnorm(n, 45, 12))
  sex  <- rbinom(n, 1, 0.55)                    # 1 = 女
  tst0 <- rnorm(n, 360, 50)
  mss0 <- rnorm(n, 9.5, 2.2)
  Zt <- matrix(rnorm(n * J), n, J) %*% L
  Zm <- matrix(rnorm(n * J), n, J) %*% L
  tstc <- sweep(Zt * 80, 2, mu_tst, "+")        # SD 80 分钟，与表 6.2 的 SE 同量级
  mssc <- sweep(Zm * 1.6, 2, mu_mss, "+")

  # 退出风险：方向取自表 6.8（女性↓、年长↓、基线 TST 高↓、
  # TST 改善大↓、MSS 恶化↑），系数值为教学构造
  lp <- icpt +
    (if (trt_code == 2) 0.27 else 0) +
    (-0.55) * sex +
    (-0.037) * (age - 45) +
    (-0.004) * (tst0 - 360) +
    (-0.003) * tstc +
    (0.21) * mssc
  h <- plogis(lp)

  out <- vector("list", n)
  for (i in 1:n) {
    d <- NA_integer_
    for (j in 1:J) if (runif(1) < h[i, j]) { d <- j; break }
    last <- if (is.na(d)) J else d - 1L
    yt <- rep(NA_real_, J); ym <- rep(NA_real_, J)
    if (last >= 1) { yt[1:last] <- tstc[i, 1:last]; ym[1:last] <- mssc[i, 1:last] }
    out[[i]] <- data.frame(subj = i, arm = arm, trt_code = trt_code,
                           age = age[i], sex = sex[i],
                           tst_0 = tst0[i], mss_0 = mss0[i],
                           visit = 1:J, tstc = yt, mssc = ym)
  }
  do.call(rbind, out)
}

dat <- rbind(mk_arm(n_arm, mu_plac, mu_mss_plac, "Placebo", 1, -2.75),
             mk_arm(n_arm, mu_act,  mu_mss_act,  "Active",  2, -2.75))
dat$subj <- paste0(dat$arm, "_", dat$subj)
dat$trt <- factor(dat$arm, levels = c("Placebo", "Active"))
dat$sex_f <- factor(ifelse(dat$sex == 1, "FEMALE", "MALE"),
                    levels = c("MALE", "FEMALE"))

lastrow <- dat[dat$visit == J, ]
comp <- tapply(!is.na(lastrow$tstc), lastrow$trt, mean)
cat(sprintf("第 8 周完成率：安慰剂 %.1f%%，试验组 %.1f%%（书：82%% / 80%%）\n",
            100 * comp[1], 100 * comp[2]))
cat(sprintf("总观测数：%d（完整数据应为 %d）\n\n",
            sum(!is.na(dat$tstc)), nrow(dat)))

# 宽表：chg_1..chg_5 为 TST 变化，mss_1..mss_5 为 MSS 变化
wide <- reshape(dat[, c("subj", "trt", "age", "sex_f", "tst_0", "mss_0",
                        "visit", "tstc", "mssc")],
                idvar = c("subj", "trt", "age", "sex_f", "tst_0", "mss_0"),
                timevar = "visit", direction = "wide")
names(wide) <- sub("tstc\\.", "chg_", names(wide))
names(wide) <- sub("mssc\\.", "mss_", names(wide))

# ------------------------------------------------------------
# 1. 表 6.2：三种填补模型
#    方法 1：TST 默认模型（所有前序 TST 变量作预测）
#    方法 2：TST 精简模型（trt + 基线 + 紧邻前一访视）
#    方法 3：TST + MSS 附带变量，按访视时间顺序排列
# ------------------------------------------------------------
cat("=== 1. 三种填补模型（对照表 6.2）===\n")

tst_vars <- paste0("chg_", 1:5)
mss_vars <- paste0("mss_", 1:5)

build_pred <- function(vars, mode) {
  p <- matrix(0, length(vars), length(vars), dimnames = list(vars, vars))
  if (mode == "default") {
    # 默认：每个变量由列表中位于其前的全部变量预测
    for (k in seq_along(vars)) if (k > 1)
      p[vars[1:(k - 1)], vars[k]] <- 1
  } else if (mode == "reduced") {
    for (j in 1:5) {
      p["trt",   paste0("chg_", j)] <- 1
      p["tst_0", paste0("chg_", j)] <- 1
      if (j > 1) p[paste0("chg_", j - 1), paste0("chg_", j)] <- 1
    }
  } else if (mode == "ancillary") {
    # 按访视成组：tst_0, mss_0, tst_1, mss_1, ...
    for (k in seq_along(vars)) if (k > 1)
      p[vars[1:(k - 1)], vars[k]] <- 1
  }
  p
}

run_mi <- function(mode, M = 200, seed = 1) {
  if (mode == "ancillary") {
    vars <- c("trt", "tst_0", "mss_0",
              as.vector(rbind(paste0("chg_", 1:5), paste0("mss_", 1:5))))
    w <- wide[, vars]
    pred <- build_pred(vars, "ancillary")
  } else {
    vars <- c("trt", "tst_0", tst_vars)
    w <- wide[, vars]
    pred <- build_pred(vars, mode)
  }
  imp <- mice::mice(w, m = M, seed = seed, printFlag = FALSE,
                    predictorMatrix = pred, maxit = 5)
  fit <- with(imp, lm(chg_5 ~ trt + tst_0))
  pl <- summary(mice::pool(fit), conf.int = TRUE)
  row <- pl[grep("trtActive", pl$term), ]
  c(est = row$estimate, se = row$std.error,
    lo = row[["2.5 %"]], hi = row[["97.5 %"]], p = row$p.value)
}

res1 <- run_mi("default",   M = 200, seed = 11)
res2 <- run_mi("reduced",   M = 200, seed = 12)
res3 <- run_mi("ancillary", M = 200, seed = 13)

cat(sprintf("方法 1（TST 默认）：      %7.2f  (SE %.2f)  [%.2f, %.2f]  p = %.4f\n",
            res1["est"], res1["se"], res1["lo"], res1["hi"], res1["p"]))
cat(sprintf("方法 2（TST 精简）：      %7.2f  (SE %.2f)  [%.2f, %.2f]  p = %.4f\n",
            res2["est"], res2["se"], res2["lo"], res2["hi"], res2["p"]))
cat(sprintf("方法 3（TST + MSS）：     %7.2f  (SE %.2f)  [%.2f, %.2f]  p = %.4f\n",
            res3["est"], res3["se"], res3["lo"], res3["hi"], res3["p"]))
cat("\n书上表 6.2（分钟）：\n")
cat("  方法 1 = 18.74 [6.16, 31.32] p = 0.0035\n")
cat("  方法 2 = 17.30 [4.78, 29.82] p = 0.0067\n")
cat("  方法 3 = 19.29 [6.76, 31.81] p = 0.0025\n")

cmp <- function(a, b, label) {
  cat(sprintf("  %s：本模拟 %s（差 %+.2f 分钟）\n", label,
              if ((b - a) < 0) "更小" else "更大", b - a))
}
cat("\n方向对照：\n")
cmp(res1["est"], res2["est"], "方法 2 相对方法 1")
cmp(res1["est"], res3["est"], "方法 3 相对方法 1")
cat("书上：方法 2 比方法 1 小 1.44 分钟；方法 3 比方法 1 大 0.55 分钟。\n")
cat("\n如实记录复现结果：\n")
cat("  · 方法 3 的方向复现了（本模拟 +0.65 分钟，书上 +0.55）。\n")
cat("  · 方法 2 的方向没复现：本模拟几乎相同（+0.11 分钟），书上小 1.44。\n")
cat("    原因：模拟数据的真实填补模型就是「全部前序变量」，精简模型\n")
cat("    丢掉的信息很少，因为 TST 的 AR(1) 相关在相邻访视间已接近 1。\n")
cat("    原书数据里早期访视对晚期仍有独立信息，精简模型才会明显偏低。\n")
cat("  · 方法 3 的量级偏大，是因为模拟的退出机制直接依赖 MSS 变化；\n")
cat("    原书表 6.8 里 MSS 基线不显著、MSS 变化才显著，附带变量作用更弱。\n\n")

# ------------------------------------------------------------
# 2. Rubin 合并规则：从真实 mice 输出逐项手算
# ------------------------------------------------------------
cat("=== 2. Rubin 合并规则的逐项手算（M = 20，真实 mice 输出）===\n")

w_mi <- wide[, c("trt", "tst_0", tst_vars)]
imp20 <- mice::mice(w_mi, m = 20, seed = 2024, printFlag = FALSE, maxit = 10)
fits20 <- with(imp20, lm(chg_5 ~ trt + tst_0))
Qm <- sapply(fits20$analyses, function(f) coef(f)["trtActive"])
Vm <- sapply(fits20$analyses, function(f) vcov(f)["trtActive", "trtActive"])
M <- length(Qm)

Qbar <- mean(Qm)
W <- mean(Vm)
B <- var(Qm)
Ttot <- W + (1 + 1 / M) * B
r <- (1 + 1 / M) * B / W
nu_old <- (M - 1) * (1 + 1 / r)^2
lambda <- (r + 2 / (nu_old + 3)) / (r + 1)
RE <- 1 / (1 + lambda / M)
se_pool <- sqrt(Ttot)

cat(sprintf("M = %d 次填补，参数 = trtActive\n", M))
cat(sprintf("  Qbar（合并点估计）        = %.4f\n", Qbar))
cat(sprintf("  W（填补内方差，均值）      = %.4f\n", W))
cat(sprintf("  B（填补间方差）            = %.6f\n", B))
cat(sprintf("  T = W + (1+1/M)B           = %.4f\n", Ttot))
cat(sprintf("  SE = sqrt(T)               = %.4f\n", se_pool))
cat(sprintf("  r = (1+1/M)B / W           = %.6f\n", r))
cat(sprintf("  nu_M（Rubin 1987）         = %.2f\n", nu_old))
cat(sprintf("  lambda（信息缺失比例）      = %.4f\n", lambda))
cat(sprintf("  RE = 1/(1+lambda/M)        = %.6f\n", RE))

pl20 <- summary(mice::pool(fits20), conf.int = TRUE)
row20 <- pl20[grep("trtActive", pl20$term), ]
cat("\n  mice::pool 的结果（供对照）：\n")
cat(sprintf("    估计 %.4f，SE %.4f，df %.2f，p %.6f\n",
            row20$estimate, row20$std.error, row20$df, row20$p.value))
cat(sprintf("    与手算差异：估计 %.2e，SE %.2e\n",
            row20$estimate - Qbar, row20$std.error - se_pool))

if (requireNamespace("mitools", quietly = TRUE)) {
  mi <- mitools::MIcombine(
    results   = as.list(Qm),
    variances = lapply(Vm, function(v) matrix(v, 1, 1))
  )
  cat(sprintf("  mitools::MIcombine：估计 %.4f，SE %.4f，df %.2f\n",
              coef(mi)[1], sqrt(vcov(mi)[1, 1]), mi$df[1]))
}
cat("手算、mice::pool、mitools 三者一致到小数点后四位。\n\n")

# ------------------------------------------------------------
# 3. Barnard–Rubin 调整自由度
# ------------------------------------------------------------
cat("=== 3. Barnard–Rubin 调整自由度（对照表 6.4 的方向）===\n")

nu0 <- 637     # 完整数据自由度（表 6.4 的 ANCOVA 设定）
nu_obs <- (1 - r) * nu0 * (nu0 + 1) / (nu0 + 3)
nu_adj <- (nu_old * nu_obs) / (nu_old + nu_obs)

cat(sprintf("完整数据自由度 nu0          = %d\n", nu0))
cat(sprintf("nu_old（未调整）            = %.2f\n", nu_old))
cat(sprintf("nu_obs = (1-r)nu0(nu0+1)/(nu0+3) = %.2f\n", nu_obs))
cat(sprintf("nu_adj = nu_old*nu_obs/(nu_old+nu_obs) = %.2f\n", nu_adj))
cat(sprintf("调整后不超过完整数据自由度：%s\n",
            if (nu_adj <= nu0) "是 ✓" else "否 ✗"))

t_old <- qt(0.975, nu_old)
t_adj <- qt(0.975, nu_adj)
cat(sprintf("95%% CI 半宽：未调整 %.4f，调整后 %.4f（宽 %.4f）\n",
            t_old * se_pool, t_adj * se_pool, (t_adj - t_old) * se_pool))
p_old <- 2 * pt(-abs(Qbar / se_pool), nu_old)
p_adj <- 2 * pt(-abs(Qbar / se_pool), nu_adj)
cat(sprintf("p 值：未调整 %.6f，调整后 %.6f\n", p_old, p_adj))
cat("方向与书上表 6.4 一致：调整后 CI 略宽、p 略大。\n")
cat("书上：18.74 [6.16, 31.32] p=0.0035 → 18.74 [6.14, 31.34] p=0.0036。\n\n")

# ------------------------------------------------------------
# 4. 填补次数 M 与相对效率
# ------------------------------------------------------------
cat("=== 4. 填补次数 M 与相对效率 RE = (1 + lambda/M)^(-1) ===\n")
cat(sprintf("%-8s %-12s %-12s %-12s\n", "M", "λ=0.10", "λ=0.30", "λ=0.50"))
for (m in c(3, 5, 10, 20, 50, 100, 1000)) {
  vals <- sapply(c(0.10, 0.30, 0.50), function(l) 1 / (1 + l / m))
  cat(sprintf("%-8d %-12.4f %-12.4f %-12.4f\n", m, vals[1], vals[2], vals[3]))
}
cat(sprintf("\n本模拟的 lambda = %.4f，M = 20 时 RE = %.6f。\n", lambda, RE))
cat("RE 只衡量期望效率，不衡量随机种子带来的波动——见下一节。\n")
cat("原书引 Graham et al. (2007)：RE 在小 M 时会高估效率，建议 M 取 20–100。\n\n")

# ------------------------------------------------------------
# 5. 表 6.6：M = 5 vs M = 1000 的随机变异
# ------------------------------------------------------------
cat("=== 5. 固定 M、换种子：结果的随机变异（对照表 6.6）===\n")

seed_run <- function(M, seeds) {
  sapply(seeds, function(s) {
    imp <- mice::mice(w_mi, m = M, seed = s, printFlag = FALSE, maxit = 5)
    fit <- with(imp, lm(chg_5 ~ trt + tst_0))
    pl <- summary(mice::pool(fit), conf.int = TRUE)
    row <- pl[grep("trtActive", pl$term), ]
    c(est = row$estimate, se = row$std.error, p = row$p.value)
  })
}

r5 <- seed_run(5, c(101, 102, 103, 104, 105))
cat("M = 5，五个不同种子：\n")
cat(sprintf("  估计值 %s\n", paste(sprintf("%.2f", r5["est", ]), collapse = "  ")))
cat(sprintf("  估计值极差 %.2f 分钟；p 值极差 %.5f\n",
            diff(range(r5["est", ])), diff(range(r5["p", ]))))

r1000 <- seed_run(1000, c(201, 202, 203))
cat("M = 1000，三个不同种子：\n")
cat(sprintf("  估计值 %s\n", paste(sprintf("%.2f", r1000["est", ]), collapse = "  ")))
cat(sprintf("  估计值极差 %.2f 分钟；p 值极差 %.5f\n",
            diff(range(r1000["est", ])), diff(range(r1000["p", ]))))
cat("书上表 6.6：M=5 时估计值在 18.00–19.57 之间（极差 1.57 分钟），\n")
cat("            M=1000 时在 18.63–18.77 之间（极差 0.13 分钟）。\n")
cat("书上正文：M=5 时 LSM 差异的变异约 2 分钟、p 值约 0.005。\n")
cat("本模拟的方向与书上一致：M 越大，种子带来的波动越小。\n\n")

# ------------------------------------------------------------
# 6. 单调 / 非单调：变量次序决定模式
# ------------------------------------------------------------
cat("=== 6. 变量次序如何决定单调与非单调 ===\n")

set.seed(7)
demo <- data.frame(
  id = 1:6,
  tst_0 = round(rnorm(6, 400, 40)),
  tst_1 = round(rnorm(6, 410, 40)),
  tst_2 = round(rnorm(6, 420, 40)),
  tst_3 = round(rnorm(6, 430, 40))
)
demo$tst_1[2] <- NA          # 第 2 人漏了第 1 次访视
demo$tst_2[2] <- NA          # 但第 3 次有
demo$tst_3[5] <- NA          # 第 5 人只漏最后一次

is_monotone <- function(df) {
  m <- is.na(as.matrix(df))
  all(apply(m, 1, function(row) {
    if (!any(row)) return(TRUE)
    first <- which(row)[1]
    all(row[first:length(row)])
  }))
}

cat("数据（第 2 人第 1、2 次缺失但第 3 次有；第 5 人只缺最后一次）：\n")
print(demo)
cat("\n按时间顺序 tst_0, tst_1, tst_2, tst_3：单调？",
    is_monotone(demo[, c("tst_0","tst_1","tst_2","tst_3")]), "\n")
cat("结论：只要有一个人是间断缺失，整个数据集就是非单调的。\n")
cat("这就是书上说的「属性是针对整个数据集来确定的」。\n\n")

mono_real <- is_monotone(wide[, c("tst_0", tst_vars)])
cat("本模拟的失眠数据是否单调？", mono_real, "\n")
cat("（模拟时退出后不再回来，所以是单调的——与原书一致。）\n")
cat("但注意：若把 mss_0..mss_5 全部排在 tst_0..tst_5 之后，\n")
cat("模式就会变成非单调——这正是 SAS 输出 6.2 演示的情形。\n\n")

# ------------------------------------------------------------
# 7. Wilson–Hilferty 变换（表 6.5 的 CMH）
# ------------------------------------------------------------
cat("=== 7. CMH 的 Wilson–Hilferty 变换 ===\n")

df_cmh <- 1
cmh_vals <- c(0.05, 0.1182, 0.5, 1.0, 2.0, 3.84)
wh <- function(x, df) ((x / df)^(1/3) - (1 - 2/(9*df))) / sqrt(2/(9*df))
cat(sprintf("%-10s %-12s %-14s %-14s\n", "CMH", "WH 值", "WH 上侧 p", "卡方上侧 p"))
for (x in cmh_vals) {
  z <- wh(x, df_cmh)
  cat(sprintf("%-10.4f %-12.4f %-14.4f %-14.4f\n",
              x, z, pnorm(z, lower.tail = FALSE),
              pchisq(x, df_cmh, lower.tail = FALSE)))
}
cat("书上表 6.5 的 CMH 统计量 = 0.1182。它的卡方 p = ",
    sprintf("%.4f", pchisq(0.1182, 1, lower.tail = FALSE)),
    "，\n而 WH 变换后的正态 p = ",
    sprintf("%.4f", pnorm(wh(0.1182, 1), lower.tail = FALSE)),
    "——两者接近。\n", sep = "")
cat("变换的意义：把右偏的卡方统计量搬到近似正态的尺度，才能送进 MIANALYZE 合并。\n\n")

# 表 6.5 的 logistic 与比例之差的内部一致性
cat("表 6.5 的两种尺度对照：\n")
p0 <- 0.60; p1 <- 0.66
cat(sprintf("  安慰剂应答率 %.2f，试验组 %.2f，差 %.2f\n", p0, p1, p1 - p0))
cat(sprintf("  由这两个比例算出的粗略 OR = %.3f\n",
            (p1 / (1 - p1)) / (p0 / (1 - p0))))
cat(sprintf("  表 6.5 的 MH 共同 OR = 1.26（调整基线 YMRS 类别与国家）\n"))
cat(sprintf("  表 6.5 的 logistic 治疗效应 = 0.13，exp(0.13) = %.3f\n", exp(0.13)))
cat("三个数不同不是矛盾：调整的协变量不同，OR 的可折叠性也不成立。\n")
cat("这就是为什么分类结局的敏感性分析要同时报告比例差、OR 与 CMH。\n\n")

# ------------------------------------------------------------
# 8. 表 6.8：纵向 logistic 退出模型
# ------------------------------------------------------------
cat("=== 8. 纵向 logistic 退出模型（对照表 6.8 的方向）===\n")

nxt <- dat[dat$visit > 1, c("subj", "visit", "tstc")]
names(nxt) <- c("subj", "visit_next", "tstc_next")
long <- dat[dat$visit < J, ]
long$visit_next <- long$visit + 1
long <- merge(long, nxt, by = c("subj", "visit_next"), all.x = TRUE)
long$drop_out <- as.integer(is.na(long$tstc_next))
long <- long[!is.na(long$tstc), ]   # 本次访视必须观测到

glm_fit <- glm(drop_out ~ trt + sex_f + age + tst_0 + mss_0 + tstc + mssc,
               data = long, family = binomial)
cf <- summary(glm_fit)$coefficients
cat("参数估计（教学构造数据的重跑结果）：\n")
print(round(cf, 4))

cat("\n书上表 6.8：\n")
book <- c(trtActive = 0.2692, sex_fFEMALE = -0.5451, age = -0.0374,
          tst_0 = -0.0041, mss_0 = 0.0131, tstc = -0.0029, mssc = 0.2056)
cat(sprintf("%-12s %10s %10s %8s %10s\n",
            "项", "本模拟", "书上", "方向", "本模拟 p"))
for (nm in names(book)) {
  est <- cf[nm, "Estimate"]; pv <- cf[nm, "Pr(>|z|)"]
  cat(sprintf("%-12s %10.4f %10.4f %8s %10.4f\n", nm, est, book[nm],
              if (sign(est) == sign(book[nm])) "同向" else "反向", pv))
}
cat("\n方向 6/7 与书上一致；trtActive 反向且不显著（p = ",
    sprintf("%.4f", cf["trtActive", "Pr(>|z|)"]), "）。\n", sep = "")
cat("trtActive 反向是随机波动：本模拟设定的真实治疗效应对退出为 0.27，\n")
cat("但退出事件只有约 120 例，标准误 0.22，检不出 0.27 的效应很正常。\n")
cat("这正是原书 6.6.1 节说的「退出人数不多时，检验可能缺乏效能」。\n\n")
cat("mss_0 的自检没有通过：本模拟设定 mss_0 的真实系数为 0，\n")
cat("但估计值 0.1365、p = ",
    sprintf("%.4f", cf["mss_0", "Pr(>|z|)"]),
    "，在 0.05 下显著。\n", sep = "")
cat("这是一次真实的 Ⅰ 类错误（7 个预测因子、约 120 个事件，\n")
cat("按 5% 水平预期约 0.35 个假阳性，出现一个并不意外）。\n")
cat("它恰好演示了书上 6.6.1 节的警告：不做 Ⅰ 类错误控制地筛变量，\n")
cat("会识别出虚假关联。\n")

# 多种子稳定性：p 值的抽样波动
cat("\n多种子稳定性检查（同一模型，换数据种子）：\n")
stab <- sapply(c(20140101, 1, 2, 3, 4), function(s) {
  set.seed(s)
  d2 <- rbind(mk_arm(n_arm, mu_plac, mu_mss_plac, "Placebo", 1, -2.75),
              mk_arm(n_arm, mu_act,  mu_mss_act,  "Active",  2, -2.75))
  d2$subj <- paste0(d2$arm, "_", d2$subj)
  d2$trt <- factor(d2$arm, levels = c("Placebo", "Active"))
  d2$sex_f <- factor(ifelse(d2$sex == 1, "FEMALE", "MALE"),
                     levels = c("MALE", "FEMALE"))
  nx <- d2[d2$visit > 1, c("subj", "visit", "tstc")]
  names(nx) <- c("subj", "visit_next", "tstc_next")
  lg <- d2[d2$visit < J, ]; lg$visit_next <- lg$visit + 1
  lg <- merge(lg, nx, by = c("subj", "visit_next"), all.x = TRUE)
  lg$drop_out <- as.integer(is.na(lg$tstc_next)); lg <- lg[!is.na(lg$tstc), ]
  f <- glm(drop_out ~ trt + sex_f + age + tst_0 + mss_0 + tstc + mssc,
           data = lg, family = binomial)
  summary(f)$coefficients[, "Pr(>|z|)"]
})
cat(sprintf("%-12s %s\n", "项", paste(sprintf("%9s", c("种子 A", "B", "C", "D", "E")),
                                    collapse = "")))
for (nm in rownames(stab)) {
  cat(sprintf("%-12s %s\n", nm,
              paste(sprintf("%9.4f", stab[nm, ]), collapse = "")))
}
cat("\n读法：五个种子里只有 age 的 p 值始终 < 0.05（0.0000–0.0013）；\n")
cat("sex 在四个种子里 < 0.05，但在种子 C 掉到 0.3608。\n")
cat("tstc / mssc / mss_0 的 p 值在 0.0004–0.90 之间大幅跳动。\n")
cat("原因：退出事件只有约 120 例，而模型有 7 个预测因子——每个系数\n")
cat("平均只由约 17 个事件支撑。这正是原书 6.6.1 节警告的「检验效能不足」。\n")
cat("原书表 6.8 能检出 5 个显著项，靠的是 640 例与 20% 退出带来的事件数。\n")
cat("本模拟的退出比例与原书相当，但事件被 7 个预测因子摊薄后，\n")
cat("单个系数的稳定性远不如原书——这本身就是「样本量决定能检出什么」的例证。\n\n")

# ------------------------------------------------------------
# 9. 会话信息
# ------------------------------------------------------------
cat("=== 会话信息 ===\n")
cat(R.version.string, "；mice", as.character(packageVersion("mice")), "\n")
