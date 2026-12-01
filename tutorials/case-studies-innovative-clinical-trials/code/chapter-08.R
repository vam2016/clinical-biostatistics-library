# ============================================================
# 第 8 章 深度学习构造统计量及其在自适应设计中的应用
# 复算脚本（R 4.6.0 实跑）
#
# 原书数据：表 8.1、表 8.2（印刷 153–154）。
# 本脚本做三件事：
#   1. 逐格转录表 8.1/8.2，并复算 DNN 相对 WS/UWS 的百分点差；
#   2. 复算 RABR/MUSEC 的设计算术与训练规模；
#   3. 用一个“教学代理”演示“学统计量 + 校准临界值”的机制。
#
# 重要声明：
#   原书没有给出 DNN 权重、训练代码、模拟种子或受试者级数据，
#   本机也没有 torch/keras。第 3 部分用 nnet 浅层网络 + 逻辑回归式
#   临界值模型，只是一个教学代理；它不是原书 DNN，不能把输出
#   当作表 8.1/8.2 的复现。表 8.1/8.2 的数字只做转录与差值复算。
# ============================================================

cat("== 1. 表 8.1：RABR 的 Ⅰ 类错误与功效（印刷 153）==\n")
# 上半：H0 下两组共同 theta
t81_type1 <- data.frame(
  theta1 = c(0.37, 0.47, 0.57),
  theta2 = c(0.37, 0.47, 0.57),
  DNN = c(5.1, 4.8, 4.8),
  WS  = c(5.1, 5.1, 5.1),
  UWS = c(3.6, 3.3, 3.7)
)
# 下半：H1 下 theta1=0.47
t81_power <- data.frame(
  theta1 = c(0.47, 0.47, 0.47),
  theta2 = c(0.58, 0.60, 0.62),
  DNN = c(83.0, 92.4, 97.2),
  WS  = c(81.9, 91.8, 96.9),
  UWS = c(80.0, 90.6, 96.3)
)
cat("Ⅰ 类错误（%）：\n"); print(t81_type1, row.names = FALSE)
cat("功效（%）：\n");       print(t81_power, row.names = FALSE)
cat(sprintf("DNN-WS 逐点：%s pp\n",
            paste(sprintf("%+.1f", t81_power$DNN - t81_power$WS), collapse = " / ")))
cat(sprintf("DNN-UWS 逐点：%s pp\n",
            paste(sprintf("%+.1f", t81_power$DNN - t81_power$UWS), collapse = " / ")))
cat("读法：DNN 三行都最高；WS 的 Ⅰ 类错误约 5.1%，UWS 只有 3.3–3.7%，\n")
cat("      所以 UWS 的低功效有一部分来自保守，而不是统计量本身“更差”。\n")

cat("\n== 2. 表 8.2：MUSEC 的 Ⅰ 类错误与功效（印刷 154）==\n")
t82_type1 <- data.frame(
  theta1 = c(0.17, 0.27, 0.37, 0.47),
  theta2 = c(0.17, 0.27, 0.37, 0.47),
  DNN = c(4.9, 5.1, 4.9, 4.9),
  WS  = c(5.0, 5.0, 5.0, 5.0),
  UWS = c(4.5, 4.8, 4.8, 5.2)
)
t82_power <- data.frame(
  theta1 = c(0.27, 0.27, 0.27),
  theta2 = c(0.39, 0.40, 0.41),
  DNN = c(87.4, 91.3, 93.8),
  WS  = c(82.9, 85.9, 88.2),
  UWS = c(83.6, 86.4, 88.5)
)
cat("Ⅰ 类错误（%）：\n"); print(t82_type1, row.names = FALSE)
cat("功效（%）：\n");       print(t82_power, row.names = FALSE)
cat(sprintf("DNN-WS 逐点：%s pp\n",
            paste(sprintf("%+.1f", t82_power$DNN - t82_power$WS), collapse = " / ")))
cat(sprintf("DNN-UWS 逐点：%s pp\n",
            paste(sprintf("%+.1f", t82_power$DNN - t82_power$UWS), collapse = " / ")))
cat("注意：theta2=0.39 时 UWS 83.6% > WS 82.9%，但 DNN 87.4% 仍最高；\n")
cat("      表题“DNN consistently higher”指的是 DNN 对两者，不是 WS 一定优于 UWS。\n")
cat("      表题中的 0.034 是统计量尺度上的临界值，不是 alpha=0.034。\n")

cat("\n== 3. RABR 设计算术（印刷 152–153）==\n")
# 预热 400，1:1；促效第二阶段 400，2:1；无效第二阶段 40，1:1
cat("预热期：治疗 200，安慰剂 200。\n")
cat("促效分支：第二阶段治疗=400*2/3≈267，安慰剂≈133；\n")
cat(sprintf("          总 N=800；最终治疗=%d，安慰剂=%d。\n", 200 + round(400*2/3), 200 + (400 - round(400*2/3))))
cat("无效分支：第二阶段 20/20；总 N=440；最终 220/220。\n")
cat("注意：2:1 只在第二阶段启用；400/40 是第二阶段样本量，不是总样本量。\n")
# R1/R2 只看量级，不冒充原书公式
p1 <- 0.47; p2 <- 0.60; n1h <- 200
se_raw <- sqrt(p1*(1-p1)/n1h + p2*(1-p2)/n1h)
cat(sprintf("量级直觉（不是原书 R1/R2 公式）：率差 %.2f，二项标准误约 %.4f，\n",
            p2-p1, se_raw))
cat(sprintf("  标准化差约 %.2f 个标准误，远大于 1.9；H0 下差约 0，通常不触发。\n",
            (p2-p1)/se_raw))
cat("  实施时必须按 Zhan et al. (2021) 的标准化应答率定义，不能直接用这个近似。\n")

cat("\n== 4. DNN 训练规模 ==\n")
A <- 500; B0 <- 1e4; B1 <- 1e4; Bp <- 1e6
cat(sprintf("TS-DNN 训练数据集：A*(B0+B1)=%d*%d=%g\n", A, B0+B1, A*(B0+B1)))
cat(sprintf("若每个数据集平均 600 例：约 %.2e 患者人次。\n", 600*A*(B0+B1)))
cat(sprintf("CV-DNN 若 B'=%g 按每个参数组：A*B'=%g；若 B' 是总计：%g。\n",
            Bp, A*Bp, Bp))
cat("原书没有说明 B' 的口径；两种读法都说明算力成本很高。\n")

cat("\n== 5. 教学代理：两阶段 RABR（不是原书 DNN）==\n")
suppressPackageStartupMessages(library(nnet))
set.seed(20260808)

sim_one <- function(theta1, theta2, M = 400, n2go = 400, n2stop = 40) {
  n1h <- M / 2
  y1 <- rbinom(1, n1h, theta1); y2 <- rbinom(1, n1h, theta2)
  p1 <- y1 / n1h; p2 <- y2 / n1h
  pp <- (y1 + y2) / (2 * n1h)
  v <- max(pp * (1 - pp) / n1h, 1e-9)
  # 教学代理的“标准化”差值；不是原书 R1/R2
  R1 <- (p1 - pp) / sqrt(v)
  R2 <- (p2 - pp) / sqrt(v)
  go <- (R2 - R1) > 1.9
  if (go) {
    n2t <- round(2 * n2go / 3); n2p <- n2go - n2t
  } else {
    n2t <- n2stop / 2; n2p <- n2stop / 2
  }
  y1b <- rbinom(1, n2p, theta1); y2b <- rbinom(1, n2t, theta2)
  n1tot <- n1h + n2p; n2tot <- n1h + n2t
  f1 <- (y1 + y1b) / n1tot; f2 <- (y2 + y2b) / n2tot
  z1 <- (p2 - p1) / sqrt(max(p1 * (1 - p1) / n1h + p2 * (1 - p2) / n1h, 1e-9))
  z2 <- (y2b / n2t - y1b / n2p) /
        sqrt(max((y1b / n2p) * (1 - y1b / n2p) / n2p +
                 (y2b / n2t) * (1 - y2b / n2t) / n2t, 1e-9))
  zu <- (f2 - f1) / sqrt(max(f1 * (1 - f1) / n1tot + f2 * (1 - f2) / n2tot, 1e-9))
  zw <- (z1 + z2) / sqrt(2)
  c(p1 = p1, p2 = p2, p1b = y1b / n2p, p2b = y2b / n2t,
    n1b = n2p, n2b = n2t, theta1hat = f1,
    zu = zu, zw = zw, go = as.numeric(go))
}
make_rows <- function(theta1, theta2, B) t(replicate(B, sim_one(theta1, theta2)))

# 训练代理：A=300 组参数，每组 H0/H1 各 30 个数据集
Atr <- 300; B0tr <- 30; B1tr <- 30; delta <- 0.13
tr <- matrix(NA, 0, 11)
for (a in 1:Atr) {
  th1 <- runif(1, 0.15, 0.80)
  th2n <- th1
  th2a <- min(0.95, th1 + delta)
  tr <- rbind(tr,
              cbind(make_rows(th1, th2n, B0tr), y = 0),
              cbind(make_rows(th1, th2a, B1tr), y = 1))
}
colnames(tr) <- c("p1","p2","p1b","p2b","n1b","n2b",
                  "theta1hat","zu","zw","go","y")
trd <- as.data.frame(tr)
feat <- c("p1","p2","p1b","p2b","n1b","n2b")
mu <- sapply(trd[feat], mean); sdv <- sapply(trd[feat], sd)
trs <- trd; trs[feat] <- scale(trd[feat])
fit <- nnet(y ~ p1 + p2 + p1b + p2b + n1b + n2b,
            data = trs, size = 10, decay = 0.01, maxit = 400,
            entropy = TRUE, trace = FALSE)
qfun <- function(pr) {
  pr <- pmin(pmax(pr, 1e-6), 1 - 1e-6)
  log(pr / (1 - pr))
}

# 校准代理：每组参数 500 个 H0 数据集，标签取其统计量的 95% 分位
cvdat <- data.frame(theta1 = numeric(0), cv = numeric(0))
for (a in 1:Atr) {
  th1 <- runif(1, 0.15, 0.80)
  rr <- as.data.frame(make_rows(th1, th1, 500))
  rr[feat] <- scale(rr[feat], center = mu, scale = sdv)
  cvdat <- rbind(cvdat, data.frame(
    theta1 = th1,
    cv = quantile(qfun(predict(fit, rr, type = "raw")[, 1]), 0.95, names = FALSE)
  ))
}
cvfit <- lm(cv ~ splines::ns(theta1, df = 4), data = cvdat)

eval_scen <- function(th1, th2, R = 1000) {
  rr <- as.data.frame(make_rows(th1, th2, R))
  rrs <- rr; rrs[feat] <- scale(rr[feat], center = mu, scale = sdv)
  q <- qfun(predict(fit, rrs, type = "raw")[, 1])
  cvpred <- predict(cvfit, newdata = data.frame(theta1 = rr$theta1hat))
  c(ML = mean(q > cvpred),
    WS = mean(rr$zw > qnorm(0.95)),
    UWS = mean(rr$zu > qnorm(0.95)))
}
cat("代理结果（R=1000/情景；只演示机制，不可与表 8.1 对照）：\n")
for (th in c(0.37, 0.47, 0.57)) {
  s <- eval_scen(th, th)
  cat(sprintf("H0  theta=%.2f：ML %.3f, WS %.3f, UWS %.3f\n",
              th, s["ML"], s["WS"], s["UWS"]))
}
for (th2 in c(0.58, 0.60, 0.62)) {
  s <- eval_scen(0.47, th2)
  cat(sprintf("H1  theta1=0.47, theta2=%.2f：ML %.3f, WS %.3f, UWS %.3f\n",
              th2, s["ML"], s["WS"], s["UWS"]))
}
cat("说明：代理的 H1 增量固定 0.13，校准用 ns(theta1, df=4)，临界值依赖 theta1；\n")
cat("      这些都不是原书 DNN 的设定。代理的 Ⅰ 类错误在 3.7–4.9%，也没有精确到 5%；\n")
cat("      因此它只能说明“设计专用统计量 + 独立校准”的流程，不能证明原书数字。\n")

cat("\n== 6. 教学玩具：固定阈值 vs 随参数校准 ==\n")
# 零假设统计量 S ~ N(0, sigma^2(theta))；sigma=1+3*(theta-0.47)^2
sigma_fun <- function(th) 1 + 3 * (th - 0.47)^2
z95 <- qnorm(0.95)
cat("训练 theta=0.47 的单侧 95% 阈值，套到不同测试 theta：\n")
for (th in c(0.17, 0.27, 0.37, 0.47, 0.57)) {
  c_fixed <- z95 * sigma_fun(0.47)
  typeI <- 1 - pnorm(c_fixed / sigma_fun(th))
  c_cv <- z95 * sigma_fun(th)
  typeI_cv <- 1 - pnorm(c_cv / sigma_fun(th))
  cat(sprintf("  theta_test=%.2f：固定阈值 %.3f -> Ⅰ 类错误 %.1f%%；CV 阈值 %.3f -> %.1f%%\n",
              th, c_fixed, 100 * typeI, c_cv, 100 * typeI_cv))
}
cat("读法：训练/测试参数不同时固定阈值会偏离 5%；CV-DNN 相当于按测试参数重新校准。\n")
cat("      这是教学构造，不是原书 TS-DNN 的真实零分布。\n")

cat("\n完成。表 8.1/8.2 为原书转录；代理与玩具均明确标注，不冒充原书结果。\n")
