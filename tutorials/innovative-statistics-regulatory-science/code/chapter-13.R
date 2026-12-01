# 第 13 章 教学实现：自适应试验设计
# 这不是原书代码或 SAS 输出；所有模拟均为教学构造。
cat("R version:", R.version.string, "\n\n")

## 1. 表 13.1 转录与算术
cat("== 1. 表 13.1 转录（教学核对，不重算原书模拟） ==\n")
tab <- data.frame(
  design = c("3+3 TER", "3+3 STER", "CRM"),
  N = c(15.23, 17.59, 13.82),
  DLT = c(2.8, 3.2, 3.2),
  MTD = c(1.94, 1.70, 2.33),
  SD = c(0.507, 0.499, 0.451),
  Pcorrect = c(0.392, 0.208, 0.696)
)
print(tab, row.names = FALSE)
cat("书表：TER 15.23/2.8/1.94(.507)/.392；STER 17.59/3.2/1.70(.499)/.208；",
    "CRM 13.82/3.2/2.33(.451)/.696。\n")
cat("原书未给毒性与剂量反应模型、CRM 先验/骨架、队列大小与停止规则，",
    "因此 5,000 次模拟不可独立复现（问题 177）。\n\n")

## 2. 多发性骨髓瘤示例：Bonferroni 与样本量
cat("== 2. 例 13.3 的 Bonferroni 与样本量 ==\n")
m <- 5
cat("5 臂两两比较数 =", choose(m, 2), "；书里说 nine comparisons，",
    "对应 alpha = .05/9 =", round(.05/9, 5), "（书 .0055）\n")
cat("若按 10 个两两比较，alpha = .05/10 =", round(.05/10, 5),
    "；书里的 9 与 5 臂的 10 对不一致（问题 178）\n")
n_arm <- function(p1, p2, alpha, power) {
  za <- qnorm(1 - alpha / 2); zb <- qnorm(power)
  pbar <- (p1 + p2) / 2
  (za * sqrt(2 * pbar * (1 - pbar)) +
     zb * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
}
n9 <- n_arm(.4, .6, .05/9, .91); n10 <- n_arm(.4, .6, .05/10, .91)
cat("p1=.4, p2=.6, power=.91：按 alpha=.05/9，每组 n =", round(n9, 2),
    "→", ceiling(n9), "；5 臂总数 =", 5 * ceiling(n9), "\n")
cat("按 alpha=.05/10，每组 n =", round(n10, 2), "→", ceiling(n10),
    "；5 臂总数 =", 5 * ceiling(n10), "\n")
cat("书：209/组，共 1,045；与 alpha=.05/9 的复算一致。\n")
cat("自适应：250（第一阶段）+ 150（第二阶段）= 400，不是书里的 500（问题 179）。\n\n")

## 3. HCV 无缝 II/III 期的算术
cat("== 3. 例 13.4 的算术核对 ==\n")
s1 <- 120; s2 <- 268
cat("Stage 1 = 4 臂 × 30 =", s1, "；Stage 2 = 2 臂 × 134 =", s2,
    "；合计 =", s1 + s2, "（书 388）\n")
cat("15% 脱落后的可评估数 ≈", round((s1 + s2) * .85, 1),
    "；选中剂量臂 30+134 =", 30 + 134, "，两臂 =", 2 * (30 + 134), "\n")
cat("书页 359 又说 'overall total of 306 subjects'：306 与 388、328、330 都不一致",
    "（问题 180）。\n\n")

## 4. NHL 示例：Schoenfeld 事件数与效能
cat("== 4. 例 13.2 的 NHL 设计核对 ==\n")
hr <- 7.8 / 10
events <- 4 * (qnorm(.975) + qnorm(.82))^2 / log(hr)^2
cat("HR = 7.8/10 =", round(hr, 4), "；log HR =", round(log(hr), 4),
    "；82% 效能所需事件数 =", round(events, 1), "\n")
lambda_c <- log(2) / 7.8; lambda_t <- log(2) / 10
pevent <- function(lambda, accrual = 9, total = 23) {
  1 - exp(-lambda * total) * (exp(lambda * accrual) - 1) / (lambda * accrual)
}
pc <- pevent(lambda_c); pt <- pevent(lambda_t)
cat("23 个月总研究期、9 个月均匀入组的事件概率：对照",
    round(pc, 4), "，试验", round(pt, 4), "\n")
D <- 375 * (pc + pt)
cat("375/组预期事件数 =", round(D, 1), "；对应效能 ≈",
    round(pnorm(sqrt(D) * abs(log(hr)) / 2 - qnorm(.975)), 4), "\n")
cat("82% 效能约需", ceiling(events), "个事件；375/组给约",
    round(pnorm(sqrt(D) * abs(log(hr)) / 2 - qnorm(.975)), 2),
    "效能，与书里的 82% 接近（事件数近似与设计细节可解释差异）。\n\n")

## 5. 教学模拟：3+3 TER、STER 与简化 CRM
cat("== 5. 教学模拟：剂量递增设计（教学构造，不是表 13.1 的复现） ==\n")
doses <- c(0.5, 1, 1.6, 2.5, 3.5, 4.7)
# 真实毒性：logit(p) = a + b log(d)，令 p(3.5)=1/3, p(0.5)=0.05
b <- (qlogis(1/3) - qlogis(.05)) / (log(3.5) - log(.5))
a <- qlogis(1/3) - b * log(3.5)
ptrue <- plogis(a + b * log(doses))
cat("教学毒性曲线（p at doses）：\n"); print(round(ptrue, 3))
cat("真实 MTD 定义为 p 最接近 1/3 的剂量：", doses[which.min(abs(ptrue - 1/3))], "\n\n")

sim_ter <- function(nsim = 5000, seed = 20261117) {
  set.seed(seed)
  out <- t(replicate(nsim, {
    j <- 2; N <- 0; DLT <- 0; mtd <- NA; visited <- c()
    repeat {
      y3 <- rbinom(1, 3, ptrue[j]); N <- N + 3; DLT <- DLT + y3
      visited <- c(visited, j)
      if (y3 >= 2) {              # 3 人中 ≥2 DLT：停止
        mtd <- if (j > 1) j - 1 else 1; break
      }
      if (y3 == 1) {              # 扩至 6 人
        y6 <- rbinom(1, 3, ptrue[j]); N <- N + 3; DLT <- DLT + y6
        if (y6 >= 1) {            # 6 人中 ≥2 DLT：停止
          mtd <- if (j > 1) j - 1 else 1; break
        }
      }
      if (j == length(doses)) { mtd <- length(doses); break }
      j <- j + 1
    }
    c(N = N, DLT = DLT, MTD = doses[mtd])
  }))
  c(N = mean(out[, "N"]), DLT = mean(out[, "DLT"]),
    MTD = mean(out[, "MTD"]), SD = sd(out[, "MTD"]),
    Pcorrect = mean(abs(out[, "MTD"] - 3.5) < 1e-9))
}

sim_crm <- function(nsim = 5000, seed = 20261117, maxN = 18) {
  set.seed(seed)
  skeleton <- c(.05, .10, .16, .25, .33, .42)
  alpha_grid <- seq(-2, 2, by = .05)
  out <- t(replicate(nsim, {
    j <- 1; N <- 0; DLT <- 0; y <- rep(0, 6); nn <- rep(0, 6)
    repeat {
      y3 <- rbinom(1, 3, ptrue[j]); N <- N + 3; DLT <- DLT + y3
      y[j] <- y[j] + y3; nn[j] <- nn[j] + 3
      # 后验 over alpha
      loglik <- sapply(alpha_grid, function(al) {
        p <- skeleton^exp(al)
        sum(dbinom(y, nn, p, log = TRUE))
      })
      w <- exp(loglik - max(loglik)); w <- w / sum(w)
      alhat <- sum(w * alpha_grid)
      phat <- skeleton^exp(alhat)
      cand <- max(1, j - 1):min(6, j + 1)   # 不允许跳级
      rec <- cand[which.min(abs(phat[cand] - 1/3))]
      if (N >= maxN || (nn[rec] >= 6 && rec == j)) { mtd <- rec; break }
      j <- rec
    }
    c(N = N, DLT = DLT, MTD = doses[mtd])
  }))
  c(N = mean(out[, "N"]), DLT = mean(out[, "DLT"]),
    MTD = mean(out[, "MTD"]), SD = sd(out[, "MTD"]),
    Pcorrect = mean(abs(out[, "MTD"] - 3.5) < 1e-9))
}

ter <- sim_ter()
crm <- sim_crm()
res <- rbind(TER = ter, CRM = crm)
print(round(res, 3))
cat("\n读法：本模拟只用于演示『方法选择会改变 MTD 估计与正确选择概率』，",
    "数值不能与表 13.1 对齐；原书的毒性模型与 CRM 细节未给全。\n")
cat("TER 往往低估 MTD（本模拟 TER 平均 MTD =", round(ter["MTD"], 2),
    "，真实 3.5）；CRM 更接近（", round(crm["MTD"], 2),
    "），但本模拟的 CRM 用了更多患者（", round(crm["N"], 1),
    " vs ", round(ter["N"], 1), "），因为停止规则设得保守（最多 18 例）。",
    "书里的 CRM 平均 13.8 例，说明结果对停止规则/先验很敏感。\n\n")

## 6. 一个最小的人体试验模拟：移动目标人群
cat("== 6. 移动目标人群的偏倚演示（教学构造） ==\n")
set.seed(20261117)
# 两阶段：第一阶段人群均值 0.2，第二阶段因入排标准改变均值 0.6；
# 若仍按原总体 0.2 做推断，估计会偏向 0.4。
n1 <- 100; n2 <- 100; sd0 <- 1
x1 <- rnorm(n1, .2, sd0); x2 <- rnorm(n2, .6, sd0)
z_naive <- mean(c(x1, x2)) / (sd0 * sqrt(1/(n1 + n2)))
z_stage <- (mean(x2) - .2) / (sd0 * sqrt(1/n2))
cat("合并两阶段均值 =", round(mean(c(x1, x2)), 3),
    "；按原总体 H0: mu=0.2 的 z =", round(z_naive, 3), "\n")
cat("只看第二阶段相对原总体的 z =", round(z_stage, 3),
    "；两者差异说明入排标准改变会改变目标人群（见 13.4.1）。\n")
cat("注意：这是一个示意，不是原书模拟；原书的移动目标人群模型更复杂。\n\n")
cat("== 完 ==\n")
