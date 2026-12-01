# 第 21 章 专题：导论与概述
# 教学实现，不是原书代码。第 21 章没有数值表格，也没有受试者级数据；
# 下面三段都是教学构造，只用来把 21.2-21.4 的三个论断变成可复算的数字。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2101)

cat("== 1. 设计权重 vs 缺失数据权重（21.3）==\n")
# 教学构造：两个层，层内结局均值已知；抽样不等概率，应答率可不同。
# 总体：A 层 800 人、均值 10；B 层 200 人、均值 20。真实总体均值 12。
# 样本：每层抽 40 人。设计权重 dA=800/40=20，dB=200/40=5。
N_A <- 800; N_B <- 200; nA <- 40; nB <- 40
yA <- 10; yB <- 20
dA <- N_A/nA; dB <- N_B/nB
cat(sprintf("设计权重：A 层 %.0f，B 层 %.0f；真实总体均值 %.1f\n", dA, dB, (N_A*yA+N_B*yB)/(N_A+N_B)))
cat("情景        rA   rB   未加权   仅设计权重  最终权重   应答权重(A,B)\n")
scen <- data.frame(rA=c(0.4,0.8,0.6,1.0), rB=c(0.8,0.4,0.6,1.0))
for (i in seq_len(nrow(scen))) {
  rA <- scen$rA[i]; rB <- scen$rB[i]
  mA <- nA*rA; mB <- nB*rB                 # 层内应答人数
  un <- (mA*yA + mB*yB)/(mA+mB)
  de <- (mA*dA*yA + mB*dB*yB)/(mA*dA + mB*dB)
  fu <- (mA*(dA/rA)*yA + mB*(dB/rB)*yB)/(mA*(dA/rA) + mB*(dB/rB))
  cat(sprintf("%.1f/%.1f       %.2f %.2f   %6.3f   %8.3f   %7.3f   (%.2f, %.2f)\n",
              rA, rB, rA, rB, un, de, fu, 1/rA, 1/rB))
}
cat("读法：只要两层的应答率不同，仅用设计权重就有偏；把设计权重再乘以\n")
cat("      层内应答权重的倒数（即用 N_h/n_h 的最终权重），在层内应答同质的\n")
cat("      教学设定下精确回到 12。设计权重已知，应答权重必须从数据估计。\n\n")

cat("== 2. 临床试验：完整病例、LOCF、MAR-MI 与 delta-MI（21.2）==\n")
# 教学构造：两臂、基线 y0、终点 y1；退出概率同时依赖未观测的 y1 残差和臂别。
# 真实治疗效应 = 0.5。MAR-MI 以 y0 与臂别为条件，无法恢复对 y1 残差的依赖；
# delta-MI 给缺失者的填补值加 0.5，用来演示「主分析 + 敏感性分析」的分工。
rubin <- function(est, se) {
  m <- mean(est); W <- mean(se^2); B <- var(est)
  c(est=m, se=sqrt(W + (1 + 1/length(est))*B))
}
run_trial <- function(n=600, R=200, delta=0.5) {
  cc <- locf <- mi <- dmi <- numeric(R)
  for (r in seq_len(R)) {
    arm <- rep(0:1, each=n)
    y0 <- rnorm(2*n)
    mu <- 0.3 + 0.5*arm + 0.6*y0
    y1 <- mu + rnorm(2*n, 0, 0.8)
    p <- plogis(-1.5 + 1.1*(y1-mu) + 0.7*arm)
    obs <- runif(2*n) > p
    cc[r] <- coef(lm(y1[obs] ~ arm[obs] + y0[obs]))[2]
    ylocf <- ifelse(obs, y1, y0)
    locf[r] <- coef(lm(ylocf ~ arm + y0))[2]
    est <- se <- est2 <- se2 <- numeric(10)
    for (k in 1:10) {
      yk <- y1; yk2 <- y1
      for (a in 0:1) {
        idx <- which(arm == a)
        fit <- lm(y1 ~ y0, data=data.frame(y1=y1[idx][obs[idx]], y0=y0[idx][obs[idx]]))
        miss <- idx[!obs[idx]]
        if (length(miss)) {
          pred <- predict(fit, newdata=data.frame(y0=y0[miss]))
          noise <- rnorm(length(miss), 0, summary(fit)$sigma)
          yk[miss] <- pred + noise
          yk2[miss] <- pred + noise + delta
        }
      }
      f1 <- lm(yk ~ arm + y0); est[k] <- coef(f1)[2]; se[k] <- sqrt(vcov(f1)[2,2])
      f2 <- lm(yk2 ~ arm + y0); est2[k] <- coef(f2)[2]; se2[k] <- sqrt(vcov(f2)[2,2])
    }
    mi[r] <- rubin(est, se)[1]; dmi[r] <- rubin(est2, se2)[1]
  }
  data.frame(method=c("完整病例 CC", "LOCF", "MAR 多重填补", "delta-MI (delta=0.5)"),
             est=c(mean(cc), mean(locf), mean(mi), mean(dmi)),
             mcse=c(sd(cc), sd(locf), sd(mi), sd(dmi))/sqrt(R))
}
tr <- run_trial()
cat(sprintf("200 次重复，每次两臂各 600 人；真实效应 0.500，退出率约 25.8%%\n"))
cat("方法                     平均估计   Monte Carlo SE\n")
for (i in seq_len(nrow(tr))) cat(sprintf("%-24s %8.3f   %.3f\n", tr$method[i], tr$est[i], tr$mcse[i]))
cat("读法：CC 与 MAR-MI 都低估约 0.07；LOCF 低估约 0.23；给缺失者加 0.5 的\n")
cat("      delta-MI 回到 0.49。工具本身不保证正确，关键是主分析假定 + 敏感性分析。\n\n")

cat("== 3. 模型诊断：只看观测残差 vs 完成数据残差（21.4）==\n")
# 教学构造：真实均值是二次曲线；缺失概率依赖 x（MAR）。
# 拟合线性模型。观测残差按 x 四分位显示 U 形。
# 用线性模型填补缺失值，会把 U 形压扁；用二次模型填补，才保留原来的弯曲。
n <- 800
x <- runif(n); y <- 2*x^2 + rnorm(n, 0, 0.45)
obs <- runif(n) > plogis(-1 + 2*x)
d <- data.frame(y=y, x=x)
fit1 <- lm(y ~ x, data=d, subset=obs); sig1 <- summary(fit1)$sigma
miss <- which(!obs)
yimp1 <- y; yimp1[miss] <- predict(fit1, newdata=data.frame(x=x[miss])) + rnorm(length(miss), 0, sig1)
fit2 <- lm(y ~ x + I(x^2), data=d, subset=obs); sig2 <- summary(fit2)$sigma
yimp2 <- y; yimp2[miss] <- predict(fit2, newdata=data.frame(x=x[miss])) + rnorm(length(miss), 0, sig2)
qobs <- cut(x[obs], quantile(x, 0:4/4), include.lowest=TRUE)
qall <- cut(x, quantile(x, 0:4/4), include.lowest=TRUE)
cat(sprintf("观测比例 %.1f%%；线性拟合斜率 %.3f，R2 %.3f\n", 100*mean(obs), coef(fit1)[2], summary(fit1)$r.squared))
cat("按 x 四分位的残差均值（从低 x 到高 x）：\n")
cat("  仅观测数据：      ", paste(sprintf("% .3f", tapply(resid(fit1), qobs, mean)), collapse="  "), "\n")
cat("  完成数据/线性填补：", paste(sprintf("% .3f", tapply(resid(lm(yimp1 ~ x)), qall, mean)), collapse="  "), "\n")
cat("  完成数据/二次填补：", paste(sprintf("% .3f", tapply(resid(lm(yimp2 ~ x)), qall, mean)), collapse="  "), "\n")
cat(sprintf("残差与 x^2 的相关：观测 %.3f；线性填补 %.3f；二次填补 %.3f\n",
            cor(resid(fit1), x[obs]^2), cor(resid(lm(yimp1 ~ x)), x^2), cor(resid(lm(yimp2 ~ x)), x^2)))
amp <- function(v) diff(range(v))
cat(sprintf("四分位残差均值的振幅：观测 %.3f；线性填补 %.3f；二次填补 %.3f\n",
            amp(tapply(resid(fit1), qobs, mean)),
            amp(tapply(resid(lm(yimp1 ~ x)), qall, mean)),
            amp(tapply(resid(lm(yimp2 ~ x)), qall, mean))))
cat("读法：完成数据诊断图是否看得出弯曲，取决于填补模型。线性填补把填补\n")
cat("      值放在一条直线上，会系统性地抹掉模型没拟合到的结构。\n")
cat("\n全部完成。只使用 base R；所有数据均为教学构造，不是原书数据。\n")
