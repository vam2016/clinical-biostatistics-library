# 第8章：教学用虚构数据；仅使用 base R。非临床设计建议。
cat(R.version.string, '\n')
N <- 400; m <- 20; rho <- 0.05
DE <- 1 + (m - 1) * rho
cat('Equal-cluster design effect and approximate effective N:', DE, N/DE, '\n')
A <- c(10,20,30); B <- c(12,23,31)
d <- B-A
cat('Blocked mean difference, paired SE, unpaired SE:', mean(d), sd(d)/sqrt(3), sqrt(var(A)/3+var(B)/3), '\n')
print(t.test(d)$conf.int)
est <- -0.04; se <- 0.03/qnorm(0.975); margin <- 0.10
ci95 <- est + c(-1,1)*qnorm(0.975)*se
ci90 <- est + c(-1,1)*qnorm(0.95)*se
cat('95% CI:', ci95, '; 90% CI:', ci90, '\n')
cat('NI at one-sided .025:', ci95[1] > -margin, '; inferiority at two-sided .05:', ci95[2] < 0, '\n')
cat('Equivalence TOST at .05:', ci90[1] > -margin && ci90[2] < margin, '\n')
# 独立正态半程增量，两个单侧检验；不是正式序贯方案。
set.seed(20261017)
nsim <- 100000L
z1 <- rnorm(nsim); z2 <- rnorm(nsim)
zfinal <- (z1+z2)/sqrt(2)
crit <- qnorm(0.975); crit_bonf <- qnorm(1-0.025/2)
reject <- list(final_only=zfinal>crit,
               unadjusted_two_looks=z1>crit | zfinal>crit,
               bonferroni_two_looks=z1>crit_bonf | zfinal>crit_bonf)
for (name in names(reject)) {
  p <- mean(reject[[name]])
  cat(name, 'rejection probability=',p,'Monte Carlo SE=',sqrt(p*(1-p)/nsim),'\n')
}
