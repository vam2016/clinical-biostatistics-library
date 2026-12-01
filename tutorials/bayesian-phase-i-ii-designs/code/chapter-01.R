# chapter-01.R — 《Bayesian Designs for Phase I–II Clinical Trials》第 1 章复算
# 内容：Table 1.3 行和核对、Table 1.4 的可信区间、Figure 1.1 的网格后验、
#       Table 1.5 的四格表算术。只使用 base R，不依赖第三方包。
# 运行：Rscript code/chapter-01.R

cat("== 1. Table 1.3：选择百分比的行和 ==\n")
# 每行：d1, d2, d3, d4, d5, None；照录原书 Table 1.3（p.13）
sel <- list(
  "S1 N=30 3+3A" = c(29,39,16,6,0,11),
  "S1 N=30 3+3B" = c(19,39,25,11,1,5),
  "S1 N=30 CRM"  = c(2,38,45,13,2,0),
  "S1 N=30 EffTox"= c(2,11,25,28,25,9),
  "S1 N=45 CRM"  = c(0,36,52,10,1,0),
  "S1 N=45 EffTox"= c(1,8,28,37,16,10),
  "S1 N=60 CRM"  = c(0,34,58,8,0,0),
  "S1 N=60 EffTox"= c(0,7,30,42,10,12),
  "S2 N=60 3+3A" = c(30,31,7,0,0,31),
  "S2 N=60 3+3B" = c(31,38,15,1,0,15),
  "S2 N=60 CRM"  = c(9,70,17,0,0,4),
  "S2 N=60 EffTox"= c(14,54,28,3,1,1),
  "S3 N=60 3+3A" = c(10,28,31,16,0,15),
  "S3 N=60 3+3B" = c(5,19,33,24,6,13),
  "S3 N=60 CRM"  = c(0,0,21,40,38,0),
  "S3 N=60 EffTox"= c(0,3,14,13,68,1),
  "S4 N=60 3+3A" = c(18,38,27,3,0,15),
  "S4 N=60 3+3B" = c(15,32,38,9,1,6),
  "S4 N=60 CRM"  = c(0,13,77,9,0,1),
  "S4 N=60 EffTox"= c(0,0,1,3,3,93)
)
for (nm in names(sel)) {
  x <- sel[[nm]]
  cat(sprintf("%-16s sum=%3d  %s\n", nm, sum(x), paste(x, collapse=" ")))
}

cat("\n== 2. Table 1.4：独立 beta(.5,.5) 后验 95% 可信区间 ==\n")
d <- c(10,20,30,40); tox <- c(0,0,1,2); npat <- c(3,3,6,6)
beta_tab <- data.frame(dose=d, tox=tox, n=npat,
  mean=(tox+.5)/(npat+1),
  lo=qbeta(.025, .5+tox, .5+npat-tox),
  hi=qbeta(.975, .5+tox, .5+npat-tox))
print(beta_tab, row.names=FALSE, digits=4)
cat("四个区间的交集：", sprintf("[%.2f, %.2f]\n", max(beta_tab$lo), min(beta_tab$hi)))

cat("\n== 3. Figure 1.1：logistic 模型的网格后验 ==\n")
# 模型：logit pi = alpha + beta * log(dose)，beta = exp(gamma)
# 先验：alpha ~ N(1, 1000)，gamma = log(beta) ~ N(1, 10)
a <- seq(-30, 10, length.out=801)
g <- seq(-8, 6, length.out=701)
grid <- expand.grid(alpha=a, gamma=g)
lp <- dnorm(grid$alpha, 1, sqrt(1000), log=TRUE) +
      dnorm(grid$gamma, 1, sqrt(10), log=TRUE)
for (j in seq_along(d)) {
  eta <- grid$alpha + exp(grid$gamma) * log(d[j])
  lp <- lp + dbinom(tox[j], npat[j], plogis(eta), log=TRUE)
}
lp <- lp - max(lp)
w <- exp(lp) / sum(exp(lp))

logi_tab <- data.frame(dose=d, mean=NA_real_, lo=NA_real_, hi=NA_real_)
for (j in seq_along(d)) {
  p <- plogis(grid$alpha + exp(grid$gamma) * log(d[j]))
  o <- order(p); pp <- p[o]; ww <- w[o]; cw <- cumsum(ww)
  q <- sapply(c(.025, .975), function(u) pp[which(cw >= u)[1]])
  logi_tab$mean[j] <- sum(p * w)
  logi_tab$lo[j] <- q[1]
  logi_tab$hi[j] <- q[2]
}
print(logi_tab, row.names=FALSE, digits=4)
cat("四个区间的交集：", sprintf("[%.2f, %.2f]\n", max(logi_tab$lo), min(logi_tab$hi)))
cat("与书中 Table 1.4 右栏对照：书中为 [.00,.25] [.02,.29] [.09,.37] [.16,.62]。\n")
cat("本机用书中写出的先验做网格积分；与书中 MCMC/实现的下界有差异，讲义按“复算”标注。\n")

cat("\n== 4. Table 1.5：四格表与边际概率 ==\n")
four <- list(
  d1=c("00"=.45, "10"=.25, "01"=.25, "11"=.05),
  d2=c("00"=.45, "10"=.25, "01"=.05, "11"=.25),
  d3=c("00"=.25, "10"=.35, "01"=.25, "11"=.15)
)
for (nm in names(four)) {
  p <- four[[nm]]
  pe <- p["10"] + p["11"]; pt <- p["01"] + p["11"]; suc <- p["10"]
  cat(sprintf("%s: (0,0)=%.2f (1,0)=%.2f (0,1)=%.2f (1,1)=%.2f | piE=%.2f piT=%.2f success=%.2f\n",
              nm, p["00"], p["10"], p["01"], p["11"], pe, pt, suc))
}
cat("d1 与 d2：success 与 piT 相同（.25/.30），piE 不同（.30 vs .50）。\n")
cat("d2 与 d3：piE 相同（.50），piT 不同（.30 vs .40），success 不同（.25 vs .35）。\n")

cat("\n== 5. 3+3 的样本量记忆：一个确定性路径示例 ==\n")
cat("只演示规则，不做 10,000 次模拟；模拟见交互图 1.1。\n")
cat("例：d1 0/3 -> 升 d2；d2 1/3 -> 同水平加 3 例；若加 3 例中 1/3，累计 2/6。\n")
cat("3+3A 选择低一级（d1）；3+3B 选择当前水平（d2）；同一条数据，两个答案。\n")
