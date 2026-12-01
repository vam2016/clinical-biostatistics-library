# Chapter 3: unconditional, conditional, and predictive power
# All numbers printed at full precision; compare with the book's rounded values.

cp <- function(t, b, theta, za = qnorm(0.975)) {
  1 - pnorm((za - (b + theta * (1 - t))) / sqrt(1 - t))
}

cat("== Example 3.1 ==\n")
p <- (0.60 + 0.45) / 2; delta <- 0.15
theta150 <- delta / sqrt(2 * p * (1 - p) / 150)
cat(sprintf("theta(N=150)=%.6f power=%.6f\n", theta150, pnorm(theta150 - 1.96)))
N85 <- 2 * p * (1 - p) * (1.96 + qnorm(0.85))^2 / delta^2
cat(sprintf("z_beta(0.85)=%.6f N=%.4f\n", qnorm(0.85), N85))

cat("\n== Example 3.2 ==\n")
t2 <- (1/98 + 1/102)^-1 / (2/132)^-1
Z2 <- 0.683 / sqrt(7.750^2 * (1/98 + 1/102))
B2 <- sqrt(t2) * Z2
cat(sprintf("t=%.6f Z=%.6f B=%.6f\n", t2, Z2, B2))
for (th in c(3.24, 0.716, 2.097)) {
  cat(sprintf("theta=%.4f condmean=%.6f CP=%.6f\n", th, B2 + th*(1-t2), cp(t2, B2, th)))
}
cat(sprintf("UP(theta=2.097)=%.6f\n", pnorm(2.097 - 1.96)))
cat(sprintf("UP(original sigma=5)=%.6f\n", pnorm(2/sqrt(2*25/132) - 1.96)))

cat("\n== Example 3.3 ==\n")
t3 <- (1/44 + 1/48)^-1 / (2/200)^-1
cat(sprintf("t=%.6f\n", t3))
for (th in c(3, 0, 2.840)) {
  cat(sprintf("theta=%.3f condmean=%.6f CP=%.6f\n", th, 0 + th*(1-t3), cp(t3, 0, th)))
}

cat("\n== Example 3.4 ==\n")
N4 <- 4 * (1.96 + qnorm(0.80))^2 / (log(1/0.70))^2
cat(sprintf("deaths=%.4f\n", N4))
mC <- 1 - exp(-5*0.05); mT <- 1 - exp(-5*0.7*0.05)
cat(sprintf("5yr mort C=%.6f T=%.6f avg=%.6f patients=%.1f\n", mC, mT, (mC+mT)/2, N4/((mC+mT)/2)))
t4 <- 60/120; Z4 <- 0.706; B4 <- sqrt(t4)*Z4
for (th in c(B4/t4, sqrt(120/4)*log(1/0.7))) {
  cat(sprintf("theta=%.6f condmean=%.6f CP=%.6f\n", th, B4 + th*(1-t4), cp(t4, B4, th)))
}

cat("\n== Example 3.5 (ACIP) ==\n")
t5 <- (1/193 + 1/192)^-1 / (1/204 + 1/212)^-1
B5 <- sqrt(t5)*3.112
p0 <- 105/192; p1 <- 75/193; pbar <- (p0+p1)/2
theta5 <- (p1-p0) / sqrt(pbar*(1-pbar)*(1/204 + 1/212))
cat(sprintf("t=%.6f B=%.6f p0=%.6f p1=%.6f pbar=%.6f theta=%.6f\n", t5,B5,p0,p1,pbar,theta5))
cat(sprintf("condmean=%.6f CP=%.6f\n", B5 + theta5*(1-t5), cp(t5,B5,theta5,2.13)))

cat("\n== Example 3.6 ==\n")
t6 <- (1/55 + 1/57)^-1 / (2/70)^-1
Z6 <- 0.693/0.212; B6 <- sqrt(t6)*Z6
cat(sprintf("t=%.6f Z=%.6f B=%.6f CP0=%.6f\n", t6,Z6,B6,cp(t6,B6,0)))

cat("\n== Predictive power ==\n")
pp <- function(t,b,theta0,s0) {  # s0 is the prior STANDARD DEVIATION
  pnorm(((b-1.96)*(1+t*s0^2) + (1-t)*(theta0+b*s0^2)) /
        sqrt((1-t)*(1+s0^2)*(1+t*s0^2)))
}
cat(sprintf("PP(0)=%.6f\n", pp(0,0,3.24,3)))
t7 <- (1/52+1/50)^-1/(2/132)^-1
Z7 <- 1/sqrt(6.1^2*(1/50+1/52)); B7 <- sqrt(t7)*Z7
cat(sprintf("t=%.6f Z=%.6f B=%.6f PP=%.6f\n", t7,Z7,B7,pp(t7,B7,3.24,3)))

set.seed(20261103)
cat("\n== Table 3.5 boundaries ==\n")
ts <- seq(0.2,1,0.2)
for (target in c(0.5,0.8)) {
  zb <- qnorm(1-target)
  bnd <- (1.96 - sqrt(1-ts)*zb)/sqrt(ts)
  cat(sprintf("CP0=%.1f: %s\n", target, paste(sprintf("%.4f",bnd),collapse=" ")))
  # overall type I error via multivariate normal
  S <- outer(ts,ts,function(a,b) sqrt(pmin(a,b)/pmax(a,b)))
  alpha <- 1 - mvtnorm::pmvnorm(upper=bnd, corr=S, algorithm=mvtnorm::Miwa())[1]
  cat(sprintf("  overall alpha=%.6f\n", alpha))
}
