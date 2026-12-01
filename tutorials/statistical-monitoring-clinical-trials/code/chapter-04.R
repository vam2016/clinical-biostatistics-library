# Chapter 4: historical monitoring boundaries
# Two-sided boundaries unless noted. Equal information spacing.

eq <- function(k) seq_len(k)/k
S <- function(t) outer(t,t,function(a,b) sqrt(pmin(a,b)/pmax(a,b)))
alg <- mvtnorm::GenzBretz(abseps=1e-7, releps=1e-7, maxpts=2e6)

cat("== Table 4.1: naive equal-spaced type I error ==\n")
for (a in c(.01,.05)) {
  vals <- sapply(2:10, function(k) {
    1 - mvtnorm::pmvnorm(lower=rep(-qnorm(1-a/2),k), upper=rep(qnorm(1-a/2),k), corr=S(eq(k)), algorithm=alg)[1]
  })
  cat(sprintf("alpha=%.2f k=2..10: %s\n", a, paste(sprintf("%.4f",vals),collapse=" ")))
}
cat(sprintf("worst-case bound k=5 alpha=.05: %.6f; alpha=.01: %.6f\n",
            1-.95^5, 1-.99^5))

cat("\n== Table 4.2: Pocock constants ==\n")
poc <- function(k,a) {
  f <- function(c) 1 - mvtnorm::pmvnorm(lower=rep(-c,k), upper=rep(c,k), corr=S(eq(k)), algorithm=alg)[1] - a
  uniroot(f,c(1.5,6))$root
}
for (a in c(.01,.05,.10)) {
  vals <- sapply(1:10, function(k) if(k==1) qnorm(1-a/2) else poc(k,a))
  cat(sprintf("alpha=%.2f: %s\n",a,paste(sprintf("%.4f",vals),collapse=" ")))
}

cat("\n== Table 4.3: OBF B-value boundaries ==\n")
obf <- function(k,a) {
  tt <- eq(k)
  f <- function(A) 1 - mvtnorm::pmvnorm(lower=-A/sqrt(tt), upper=A/sqrt(tt), corr=S(tt), algorithm=alg)[1] - a
  uniroot(f,c(1.5,4))$root
}
for (a in c(.01,.05,.10)) {
  vals <- sapply(1:10, function(k) if(k==1) qnorm(1-a/2) else obf(k,a))
  cat(sprintf("alpha=%.2f: %s\n",a,paste(sprintf("%.4f",vals),collapse=" ")))
}
cat(sprintf("OBF z bounds k=5 alpha=.05: %s\n",
            paste(sprintf("%.3f",obf(5,.05)/sqrt(eq(5))),collapse=" ")))

cat("\n== Haybittle total alpha ==\n")
for (k in c(2,5,10)) {
  b <- c(rep(3,k-1),1.96)
  al <- 1 - mvtnorm::pmvnorm(lower=-b, upper=b, corr=S(eq(k)), algorithm=alg)[1]
  cat(sprintf("k=%d: %.6f\n",k,al))
}

cat("\n== Power loss: two-look Pocock, drift 3 ==\n")
k <- 2; tt <- eq(k); b <- rep(2.178,k)
# mean of Z(t) = theta*sqrt(t)
pow <- function(theta, b, tt) {
  1 - mvtnorm::pmvnorm(lower=-b, upper=b, mean=theta*sqrt(tt), corr=S(tt), algorithm=alg)[1]
}
cat(sprintf("power at drift 3: %.6f\n", pow(3,b,tt)))
cat(sprintf("drift for 85%%: %.4f\n", uniroot(function(x) pow(x,b,tt)-.85,c(2,4))$root))
# OBF two looks, a=1.977
b2 <- obf(2,.05)/sqrt(tt)
cat(sprintf("OBF power at drift 3: %.6f; drift for 85%%: %.4f\n", pow(3,b2,tt), uniroot(function(x) pow(x,b2,tt)-.85,c(2,4))$root))
