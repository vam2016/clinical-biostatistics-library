# Chapter 6: fictional analytic examples; base R only; does not change files.
options(digits=7)
cat('R version:', as.character(getRversion()), '\n')
alpha <- .05; crit <- qnorm(1-alpha/2)
power_normal <- function(d, n) { # independent groups, n/group, known common SD=1
  ncp <- d*sqrt(n/2)
  pnorm(-crit-ncp) + pnorm(crit-ncp, lower.tail=FALSE)
}
print(data.frame(n=c(20,50,100), d=.5, power=sapply(c(20,50,100), function(n) power_normal(.5,n))))
est <- .2; se <- .15
print(c(Z=est/se, P_two=2*pnorm(-abs(est/se)), lower=est-crit*se, upper=est+crit*se))
q <- .025; pi_true <- c(.01,.1); power <- .8
print(data.frame(pi_true, false_fraction=q*(1-pi_true)/(q*(1-pi_true)+power*pi_true)))
threshold <- c(0,1,2)
print(data.frame(threshold, mean_if_stopped=dnorm(threshold)/pnorm(threshold,lower.tail=FALSE),
                 mean_if_continue=-dnorm(threshold)/pnorm(threshold)))
n <- 5; nu <- n-1; sigma2 <- 1
# SSD/sigma2 ~ chi-square(n-1); compare estimators SSD/denominator.
D <- c(n-1,n,n+1)
print(data.frame(denominator=D, bias=(nu/D-1)*sigma2,
                 variance=2*nu*sigma2^2/D^2,
                 MSE=(2*nu+(nu-D)^2)*sigma2^2/D^2))
x <- c(2,4,6,8); SSD <- sum((x-mean(x))^2)
print(c(SSD=SSD, MLE_normal=SSD/length(x), unbiased=var(x), shrink=SSD/(length(x)+1)))
c4 <- sqrt(2/(n-1))*exp(lgamma(n/2)-lgamma((n-1)/2))
print(c(c4=c4, E_sample_SD_if_sigma1=c4, unbiased_SD_multiplier=1/c4))
stopifnot(abs(power_normal(.5,50)-.705418)<1e-5, abs(dnorm(0)/.5-sqrt(2/pi))<1e-12)
cat('Analytic calculations, not a simulation or a clinical sample-size recommendation.\n')
