# Chapter 7: original book's hypothetical 8/20 example; base R only.
# No clinical interpretation and no data files are used.
options(digits=8)
cat('R version:', as.character(getRversion()), '\n')
n <- 20; r <- 8; theta0 <- .5
fit <- binom.test(r,n,p=theta0)
z <- (r/n-theta0)/sqrt(theta0*(1-theta0)/n)
print(c(MLE=r/n, P_exact_two=fit$p.value, Z=z, P_score_approx=2*pnorm(-abs(z))))
print(fit$conf.int)
priors <- data.frame(name=c('A','B','C'),a=c(13,4,1),b=c(9,3,1))
for (i in seq_len(nrow(priors))) {
  a <- priors$a[i]+r; b <- priors$b[i]+n-r
  cat('Prior',priors$name[i],': posterior Beta(',a,',',b,')\n')
  print(c(mean=a/(a+b), mode=(a-1)/(a+b-2),
          lower95=qbeta(.025,a,b),upper95=qbeta(.975,a,b),
          P_above_half=pbeta(.5,a,b,lower.tail=FALSE)))
}
print(data.frame(mass=c(.5,.9,.95,.99),
                 lower=sapply(c(.5,.9,.95,.99),function(m) qbeta((1-m)/2,9,13)),
                 upper=sapply(c(.5,.9,.95,.99),function(m) qbeta((1+m)/2,9,13))))
# Relative likelihood support intervals: log L(theta)-log L(MLE) >= -log(k).
support <- function(n,r,k) {
  ll <- function(t) dbinom(r,n,t,log=TRUE)
  objective <- function(t) ll(t)-ll(r/n)+log(k)
  c(lower=uniroot(objective,c(1e-10,r/n),tol=1e-12)$root,
    upper=uniroot(objective,c(r/n,1-1e-10),tol=1e-12)$root)
}
print(rbind(k8=support(n,r,8),k32=support(n,r,32)))
print(do.call(rbind,lapply(c(20,40,60,80),function(nn) c(n=nn,support(nn,.4*nn,32)))))
print(c(L_04_over_05=exp(dbinom(r,n,.4,log=TRUE)-dbinom(r,n,.5,log=TRUE)),
        negative_binomial_over_binomial=choose(19,7)/choose(20,8)))
# Check the coefficient identity used in the book's intermediate algebra.
print(c(choose_n_r=choose(n,r),inverse_beta=1/beta(r+1,n-r+1),ratio=(1/beta(r+1,n-r+1))/choose(n,r)))
stopifnot(abs(fit$p.value-.5034447)<1e-6, abs(2*pnorm(-abs(z))-.3710934)<1e-6)
