# An Introduction to Categorical Data Analysis, 3e, Chapter 1
# Base R only. Run from any working directory with Rscript.
args <- commandArgs(trailingOnly=FALSE)
script_arg <- grep('^--file=', args, value=TRUE)
root <- normalizePath(file.path(dirname(sub('^--file=', '', script_arg[1])), '..'))
options(digits=10)
z <- qnorm(.975)
ci_all <- function(y, n) {
  p <- y/n; se <- sqrt(p*(1-p)/n)
  nn <- n+z^2; pp <- (y+z^2/2)/nn
  w <- prop.test(y,n,correct=FALSE)$conf.int
  # Central equal-tail mid-P interval; self-written inversion of binomial tails.
  lower <- if(y==0) 0 else uniroot(function(p) pbinom(y-1,n,p,lower.tail=FALSE)-.5*dbinom(y,n,p)-.025,c(0,1),tol=1e-12)$root
  upper <- if(y==n) 1 else uniroot(function(p) pbinom(y,n,p)-.5*dbinom(y,n,p)-.025,c(0,1),tol=1e-12)$root
  G <- function(p0) 2*(dbinom(y,n,y/n,log=TRUE)-dbinom(y,n,p0,log=TRUE))
  lrlo <- if(y==0) 0 else uniroot(function(p) G(p)-z^2,c(1e-15,y/n),tol=1e-12)$root
  lrhi <- if(y==n) 1 else uniroot(function(p) G(p)-z^2,c(y/n,1-1e-15),tol=1e-12)$root
  rbind(Wald=c(p-z*se,p+z*se),Wilson=w[1:2],Agresti_Coull=pmax(0,pmin(1,pp+c(-1,1)*z*sqrt(pp*(1-pp)/nn))),LR=c(lrlo,lrhi),Clopper_Pearson=binom.test(y,n)$conf.int[1:2],Mid_P=c(lower,upper),Jeffreys=qbeta(c(.025,.975),y+.5,n-y+.5))
}
test_all <- function(y,n,p0=.5) {
 p <- y/n
 zw <- if (y==0 || y==n) NA_real_ else (p-p0)/sqrt(p*(1-p)/n)
 zs <- (p-p0)/sqrt(p0*(1-p0)/n)
 G <- 2*(dbinom(y,n,p,log=TRUE)-dbinom(y,n,p0,log=TRUE))
 c(estimate=p,Wald_z=zw,Wald_P=2*pnorm(-abs(zw)),Score_z=zs,Score_P=2*pnorm(-abs(zs)),LR=G,LR_P=pchisq(G,1,lower.tail=FALSE),Exact_upper=binom.test(y,n,p0,alternative='greater')$p.value,Exact_probability_ordered_two_sided=binom.test(y,n,p0)$p.value,Mid_upper=pbinom(y-1,n,p0,lower.tail=FALSE)-.5*dbinom(y,n,p0))
}
cat(R.version.string,'\n\n')
for(y in c(8,9,10,0)) {
 cat('y=',y,'n=10\n');print(test_all(y,10));print(ci_all(y,10))
}
cat('\nGSS 2016: textbook counts, binomial teaching model\n')
print(test_all(837,1810));print(ci_all(837,1810))
cat('Posterior mean:',837.5/1811,'; P(pi >= .5):',pbeta(.5,837.5,973.5,lower.tail=FALSE),'\n')
cat('Beta(1,1), y=0,n=2: posterior mean =',1/4,'\n')
cat('Sample size, p=.75, margin=.08:',ceiling(z^2*.75*.25/.08^2),'\n')
cat('Sample size, p=.5, margin=.08:',ceiling(z^2*.25/.08^2),'\n')
# Data: 9/10 is the book's explicitly illustrative toy trial, not real evidence.
write.csv(data.frame(subject=1:10,response=c(rep(1,9),0)),file.path(root,'data','clinical-toy.csv'),row.names=FALSE)
write.csv(data.frame(y=0:10,p_020=dbinom(0:10,10,.2),p_050=dbinom(0:10,10,.5),p_080=dbinom(0:10,10,.8)),file.path(root,'data','table-1-1.csv'),row.names=FALSE)
ci <- ci_all(9,10)
write.csv(data.frame(method=rownames(ci),lower=ci[,1],upper=ci[,2]),file.path(root,'data','intervals-9-of-10.csv'),row.names=FALSE)
# Enumerate the complete sample space: these are exact operating characteristics,
# not Monte Carlo simulation. Intervals still have approximate nominal calibration.
n <- 10
bounds <- lapply(0:n,function(y) ci_all(y,n))
cover <- function(p,method) sum(dbinom(0:n,n,p)*vapply(bounds,function(x) x[method,1]<=p+1e-12&&x[method,2]>=p-1e-12,logical(1)))
grid <- seq(.01,.99,.01)
res <- data.frame(pi=grid,Wald=sapply(grid,cover,method='Wald'),Wilson=sapply(grid,cover,method='Wilson'),Agresti_Coull=sapply(grid,cover,method='Agresti_Coull'))
write.csv(res,file.path(root,'data','coverage-n10.csv'),row.names=FALSE)
cat('\nCoverage n=10, pi=.1:',cover(.1,'Wald'),cover(.1,'Wilson'),cover(.1,'Agresti_Coull'),'\n')
pr <- dbinom(0:10,10,.5)
p_exact <- vapply(0:10,function(y) sum(pr[(0:10)>=y]),0.)
p_mid <- p_exact-.5*pr
cat('Actual one-sided type I error, n=10,p0=.5,alpha=.05: exact=',sum(pr[p_exact<=.05]),'; mid=',sum(pr[p_mid<=.05]),'\n')
cat('Two-sided probability ordering differs from doubled smaller tail, y=1,n=10,p0=.2: ',binom.test(1,10,.2)$p.value,' vs ',min(1,2*pbinom(1,10,.2)),'\n')
stopifnot(abs(ci['Wilson',1]-.5958499732)<1e-8,abs(ci['Mid_P',1]-.5965238443)<1e-6,abs(sum(pr)-1)<1e-12)
# Lightweight independent values for cross-checking the browser computation.
refs <- do.call(rbind,lapply(list(c(9,10),c(10,10),c(0,10),c(8,20),c(49,50)),function(v){x<-ci_all(v[1],v[2]);data.frame(y=v[1],n=v[2],method=rownames(x),lo=x[,1],hi=x[,2])}))
write.csv(refs,file.path(root,'data','reference-intervals.csv'),row.names=FALSE)
cat('\nAll numeric checks passed.\n')
