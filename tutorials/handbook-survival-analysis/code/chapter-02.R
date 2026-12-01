# Chapter 2. Teaching data only: not ECOG E1684/E1690.
# Gamma parameters below are shape and RATE.
args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grepl("^--file=",args)][1])
root <- normalizePath(file.path(dirname(script),".."))
options(digits=8, width=110)
set.seed(20261019)
d <- read.csv(file.path(root,"data/tiny-cohort.csv"))
h <- data.frame(id=paste0("H",1:12),
  time=c(1,2,3,3.5,4.5,5.5,6,7,8,9,10,10),
  event=c(1,1,1,1,1,1,0,1,0,0,0,0),x=c(0,0,0,1,0,0,1,0,1,1,1,1))
write.csv(h,file.path(root,"data/ch02-teaching-history.csv"),row.names=FALSE)
exposure <- function(z) cbind(pmin(z$time,5),pmax(z$time-5,0))
counts <- function(z) c(sum(z$event[z$time<=5]),sum(z$event[z$time>5]))
E <- exposure(d); E0 <- exposure(h)
dj <- counts(d); d0 <- counts(h)
stopifnot(all(colSums(E)==c(34,11)),all(dj==c(3,2)))
grid <- seq(-7,7,by=.002)
post <- function(w,z=grid){
  A <- 1+dj+w*d0
  lp <- vapply(z,function(b){
    B <- 5+colSums(E*exp(d$x*b))+w*colSums(E0*exp(h$x*b))
    b*(sum(d$event*d$x)+w*sum(h$event*h$x))-sum(A*log(B))-b*b/(2*1.5^2)
  },numeric(1))
  p <- exp(lp-max(lp));p<-p/sum(p)
  if(p[1]+p[length(p)]>1e-7) stop("Expand beta integration grid")
  list(grid=z,p=p,A=A,w=w)
}
weighted_quantile <- function(z,p,probs) vapply(probs,function(q) z[which(cumsum(p)>=q)[1]],numeric(1))
summaries <- lapply(c(0,.5,1),function(w){
  p <- post(w); bq <- weighted_quantile(p$grid,p$p,c(.025,.5,.975))
  # Independent posterior draws conditional on quadrature beta, not MCMC.
  bdraw <- sample(p$grid,30000,replace=TRUE,prob=p$p)
  rate1 <- 5+vapply(bdraw,function(b) sum(E[,1]*exp(d$x*b))+w*sum(E0[,1]*exp(h$x*b)),numeric(1))
  rate2 <- 5+vapply(bdraw,function(b) sum(E[,2]*exp(d$x*b))+w*sum(E0[,2]*exp(h$x*b)),numeric(1))
  l1 <- rgamma(length(bdraw),p$A[1],rate=rate1)
  l2 <- rgamma(length(bdraw),p$A[2],rate=rate2)
  # Predictive survival integrates both beta and lambda uncertainty.
  S0 <- exp(-5*l1);S1 <- exp(-5*l1*exp(bdraw))
  data.frame(weight=w,beta_mean=sum(p$grid*p$p),beta_low=bq[1],beta_median=bq[2],beta_high=bq[3],
    HR_median=exp(bq[2]),HR_low=exp(bq[1]),HR_high=exp(bq[3]),
    P_HR_lt1=sum(p$p[p$grid<0]),S5_x0=mean(S0),S5_x1=mean(S1))
})
summary <- do.call(rbind,summaries)
write.csv(summary,file.path(root,"data/ch02-posterior-summary.csv"),row.names=FALSE)
posterior_curves <- data.frame(beta=grid)
for(w in c(0,.5,1))posterior_curves[[paste0("w",w)]]<-post(w)$p/.002
write.csv(posterior_curves,file.path(root,"data/ch02-posterior-grid.csv"),row.names=FALSE)
out <- capture.output({
 cat("R",as.character(getRversion()),"; base R exact conjugacy + numerical quadrature\n")
 cat("Current exposure=",sum(d$time),"events=",sum(d$event),"\n")
 cat("Exponential posterior Gamma(7,55): mean",7/55,"variance",7/55^2,"\n")
 print(qgamma(c(.025,.975),7,rate=55))
 cat("S_predictive(5)",(55/60)^7,"plug-in",exp(-5*7/55),"\n")
 cat("Exposure by interval:\n");print(colSums(E));print(dj)
 cat("Piecewise-exponential teaching model, 95% equal-tail credible intervals:\n");print(summary)
 fine <- post(.5,seq(-7,7,by=.001))
 cat("Grid mean difference 0.002 vs 0.001:",sum(fine$grid*fine$p)-summary$beta_mean[2],"\n")
 stopifnot(abs(sum(fine$grid*fine$p)-summary$beta_mean[2])<1e-6)
 cat("Published ECOG treatment HR endpoints (transformed beta HPD endpoints, not necessarily HR HPD):\n")
 print(exp(c(-.269,-.479,-.063)))
})
writeLines(out,file.path(root,"code/chapter-02-results.txt"));cat(out,sep="\n")
