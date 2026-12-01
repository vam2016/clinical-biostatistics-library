# Chapter 25: reproducible TEACHING models, not exact replication of the book figures.
# Base R, fixed seed; instantaneous binary outcomes, no recruitment drift or outcome delay.
set.seed(252025)
B <- 5000L
powerZ <- function(delta,N,alpha=.05) pnorm(-qnorm(1-alpha/2)-delta*sqrt(N)/2)+1-pnorm(qnorm(1-alpha/2)-delta*sqrt(N)/2)
events <- function(a,A,F,lambda,mu=0) a*lambda/(lambda+mu)*(A-exp(-(lambda+mu)*F)*(1-exp(-(lambda+mu)*A))/(lambda+mu))
duration <- sapply(0:5,function(F)uniroot(function(A)events(100,A,F,.15)+events(100,A,F,.20)-510,c(.001,30))$root)
accrual <- data.frame(extra_followup=0:5,accrual_years=duration,total_people=200*duration,duration=duration+0:5)
cat("Event target 510, TOTAL accrual 200/year, 100/arm/year:\n"); print(accrual)
stopifnot(max(abs(mapply(function(a,f)events(100,a,f,.15)+events(100,a,f,.2),duration,0:5)-510))<.01)
# Independent censoring vs informative censoring. Each of B trials has n=500.
censorSim <- function(informative=FALSE) {
 replicate(B,{
 T <- rexp(500)
 C <- if(informative) ifelse(runif(500)<.1,.75*T,Inf) else rexp(500,rate=.1)
 time <- pmin(T,C); d <- sum(T<=C); est <- d/sum(time)
 ci <- exp(log(est)+c(-1,1)*qnorm(.975)/sqrt(d))
 c(est=est,cover=(ci[1]<=1 && ci[2]>=1))
 })
}
cs <- lapply(c(FALSE,TRUE),censorSim)
ct <- data.frame(mechanism=c("independent","informative"),mean_estimate=sapply(cs,function(x)mean(x[1,])),coverage=sapply(cs,function(x)mean(x[2,])))
ct$coverage_MCSE <- sqrt(ct$coverage*(1-ct$coverage)/B)
cat("\nCensoring: 5000 trials x 500 subjects; true rate 1:\n");print(ct)
cat("Informative large-sample limit:",.9/.975,"\n")
# Response adaptive: initial 20/arm; 4 batches of 20. Compare raw-success-count allocation
# to smoothed rate allocation. Probability A clipped to [.1,.9], zero/zero -> .5.
adaptive <- function(method) {
 replicate(B,{
 n <- c(20L,20L); s <- rbinom(2,n,c(.4,.75))
 for(j in 1:4) {
 w <- if(method=="counts") s else (s+1)/(n+2)
 pa <- if(sum(w)==0) .5 else w[1]/sum(w)
 pa <- min(.9,max(.1,pa)); add <- c(rbinom(1,20,pa),0);add[2] <- 20-add[1]
 s <- s+rbinom(2,add,c(.4,.75));n <- n+add
 }
 n[2]/sum(n)
 })
}
ad <- lapply(c("counts","rates"),adaptive)
at <- data.frame(method=c("counts","rates"),mean_best_fraction=sapply(ad,mean),q05=sapply(ad,quantile,.05),median=sapply(ad,median),q95=sapply(ad,quantile,.95))
cat("\nResponse-adaptive allocation (best arm true rate .75):\n");print(at)
# Greedy 3-arm selection: 5 initial observations/arm, then select observed highest raw rate;
# uniform tie-breaking; no forced exploration; final highest rate selected by same tie rule.
greedy <- function(p) {
 replicate(B,{
 n<-rep(5L,3);s<-rbinom(3,n,p)
 pick<-function(rate) {ii<-which(rate==max(rate));ii[sample.int(length(ii),1)]}
 for(j in 16:90){k<-pick(s/n);n[k]<-n[k]+1L;s[k]<-s[k]+rbinom(1,1,p[k])}
 c(best_fraction=n[which.max(p)]/sum(n),correct=pick(s/n)==which.max(p))
 })
}
gr <- lapply(list(c(.2,.3,.75),c(.1,.65,.75)),greedy)
gt <- data.frame(scenario=c("separated","close"),mean_best_fraction=sapply(gr,function(x)mean(x[1,])),q05=sapply(gr,function(x)quantile(x[1,],.05)),median=sapply(gr,function(x)median(x[1,])),q95=sapply(gr,function(x)quantile(x[1,],.95)),correct=sapply(gr,function(x)mean(x[2,])))
gt$correct_MCSE<-sqrt(gt$correct*(1-gt$correct)/B)
cat("\nGreedy selection, total N=90:\n");print(gt)
# Sample-size re-estimation: 40/arm initially, add 20/arm if interim pooled Z>1.5.
# If no extension, initial test is FINAL; if extension, test combined 60/arm.
# One-sided naive final cutoff 1.645. This is explicitly our full decision policy.
z <- function(s0,s1,n) {pp<-(s0+s1)/(2*n);den<-sqrt(2*pp*(1-pp)/n); ifelse(den>0,(s1-s0)/n/den,0)}
ssr <- do.call(rbind,lapply(c(.25,.35,.45,.55,.65),function(p){
 s0<-rbinom(B,40,.25);s1<-rbinom(B,40,p);extend<-z(s0,s1,40)>1.5
 t0<-s0+ifelse(extend,rbinom(B,20,.25),0);t1<-s1+ifelse(extend,rbinom(B,20,p),0);n<-40+20*extend
 success<-z(t0,t1,n)>qnorm(.95)
 fixed40<-z(s0,s1,40)>qnorm(.95)
 fixed60<-z(s0+rbinom(B,20,.25),s1+rbinom(B,20,p),60)>qnorm(.95)
 c(p=p,extension=mean(extend),EN_total=mean(2*n),power=mean(success),MCSE=sqrt(mean(success)*(1-mean(success))/B),fixed80=mean(fixed40),fixed120=mean(fixed60))
}))
cat("\nNaive SSR policy, TOTAL sample size 80 or 120:\n");print(ssr)
# CSV results for offline tables and browser QA; generated beside R script when sourced from workspace.
out <- "tutorial/clinical-trials-methodologic/course/code"
write.csv(accrual,file.path(out,"chapter-25-accrual.csv"),row.names=FALSE)
write.csv(ct,file.path(out,"chapter-25-censoring.csv"),row.names=FALSE)
write.csv(at,file.path(out,"chapter-25-adaptive.csv"),row.names=FALSE)
write.csv(gt,file.path(out,"chapter-25-greedy.csv"),row.names=FALSE)
write.csv(ssr,file.path(out,"chapter-25-ssr.csv"),row.names=FALSE)
# histogram distributions, not only means
br<-seq(0,1,.05)
ht<-data.frame(left=head(br,-1),right=tail(br,-1),counts=hist(ad[[1]],breaks=br,plot=FALSE)$counts/B,rates=hist(ad[[2]],breaks=br,plot=FALSE)$counts/B)
write.csv(ht,file.path(out,"chapter-25-adaptive-hist.csv"),row.names=FALSE)
write.csv(data.frame(key=c("power25","events25","mc25","censor25"),value=c(powerZ(.5,168),events(100,4,1,.15)+events(100,4,1,.2),sqrt(.05*.95/100000),.9/.975)),"/private/tmp/ct-course-21-25/refs25.csv",row.names=FALSE)
