# 教学构造；实际运行结果见 chapter-07-results.txt。仅依赖 survival。
args <- commandArgs(FALSE); me <- sub('^--file=', '', args[grepl('^--file=',args)])
root <- dirname(dirname(normalizePath(me))); out <- function(x,n) write.csv(x,file.path(root,'data',n),row.names=FALSE)
library(survival); set.seed(71019)
n <- 4000; C <- rbinom(n,1,.5); A <- rbinom(n,1,plogis(-1.4+2.8*C))
T <- rexp(n,.10*exp(log(.65)*A+log(3)*C)); cen <- pmin(rexp(n,.025),10)
d <- data.frame(id=1:n,C,A,time=pmin(T,cen),event=as.integer(T<=cen))
e <- predict(glm(A~C,binomial(),data=d),type='response'); d$w <- ifelse(A==1,1/e,1/(1-e))
fits <- list(naive=coxph(Surv(time,event)~A,d),conditional=coxph(Surv(time,event)~A+C,d),IPTW=coxph(Surv(time,event)~A,d,weights=w,cluster=id,robust=TRUE))
cat('Baseline simulation n=',n,'; conditional true HR=.65\n')
print(do.call(rbind,lapply(fits,function(z)c(HR=exp(coef(z)[1]),exp(confint(z)[1,])))))
meanw <- function(z,w)sum(z*w)/sum(w)
bal <- do.call(rbind,lapply(0:1,function(a){i=A==a;data.frame(A=a,n=sum(i),C_mean=mean(C[i]),C_weighted=meanw(C[i],d$w[i]),ESS=sum(d$w[i])^2/sum(d$w[i]^2))}));print(bal)
S <- function(t,a).5*exp(-.1*t*.65^a)+.5*exp(-.3*t*.65^a)
h <- function(t,a)(.5*.1*.65^a*exp(-.1*t*.65^a)+.5*.3*.65^a*exp(-.3*t*.65^a))/S(t,a)
pred <- do.call(rbind,lapply(0:1,function(a){ii=A==a; km<-survfit(Surv(time,event)~1,data=d[ii,],weights=w);data.frame(A=a,S5_true=S(5,a),S5_IPTW=summary(km,times=5)$surv)}));print(pred)
cat('Marginal true HR at 0,5,10:',sapply(c(0,5,10),function(t)h(t,1)/h(t,0)),'\n')
out(d,'ch07-baseline-teaching.csv');out(bal,'ch07-balance.csv');out(pred,'ch07-survival.csv')
# 两期反馈精确枚举，无删失。L0 -> A0 -> L1 -> A1 -> Y；Y=两期末事件。
# 定义 P(L1=1|L0,A0)、P(A1=1|L1,A0)、P(Y=1|history)。不拟合普通回归冒充因果效应。
bp <- function(v,p)ifelse(v==1,p,1-p)
qL <- function(l0,a0)plogis(-.4+1.2*l0-1.1*a0)
qA <- function(l1,a0)plogis(-1+1.8*l1+.7*a0)
qY <- function(l0,a0,l1,a1)plogis(-2.4+.6*l0+1.2*l1-.6*a0-.8*a1)
grid <- expand.grid(L0=0:1,A0=0:1,L1=0:1,A1=0:1)
with(grid,{
 p0 <- plogis(-1+2*L0); p1 <- qA(L1,A0)
 prob <- .5*bp(A0,p0)*bp(L1,qL(L0,A0))*bp(A1,p1)
 w <- 1/(bp(A0,p0)*bp(A1,p1)); risk <- qY(L0,A0,L1,A1)
 grid$prob <<- prob;grid$w <<-w;grid$risk <<-risk
})
reg <- do.call(rbind,lapply(0:1,function(a){ix=grid$A0==a & grid$A1==a;g=grid[ix,];truth=sum(.5*bp(g$L1,qL(g$L0,a))*g$risk);data.frame(regime=paste0(a,a),naive=sum(g$prob*g$risk)/sum(g$prob),IPTW=sum(g$prob*g$w*g$risk)/sum(g$prob*g$w),gformula=truth)}));print(reg)
stopifnot(max(abs(reg$IPTW-reg$gformula))<1e-12,abs(sum(grid$prob)-1)<1e-12)
out(grid,'ch07-feedback-enumeration.csv');out(reg,'ch07-feedback-risk.csv')
# 微型试验数据展开：每月初确定是否符合资格/启动，结局在随后月内。
people<-data.frame(id=1:4,start=c(3,Inf,2,Inf),end=c(5,4,5,3),event=c(1,1,0,0))
rows<-list();k<-0
for(i in 1:nrow(people))for(s in 1:min(3,people$end[i])){
 p<-people[i,];if(p$start<s)next
 a<-as.integer(p$start==s)
 for(m in s:p$end){
  artificial <- a==0 && p$start==m
  if(artificial){k<-k+1;rows[[k]]<-data.frame(id=p$id,trial=s,month=m,clock_start=m-s,clock_stop=m-s,A=a,event=0,artificial=1);break}
  k<-k+1;rows[[k]]<-data.frame(id=p$id,trial=s,month=m,clock_start=m-s,clock_stop=m-s+1,A=a,event=as.integer(m==p$end && p$event==1),artificial=0)
 }
}
mini<-do.call(rbind,rows);out(mini,'ch07-mini-trial-teaching.csv')
cat('Mini-trial CSV includes zero-length markers for artificial censoring: omit these markers from Cox input.\n')
cat('CHECKS PASSED: feedback exact IPW=gformula; probabilities sum to one.\n');print(sessionInfo())
