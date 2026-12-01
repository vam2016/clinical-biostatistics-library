# 独立二项路径、正态近似与条件效能；不是正式临床序贯边界
# q为仍继续的累积事件数概率质量；每关只传递未停止路径
path <- function(p,ns,rs) {
 q<-1; prev<-0; survival<-numeric(length(ns))
 for(j in seq_along(ns)) {
  inc<-ns[j]-prev; nxt<-numeric(ns[j]+1)
  for(k in seq_along(q)-1) for(u in 0:inc) nxt[k+u+1]<-nxt[k+u+1]+q[k+1]*dbinom(u,inc,p)
  nxt[(seq_along(nxt)-1)>rs[j]]<-0
  q<-nxt;prev<-ns[j];survival[j]<-sum(q)
 }
 survival
}
print(sapply(c(.01,.05,.10,.20,.30),function(p)path(p,c(5,10,15,20,25),1:5)))
print(sapply(c(.1,.15,.2),function(t)pbeta(t,1,16,lower.tail=FALSE)))
post <- function(m0) {
 v0 <- .35^2; v <- 1/31+1/14; vp<-1/(1/v0+1/v)
 mp<-vp*(m0/v0+log(2.25)/v)
 c(mean=mp,sd=sqrt(vp),p_gt2=pnorm((mp-log(2))/sqrt(vp)))
}
print(list(skeptical=post(0),enthusiastic=post(log(2))))
CP <- function(f,z,theta) pnorm((z*sqrt(f)+theta*(1-f)-1.96)/sqrt(1-f))
f<-100/144; z<-3.5
byB <- sapply(c(3,4.2,0),function(th)CP(f,z,th))
byS <- sapply(c(.25,.35,0),function(mu)pnorm((35+44*mu-1.96*12)/sqrt(44)))
stopifnot(max(abs(byB-byS))<1e-12)
print(c(CP=byB,null_interim=CP(.5,0,0)))
of <- function(t)2*pnorm(qnorm(.975)/sqrt(t),lower.tail=FALSE)
pc <- function(t).05*log(1+(exp(1)-1)*t)
stopifnot(abs(of(1)-.05)<1e-12,abs(pc(1)-.05)<1e-12)
write.csv(data.frame(key=c('of18','pocock18','cp18'),value=c(of(.5),pc(.5),CP(.5,1,3))),
          '/private/tmp/ct-course-16-20/refs18.csv',row.names=FALSE)
