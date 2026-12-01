# 第6章确定性教学计算；仅虚构模型，base R，无外部数据。
power_z <- function(n,d,alpha=.05) {c<-qnorm(1-alpha/2);l<-d*sqrt(n/2);pnorm(-c-l)+pnorm(c-l,lower.tail=FALSE)}
print(sapply(c(20,50,100),power_z,d=.5))
print(c(p=2*pnorm(-abs(.2/.15)),lo=.2-1.96*.15,hi=.2+1.96*.15))
q <- .025; prior <- .01; s <- .8
print(q*(1-prior)/(q*(1-prior)+s*prior))
print(sapply(c(0,1,2),function(a)dnorm(a)/pnorm(a,lower.tail=FALSE)))
n <- 5; D <- c(n-1,n,n+1);bias<-(n-1)/D-1;v<-2*(n-1)/D^2
print(data.frame(D,bias,variance=v,MSE=v+bias^2))
stopifnot(abs(power_z(50,.5)-.705418)<1e-6,abs(dnorm(0)/.5-.79788456)<1e-8)
