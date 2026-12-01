# 第9章虚构/原书假想模型：base R，解析与积分交叉验证，无随机模拟。
D <- function(t,a=80,T=4,l=.13) ifelse(t<=T,a/l*(l*t+exp(-l*t)-1),a/l*(l*T+exp(-l*t)-exp(-l*(t-T))))
Dint <- function(t,a=80,T=4,l=.13) integrate(function(u)a*(1-exp(-l*(t-u))),0,min(t,T))$value
print(c(D4=D(4),D7=D(7),target=uniroot(function(t)D(t)-180,c(4,30),tol=1e-12)$root))
stopifnot(max(abs(sapply(c(1,4,7,10),D)-sapply(c(1,4,7,10),Dint)))<1e-8)
r<-s<-5;a<-4;b<-2
raw<-integrate(function(p)dbeta(p,r,s)*dbeta(p,a,b),0,1)$value
weighted<-integrate(function(p)p*dbeta(p,r,s)*dbeta(p,a,b),0,1)$value/raw
print(c(original=r/(r+s),selected=weighted,formula=(a+r-1)/(a+r+b+s-2),weightmode=(a-1)/(a+b-2)))
print(c(funnel=100*.6*.5*.4,keep=.25/.5,study_effect=(.04+.12)/2,target_effect=.8*.04+.2*.12))
stopifnot(abs(weighted-8/14)<1e-9)
