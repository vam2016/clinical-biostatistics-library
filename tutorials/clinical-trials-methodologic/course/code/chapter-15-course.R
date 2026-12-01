# 第15章：虚构标准正态两次查看与选择；不构成临床监查方案。
looks<-function(alpha){c<-qnorm(1-alpha);rho<-1/sqrt(2)
  1-integrate(function(z)dnorm(z)*pnorm((c-rho*z)/sqrt(1-rho^2)),-Inf,c,rel.tol=1e-11)$value}
print(c(two_025=looks(.025),two_0125=looks(.0125),final_only=.025))
set.seed(20261020);B<-100000
z1<-rnorm(B);z2<-rnorm(B);zf<-(z1+z2)/sqrt(2)
sim<-function(a,b){v<-(z1>qnorm(1-a))|(zf>qnorm(1-b));r<-mean(v);c(rate=r,MCSE=sqrt(r*(1-r)/B))}
print(rbind(unadjusted=sim(.025,.025),bonferroni=sim(.0125,.0125),final_only=sim(0,.025)))
# 两个独立零效应估计的赢家偏倚，不是有共享对照的完整试验。
set.seed(20261021);s<-.2
win<-pmax(rnorm(B,0,s),rnorm(B,0,s))
print(c(winner_mean=mean(win),theory=s/sqrt(pi),MCSE=sd(win)/sqrt(B)))
print(c(balance=11/42,response=.4/(.4+.6),variance_ratio_3=(3+1)^2/(4*3),resized_N=200*1.5^2))
stopifnot(looks(.025)>.025,looks(.0125)<.025,abs(mean(win)-s/sqrt(pi))<.003)
