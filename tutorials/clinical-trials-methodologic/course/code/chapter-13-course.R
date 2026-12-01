# 第13章：指定情景的解析计算；独立二项与正态近似，不含临床数据。
normal_selection<-function(n,e)pnorm(e*sqrt(n/2))
binary_selection<-function(n,p1=.4,p2=.5){
 k<-0:n;w<-dbinom(k,n,p1)
 strict<-sum(w*pbinom(k,n,p2,lower.tail=FALSE))
 tie<-sum(w*dbinom(k,n,p2))
 c(strict=strict,random_tie=strict+.5*tie,weak=strict+tie)
}
print(c(selection14=normal_selection(14,.5),minimum90=ceiling(2*qnorm(.9)^2/.5^2),minimum99_effect03=ceiling(2*qnorm(.99)^2/.3^2),gehan_zero=.8^14,gehan_upper=1-.05^(1/14)))
print(rbind(n71=binary_selection(71),n82=binary_selection(82),n91=binary_selection(91)))
# 教学两阶段：首段14人，0应答停；总40人，总应答>=10为阳性。
# 没有称为优化Simon设计。
twostage<-function(p,n1=14,N=40,R=10,r1=0){
 x<-(r1+1):n1
 positive<-sum(dbinom(x,n1,p)*pbinom(R-x-1,N-n1,p,lower.tail=FALSE))
 early<-pbinom(r1,n1,p)
 c(positive=positive,early=early,EN=n1+(N-n1)*(1-early))
}
print(rbind(p01=twostage(.1),p03=twostage(.3)))
f<-.01;print(c(true_positive=.95*f/(.95*f+.025*(1-f))))
p<-.2;cost<-1;R<-1/p^2
print(c(R=R,W=R/(1+cost/p),screen=100/p,cost_boundary=1/p-p))
