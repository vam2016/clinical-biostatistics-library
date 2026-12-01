# 第7章：原书假想8/20；确定性计算，base R。
t <- binom.test(8,20,p=.5); print(t)
z <- (.4-.5)/sqrt(.5*.5/20);print(c(z=z,p_normal=2*pnorm(-abs(z))))
for(ab in list(c(13,9),c(4,3),c(1,1))) {a<-ab[1]+8;b<-ab[2]+12;print(c(a=a,b=b,mean=a/(a+b),qbeta(c(.025,.975),a,b),p_gt_half=pbeta(.5,a,b,lower.tail=FALSE)))}
support <- function(n,k) {r<-.4*n; f<-function(x)dbinom(r,n,x,log=TRUE)-dbinom(r,n,.4,log=TRUE)+log(k);c(uniroot(f,c(.000001,.4),tol=1e-12)$root,uniroot(f,c(.4,.999999),tol=1e-12)$root)}
for(n in c(20,40,60,80)) print(c(n=n,k=32,support(n,32)))
print(support(20,8));print(dbinom(8,20,.4)/dbinom(8,20,.5))
stopifnot(abs(t$p.value-.5034446716)<1e-9,abs(pbeta(.5,9,13,lower.tail=FALSE)-.191655159)<1e-8)
