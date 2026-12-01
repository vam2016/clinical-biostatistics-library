# 第11章：假想分布，解析式与积分交叉检查；无随机模拟。
tailx <- function(c,m=1){l<-log(2)/m;pnorm(c,lower.tail=FALSE)+exp(-l*c+l*l/2)*pnorm(c-l)}
tailint <- function(c,m=1){l<-log(2)/m;integrate(function(x)dnorm(x)*ifelse(x>c,1,exp(-l*pmax(c-x,0))),-10,10,rel.tol=1e-10)$value}
H <- function(p) -sum(ifelse(p>0,p*log(p),0))
hs <- function(n,p){
 k<-0:n; pr<-dbinom(k,n,p); values<-vapply(k,function(k)H(c(k/n,1-k/n)),0.)
 mean<-sum(values*pr); variance<-sum(values^2*pr)-mean^2
 c(H=H(c(p,1-p)),mean=mean,bias=mean-H(c(p,1-p)),variance=variance,MSE=variance+(mean-H(c(p,1-p)))^2)
}
print(c(tail2=tailx(2),tail_integral=tailint(2),entropy=H(c(.6,.2,.2))))
print(hs(15,.5))
x<- -2:2;softmax<-function(t){w<-exp(t*x-max(t*x));w/sum(w)}
xi<-uniroot(function(t)sum(x*softmax(t))-1,c(-10,10),tol=1e-12)$root
print(c(xi=xi));print(softmax(xi))
stopifnot(abs(tailx(2)-tailint(2))<1e-8,hs(15,.5)['bias']<0)
