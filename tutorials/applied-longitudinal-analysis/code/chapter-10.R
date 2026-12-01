# Teaching GLS diagnostics with KNOWN generating covariance, not original MIT data.
set.seed(10021)
N <- 70; tt <- -2:4; n <- length(tt)
V <- 4*matrix(1,n,n)+0.16*outer(tt,tt)+diag(n)
L <- t(chol(V)); Li <- solve(L)
X1 <- cbind(Intercept=1,t=tt,post=pmax(tt,0))
X2 <- cbind(X1,post2=pmax(tt,0)^2)
mu <- as.vector(X2%*%c(20,.3,4,-.55))
Y <- sapply(1:N,function(i)mu+as.vector(L%*%rnorm(n)))
y <- as.vector(Y)
fitfun <- function(X,y){
 xs <- do.call(rbind,rep(list(Li%*%X),N))
 ys <- as.vector(Li%*%matrix(y,nrow=n))
 f <- lm.fit(xs,ys); rs <- f$residuals
 raw <- y-as.vector(do.call(rbind,rep(list(X),N))%*%f$coefficients)
 cs <- cumsum(rowSums(matrix(raw,nrow=n)))/sqrt(N)
 list(beta=f$coefficients,rs=rs,raw=raw,T=max(abs(cs)),cs=cs)
}
f1 <- fitfun(X1,y); f2 <- fitfun(X2,y)
boot <- function(X,f,B=199){
 mh <- as.vector(X%*%f$beta)
 sim <- replicate(B,{
  yy <- as.vector(sapply(1:N,function(i)mh+as.vector(L%*%rnorm(n))))
  fitfun(X,yy)$T
 })
 (1+sum(sim>=f$T))/(B+1)
}
p1 <- boot(X1,f1); p2 <- boot(X2,f2)
d1 <- colSums(matrix(f1$rs,nrow=n)^2); d2 <- colSums(matrix(f2$rs,nrow=n)^2)
stopifnot(abs(sum(f2$rs^2)-sum(sapply(1:N,function(i){r<-f2$raw[((i-1)*n+1):(i*n)];as.numeric(t(r)%*%solve(V,r))})))<1e-8)
res <- data.frame(model=c("linear spline","linear quadratic spline"),supremum=c(f1$T,f2$T),bootstrap_p=c(p1,p2),mean_abs_white=c(mean(abs(f1$rs)),mean(abs(f2$rs))))
dat <- data.frame(id=rep(1:N,each=n),time=rep(tt,N),y=y)
rd <- cbind(dat,raw_linear=f1$raw,white_linear=f1$rs,raw_quadratic=f2$raw,white_quadratic=f2$rs)
di <- data.frame(id=1:N,d_linear=d1,p_linear=pchisq(d1,n,lower.tail=FALSE),d_quadratic=d2,p_quadratic=pchisq(d2,n,lower.tail=FALSE))
args<-commandArgs(FALSE);f<-sub("^--file=","",args[grepl("^--file=",args)]);root<-normalizePath(file.path(dirname(f),".."))
for(k in c("teaching","results","residuals","distances"))write.csv(switch(k,teaching=dat,results=res,residuals=rd,distances=di),file.path(root,paste0("data/chapter-10-",k,".csv")),row.names=FALSE)
print(res);print(f2$beta)
