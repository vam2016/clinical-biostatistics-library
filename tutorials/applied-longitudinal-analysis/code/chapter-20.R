# R base only. Deterministic design calculations; no clinical data are simulated.
args <- commandArgs(trailingOnly=FALSE)
root <- dirname(dirname(normalizePath(sub('^--file=', '', args[grep('^--file=',args)][1]))))
out <- file.path(root,'data')
K <- (qnorm(.975)+qnorm(.9))^2
Ntotal <- function(v,delta=1.2,pi=.5) K*v/(pi*(1-pi)*delta^2)
roundN <- function(x) 2*ceiling(x/2)
power <- function(N,v,delta=1.2,pi=.5) {d <- abs(delta)*sqrt(N*pi*(1-pi)/v); pnorm(d-qnorm(.975))+pnorm(-d-qnorm(.975))}
grid <- expand.grid(n=2:15,tau=c(1,2,3,4),g22=c(0,1,2,4),sigma2=c(4,7,10))
grid$Stt <- with(grid,tau^2*n*(n+1)/(12*(n-1)))
grid$v <- with(grid,g22+sigma2/Stt)
grid$Nraw <- Ntotal(grid$v);grid$N <- roundN(grid$Nraw)
write.csv(grid,file.path(out,'ch20-continuous-design.csv'),row.names=FALSE)
rho <- seq(.1,.8,.1)
meanvar <- 2*(1+3*rho);adjusted <- 2*(1-rho)*(1+4*rho)
tab <- data.frame(rho,unadjustedVariance=meanvar,adjustedVariance=adjusted,Nunadjusted=roundN(Ntotal(meanvar,1)),Nadjusted=roundN(Ntotal(adjusted,1)))
write.csv(tab,file.path(out,'ch20-ancova.csv'),row.names=FALSE)
t <- seq(0,2,.5);b0 <- qlogis(.3);delta <- (qlogis(.15)-b0)/2
p <- list(plogis(b0+delta*t),rep(.3,5));X <- cbind(1,t)
calc <- function(mu,rho) {
 R <- matrix(rho,5,5);diag(R) <- 1;s <- sqrt(mu*(1-mu));D <- X*s
 optimal <- solve(crossprod(D,solve(R,D)))[2,2]
 A <- crossprod(D);C <- crossprod(D,R%*%D)
 independent <- (solve(A)%*%C%*%solve(A))[2,2]
 bound <- min(sapply(1:4,function(j) min(sapply((j+1):5,function(k) (min(mu[j],mu[k])-mu[j]*mu[k])/(s[j]*s[k])))))
 c(optimal=optimal,independent=independent,maxPairRho=bound)
}
bin <- do.call(rbind,lapply(seq(.1,.6,.05),function(r){a<-calc(p[[1]],r);b<-calc(p[[2]],r);data.frame(rho=r,delta,nu1=a[1],nu2=b[1],nu1Independent=a[2],nu2Independent=b[2],Noptimal=roundN(K*2*(a[1]+b[1])/delta^2),Nindependent=roundN(K*2*(a[2]+b[2])/delta^2),pseudoSE=sqrt(2*(a[1]+b[1])),maxPairRho=a[3])}))
write.csv(bin,file.path(out,'ch20-binary-design.csv'),row.names=FALSE)
write.csv(data.frame(group=rep(c('active','control'),each=5),time=rep(t,2),pseudoResponse=unlist(p),allocationWeight=.5),file.path(out,'ch20-pseudo-data.csv'),row.names=FALSE)
print(subset(grid,n==5 & tau==2 & g22==2 & sigma2==7));print(power(82,4.8));print(tab);print(bin)
