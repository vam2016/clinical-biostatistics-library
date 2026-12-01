# Small teaching NPMLE, not a reproduction of the original three studies.
a<-commandArgs(FALSE); script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=9,width=110);library(survival)
d<-read.csv(file.path(root,'data/tiny-cohort.csv'));tt<-sort(unique(d$time[d$event==1]));m<-length(tt)
J<-outer(d$time,tt,`>=`)*1; ev<-match(d$time,tt)
G<-function(x,r)if(r==0)x else log1p(r*x)/r
nll<-function(p,r){
 jump<-exp(p[-1]);A<-drop(J%*%jump)*exp(p[1]*d$x)
 event<-which(d$event==1)
 -sum(p[-1][ev[event]]+p[1]*d$x[event]-log1p(r*A[event]))+sum(G(A,r))
}
fits<-lapply(c(0,1),function(r){
 starts<-c(-1,0,1)
 opt<-lapply(starts,function(b)optim(c(b,rep(log(.15),m)),nll,r=r,method='BFGS',hessian=TRUE,control=list(maxit=5000,reltol=1e-12)))
 vals<-vapply(opt,`[[`,numeric(1),'value');best<-opt[[which.min(vals)]]
 stopifnot(best$convergence==0,max(vals)-min(vals)<1e-6)
 p<-best$par;info<-best$hessian;cov<-solve(info)
 data.frame(r=r,beta=p[1],SE=sqrt(cov[1,1]),nll=best$value,
  S5_x0=exp(-G(sum(exp(p[-1])[tt<=5]),r)),S5_x1=exp(-G(sum(exp(p[-1])[tt<=5])*exp(p[1]),r)))
})
res<-do.call(rbind,fits);write.csv(res,file.path(root,'data/ch04-npmle.csv'),row.names=FALSE)
cox<-coxph(Surv(time,event)~x,data=d,ties='breslow')
stopifnot(abs(res$beta[1]-coef(cox)[1])<2e-5)
dynamic<-function(t,sigma=.9,event=TRUE){
 if(sigma==0)return(exp(-.08*(t-2)))
 f<-function(b,u)dnorm(b,0,sigma)*exp(-.12*2*exp(b)-.08*u*exp(b))*if(event).12*exp(b) else 1
 integrate(function(b)f(b,t),-9*sigma,9*sigma,rel.tol=1e-9)$value/integrate(function(b)f(b,2),-9*sigma,9*sigma,rel.tol=1e-9)$value
}
out<-capture.output({
 cat('R',as.character(getRversion()),'; survival',as.character(packageVersion('survival')),'\n')
 cat('Right-continuous baseline jumps; continuous-time likelihood convention; no event ties\n');print(res)
 cat('PH beta minus coxph:',res$beta[1]-coef(cox)[1],'\n')
 cat('Three starting values agree in objective to < 1e-6; small teaching example only\n')
 cat('PO example beta=log(2), Lambda=1: H ratio=',log(3)/log(2),'HR=',4/3,'S0=',.5,'S1=',1/3,'\n')
 cat('Shared normal frailty sigma=.9, t0=2, prediction at t=8:\n')
 cat('Recurrence at2:',dynamic(8),'no recurrence through2:',dynamic(8,event=FALSE),'no heterogeneity:',dynamic(8,0),'\n')
 cat('Published HIV exp(0.506), exp(-0.316), exp(-0.041):\n');print(exp(c(.506,-.316,-.041)))
 cat('Joint vs fixed-nuisance SE at I_beta,a=18:',sqrt(20/(400-18^2)),1/sqrt(20),'\n')
})
writeLines(out,file.path(root,'code/chapter-04-results.txt'));cat(out,sep='\n')
