# Teaching mixture-cure data only; not the original tonsil cancer study.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=8,width=120);set.seed(20261026)
n<-500;x<-rbinom(n,1,.5);pi<-plogis(1-x);Y<-rbinom(n,1,pi)
T<-ifelse(Y==1,(-log(runif(n))/(.25*exp(-.4*x)))^(1/1.3),Inf);C<-runif(n,5,12)
d<-data.frame(id=1:n,time=pmin(T,C),event=as.integer(T<=C),x=x)
write.csv(d,file.path(root,'data/ch06-teaching.csv'),row.names=FALSE)
write.csv(data.frame(id=1:n,uncured=Y),file.path(root,'data/ch06-simulation-truth.csv'),row.names=FALSE)
logadd<-function(a,b){m<-pmax(a,b);m+log(exp(a-m)+exp(b-m))}
nll<-function(p,data=d){
 g<-p[1]+p[2]*data$x;lp<-plogis(g,log.p=TRUE);lq<-plogis(g,lower.tail=FALSE,log.p=TRUE)
 k<-exp(p[5]);H<-exp(p[3]+k*log(data$time)+p[4]*data$x)
 lh<-p[3]+log(k)+(k-1)*log(data$time)+p[4]*data$x
 ll<-ifelse(data$event==1,lp+lh-H,logadd(lq,lp-H))
 -sum(ll)
}
starts<-list(c(1,0,log(.2),0,0),c(0,-1,log(.1),-.5,.2),c(2,-2,log(.4),.3,-.2))
fit<-lapply(starts,function(s)optim(s,nll,method='L-BFGS-B',lower=c(-8,-8,-6,-3,-2),upper=c(8,8,3,3,2),control=list(maxit=3000,factr=1e5)))
best<-fit[[which.min(sapply(fit,`[[`,'value'))]];p<-best$par
stopifnot(best$convergence==0,max(sapply(fit,`[[`,'value'))-min(sapply(fit,`[[`,'value'))<1e-5)
I<-optimHess(p,nll);stopifnot(min(eigen(I,symmetric=TRUE)$values)>0);se<-sqrt(diag(solve(I)))
pars<-data.frame(parameter=c('gamma0_uncured','gamma1_uncured','log_lambda','beta_PH_uncured','log_shape'),true=c(1,-1,log(.25),-.4,log(1.3)),estimate=p,SE=se)
write.csv(pars,file.path(root,'data/ch06-estimates.csv'),row.names=FALSE)
# E-step probabilities at fitted values.
pii<-plogis(p[1]+p[2]*x);HH<-exp(p[3]+exp(p[5])*log(d$time)+p[4]*x)
w<-ifelse(d$event==1,1,pii*exp(-HH)/(1-pii+pii*exp(-HH)))
write.csv(data.frame(id=1:n,uncured_given_record=w),file.path(root,'data/ch06-estep.csv'),row.names=FALSE)
# Independent no-covariate exponential EM vs direct likelihood.
emdata<-data.frame(time=c(1,2,2.5,3,4,5,6,8,9,10,12,12),event=c(1,1,1,1,1,1,0,0,0,0,0,0))
pie<-.7;rate<-.3;old<- -Inf;trace<-numeric()
for(it in 1:10000){
 w0<-ifelse(emdata$event==1,1,pie*exp(-rate*emdata$time)/(1-pie+pie*exp(-rate*emdata$time)))
 pie<-mean(w0);rate<-sum(emdata$event)/sum(w0*emdata$time)
 ll<-sum(ifelse(emdata$event==1,log(pie)+log(rate)-rate*emdata$time,log(1-pie+pie*exp(-rate*emdata$time))))
 trace<-c(trace,ll);if(abs(ll-old)<1e-12)break;old<-ll
}
stopifnot(min(diff(trace))> -1e-9)
obj<-function(v){pi0<-plogis(v[1]);r<-exp(v[2]);-sum(ifelse(emdata$event==1,log(pi0)+log(r)-r*emdata$time,log(1-pi0+pi0*exp(-r*emdata$time))))}
fcheck<-optim(c(qlogis(pie),log(rate)),obj,method='BFGS',control=list(reltol=1e-13))
stopifnot(abs(-fcheck$value-tail(trace,1))<1e-7)
write.csv(data.frame(iteration=seq_along(trace),loglik=trace),file.path(root,'data/ch06-em-trace.csv'),row.names=FALSE)
# Profile of cure probability: same no-covariate data, long versus truncated follow-up.
short<-transform(emdata,event=event*(time<=2),time=pmin(time,2))
profile<-function(q,data){fn<-function(v){pi0<-1-q;r<-exp(v);-sum(ifelse(data$event==1,log(pi0)+log(r)-r*data$time,log(1-pi0+pi0*exp(-r*data$time))))};o<-optimize(fn,c(-8,3));c(loglik=-o$objective,rate=exp(o$minimum))}
qq<-seq(.01,.8,.01);pr<-t(sapply(qq,profile,data=emdata));ps<-t(sapply(qq,profile,data=short))
write.csv(data.frame(q=qq,long=pr[,1]-max(pr[,1]),short=ps[,1]-max(ps[,1])),file.path(root,'data/ch06-cure-profile.csv'),row.names=FALSE)
out<-capture.output({
 cat('R',as.character(getRversion()),'base R direct MLE and EM; smcure not used\n')
 cat('n=',n,'events=',sum(d$event),'censored=',sum(1-d$event),'\n');print(pars)
 cat('Estimated cure x0/x1:',1-plogis(p[1]+p[2]*c(0,1)),'\n')
 cat('Predicted S5 x0/x1:',(1-plogis(p[1]+p[2]*c(0,1)))+plogis(p[1]+p[2]*c(0,1))*exp(-exp(p[3])*5^exp(p[5])*exp(p[4]*c(0,1))),'\n')
 cat('Multiple-start objective spread:',max(sapply(fit,`[[`,'value'))-min(sapply(fit,`[[`,'value')),'\n')
 cat('Exponential teaching EM: cure=',1-pie,'rate=',rate,'iterations=',it,'loglik=',tail(trace,1),'direct difference=',-fcheck$value-tail(trace,1),'\n')
 cat('Censored toy: pi=.7, Su=.2 => uncured posterior=',.7*.2/(.3+.7*.2),'\n')
 cat('Fixed-cure unified model q=.3, Su=.2: mixture=',.3+.7*.2,'PHC=',.3^.8,'\n')
 cat('Relative survival H_excess=1-exp(-.5t), t=10: relative=',exp(-1+exp(-5)),'observed with background .03=',exp(-.3-1+exp(-5)),'\n')
})
writeLines(out,file.path(root,'code/chapter-06-results.txt'));cat(out,sep='\n')
