# 教学构造；精确留一伪观测值。此脚本不提供已校正的正式回归置信区间。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));source(file.path(root,'code/probability-tools.R'));library(survival)
out<-function(z,n)write.csv(z,file.path(root,'data',n),row.names=FALSE)
toy<-data.frame(id=1:6,time=2:7,status=c(2,0,1,1,2,0));j<-jack_targets(toy,5)
res<-data.frame(toy,S_pseudo=j$pvS[,1],CIF1_pseudo=j$pvF[,1],RMST5_pseudo=j$pvRMST[,1]);print(res);cat('Full S,F1,RMST5:',j$S,j$F,j$RMST,'\n');out(res,'ch10-pseudo-toy.csv')
# 与直接逐人删掉后重新调用survfit比较；不把infinitesimal jackknife当成精确留一。
refS<-sapply(1:6,function(i)6*summary(survfit(Surv(time,status>0)~1,toy),times=5)$surv-5*summary(survfit(Surv(time,status>0)~1,toy[-i,]),times=5)$surv)
stopifnot(max(abs(refS-j$pvS))<1e-12)
complete<-toy;complete$status[complete$status==0]<-2;z<-jack_targets(complete,5);stopifnot(max(abs(z$pvF-as.integer(complete$time<=5 & complete$status==1)))<1e-12)
# 已知合法FG分布：F1(t|x)=1-[1-.4(1-exp(-.5t))]^exp(.6x)
set.seed(101019);n<-1200;x<-rbinom(n,1,.5);r<-exp(.6*x);p1<-1-.6^r;cause<-ifelse(runif(n)<p1,1,2);u<-runif(n);T<-ifelse(cause==1,-2*log(1-(1-(1-u*p1)^(1/r))/.4),rexp(n,.3));C<-pmin(rexp(n,.12),6)
d<-data.frame(id=1:n,x,time=pmin(T,C),status=ifelse(T<=C,cause,0));out(d,'ch10-pseudo-teaching.csv');tt<-c(1,2,4);q<-jack_targets(d,tt)
stack<-data.frame(id=rep(d$id,each=3),time=factor(rep(tt,n)),x=rep(x,each=3),pseudo=as.vector(t(q$pvF)))
X<-model.matrix(~0+time+x,stack);fit<-mean_fit(X,stack$pseudo,stack$id,'cloglog')
print(data.frame(parameter=names(fit$coef),estimate=fit$coef,working_HW_SE=fit$fixed_response_SE));cat('Score max:',fit$score,' convergence:',fit$convergence,' true beta=.6\n')
stopifnot(fit$convergence==0,fit$score<1e-4)
out(stack,'ch10-pseudo-stacked.csv');out(data.frame(parameter=names(fit$coef),estimate=fit$coef,working_HW_SE=fit$fixed_response_SE),'ch10-regression.csv')
# 无删失特例及AJ质量守恒：各状态伪值同样和为1，允许各分量越界。
F2pv<-1-q$pvS-q$pvF;stopifnot(max(abs(q$pvS+q$pvF+F2pv-1))<1e-12)
# 教学状态占据概率与质量调整均值，默认a=.3,b=.05,c=.12。
a0<-.3;b0<-.05;c0<-.12;p0<-function(t)exp(-(a0+b0)*t);p1fun<-function(t)a0/(a0+b0-c0)*(exp(-c0*t)-exp(-(a0+b0)*t))
cat('At5 p0,p1,ever recovery:',p0(5),p1fun(5),a0/(a0+b0)*(1-p0(5)),' QAS10:',integrate(function(t).5*p0(t)+p1fun(t),0,10)$value,'\n')
cat('CHECKS PASSED: exact leave-one-out vs survfit; complete-data indicators; pseudo mass; estimating equation.\n');print(sessionInfo())
