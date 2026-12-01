# Teaching PH misspecification; direct population integration and KM-jump scores.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=8,width=140);library(survival);set.seed(20261025)
# Two equally prevalent groups. lambda0=.2, group1=.6 until t=2, then .1.
S0<-function(t)exp(-.2*t);S1<-function(t)exp(-.6*pmin(t,2)-.1*pmax(t-2,0))
f0<-function(t).2*S0(t);f1<-function(t)ifelse(t<=2,.6,.1)*S1(t)
fm<-function(t).5*(f0(t)+f1(t));qtrue<-function(t)f1(t)/(f0(t)+f1(t))
qwork<-function(t,b)S1(t)*exp(b)/(S0(t)+S1(t)*exp(b))
integ<-function(fn,tau=8){v<-sort(unique(c(0,2,tau)));v<-v[v<=tau];sum(vapply(seq_len(length(v)-1),function(i)integrate(fn,v[i],v[i+1],rel.tol=1e-10)$value,numeric(1)))}
limit<-function(c=0,tau=8,weighted=TRUE){fun<-function(b)integ(function(t)(qtrue(t)-qwork(t,b))*fm(t)*if(weighted)1 else exp(-c*t),tau);uniroot(fun,c(-4,4),tol=1e-10)$root}
limits<-do.call(rbind,lapply(c(0,.1,.25,.4),function(c)data.frame(censor_rate=c,beta_PL=limit(c,8,FALSE),beta_KM_target=limit(c,8,TRUE),prob_censored=1-integ(function(t)exp(-c*t)*fm(t)))))
write.csv(limits,file.path(root,'data/ch16-population-limits.csv'),row.names=FALSE)
horizons<-do.call(rbind,lapply(seq(2,16,by=.5),function(tau)data.frame(tau=tau,beta_PL=limit(.15,tau,FALSE),beta_target=limit(.15,tau,TRUE),failure_mass=1-.5*(S0(tau)+S1(tau)))))
write.csv(horizons,file.path(root,'data/ch16-followup-target.csv'),row.names=FALSE)
# All observed times enter the risk counts; only events contribute residuals.
fit_scores<-function(d){
 o<-order(d$time,decreasing=TRUE);z<-d$x[o];e<-d$event[o];r0<-cumsum(z==0);r1<-cumsum(z==1);ev<-which(e==1)
 ev<-ev[order(d$time[o][ev])];y0<-r0[ev];y1<-r1[ev];Y<-y0+y1;zz<-z[ev]
 Sleft<-c(1,head(cumprod(1-1/Y),-1));w<-Sleft/Y
 score<-function(b,ww)sum(ww*(zz-y1*exp(b)/(y0+y1*exp(b))))
 c(PL=uniroot(function(b)score(b,rep(1,length(ev))),c(-8,8),tol=1e-9)$root,KM=uniroot(function(b)score(b,w),c(-8,8),tol=1e-9)$root)
}
gen<-function(n,c,tau=8){x<-rbinom(n,1,.5);h<--log(runif(n));r<-ifelse(x==1,.6,.2);r2<-ifelse(x==1,.1,.2);T<-ifelse(h<=2*r,h/r,2+(h-2*r)/r2);C<-if(c==0)rep(tau,n) else pmin(rexp(n,c),tau);data.frame(x=x,time=pmin(T,C),event=as.integer(T<=C))}
R<-200;sim<-list()
for(c in c(0,.1,.25,.4)){
 rr<-t(replicate(R,{d<-gen(1600,c);c(fit_scores(d),censoring=mean(1-d$event))}));sim[[as.character(c)]]<-data.frame(rate=c,draw=1:R,rr)
}
sim<-do.call(rbind,sim);write.csv(sim,file.path(root,'data/ch16-censoring-simulation.csv'),row.names=FALSE)
summarysim<-do.call(rbind,lapply(split(sim,sim$rate),function(q)data.frame(censor_rate=q$rate[1],mean_PL=mean(q$PL),SD_PL=sd(q$PL),mean_KM=mean(q$KM),SD_KM=sd(q$KM),mean_censor=mean(q$censoring))));write.csv(summarysim,file.path(root,'data/ch16-censoring-summary.csv'),row.names=FALSE)
# Full patient bootstrap recomputes both risk sets and estimated KM jumps.
d<-gen(1800,.15);write.csv(d,file.path(root,'data/ch16-weighted-teaching.csv'),row.names=FALSE);est<-fit_scores(d)
normalfit<-coxph(Surv(time,event)~x,d,ties='breslow');sandwichfit<-coxph(Surv(time,event)~x,d,ties='breslow',robust=TRUE)
stopifnot(abs(coef(normalfit)-est['PL'])<1e-6,abs(coef(normalfit)-coef(sandwichfit))<1e-12)
# Bootstrap duplicates are real tied rows; use grouped Breslow risk sums / KM jumps.
# No artificial jitter is applied.
fit_tied<-function(d){
 ts<-sort(unique(d$time[d$event==1]));Y<-sapply(ts,function(t)sum(d$time>=t));Y1<-sapply(ts,function(t)sum(d$time>=t&d$x==1));D<-sapply(ts,function(t)sum(d$time==t&d$event==1));D1<-sapply(ts,function(t)sum(d$time==t&d$event==1&d$x==1));Sleft<-c(1,head(cumprod(1-D/Y),-1));w<-Sleft/Y
 uniroot(function(b)sum(w*(D1-D*Y1*exp(b)/(Y-Y1+Y1*exp(b)))),c(-8,8),tol=1e-9)$root
}
stopifnot(abs(fit_tied(d)-est['KM'])<1e-8)
B<-399;boot<-rep(NA_real_,B)
for(i in 1:B){db<-d[sample(1:nrow(d),replace=TRUE),];boot[i]<-fit_tied(db)}
write.csv(data.frame(draw=1:B,beta_KM=boot),file.path(root,'data/ch16-bootstrap.csv'),row.names=FALSE);ci<-quantile(boot,c(.025,.975))
# Nuisance non-PH: target logHR for x1 is log1.5; x2 coefficient .9 early/-.6 late.
gen2<-function(n,dependent){x1<-rbinom(n,1,.5);x2<-if(dependent)runif(n,-2,0)+2*x1 else runif(n,-2,2);hh<--log(runif(n));r1<-.16*exp(log(1.5)*x1+.9*x2);r2<-.16*exp(log(1.5)*x1-.6*x2);T<-ifelse(hh<2*r1,hh/r1,2+(hh-2*r1)/r2);C<-pmin(rexp(n,.08),8);data.frame(id=1:n,x1=x1,x2=x2,time=pmin(T,C),event=as.integer(T<=C))}
out2<-list()
for(dep in c(FALSE,TRUE)){
 rr<-t(replicate(200,{dd<-gen2(700,dep);f<-coxph(Surv(time,event)~x1+x2,dd,ties='breslow');fs<-coxph(Surv(time,event)~x1+x2,dd,ties='breslow',robust=TRUE);long<-survSplit(Surv(time,event)~.,data=dd,cut=2,start='start',episode='period');long$early<-long$x2*(long$period==1);long$late<-long$x2*(long$period==2);fc<-coxph(Surv(start,time,event)~x1+early+late,long,ties='breslow');c(working=coef(f)['x1'],SE=sqrt(vcov(f)[1,1]),sandwichSE=sqrt(vcov(fs)[1,1]),correct=coef(fc)['x1'],correctSE=sqrt(vcov(fc)[1,1]))}));colnames(rr)<-c('working','SE','sandwichSE','correct','correctSE');out2[[as.character(dep)]]<-data.frame(dependent=dep,draw=1:200,rr)
}
out2<-do.call(rbind,out2);write.csv(out2,file.path(root,'data/ch16-nuisance-simulation.csv'),row.names=FALSE)
summary2<-do.call(rbind,lapply(split(out2,out2$dependent),function(q)data.frame(dependent=q$dependent[1],mean_working=mean(q$working),SD_working=sd(q$working),working_coverage=mean(abs(q$working-log(1.5))<=1.96*q$SE),sandwich_coverage=mean(abs(q$working-log(1.5))<=1.96*q$sandwichSE),mean_correct=mean(q$correct),correct_coverage=mean(abs(q$correct-log(1.5))<=1.96*q$correctSE))));write.csv(summary2,file.path(root,'data/ch16-nuisance-summary.csv'),row.names=FALSE)
# Symmetric PO special case, contrasted with unequal groups: use transformed
# integration to infinity, exact equation16.9, not a generic -alpha/(rho+1) rule.
po_root<-function(p=.5,alpha=2){r<-exp(-alpha);fun<-function(beta)integrate(function(v){t<-v/(1-v);s0<-1/(1+t);s1<-1/(1+r*t);f0<-s0^2;f1<-r*s1^2;q<-p*s1*exp(beta)/((1-p)*s0+p*s1*exp(beta));(p*f1-q*((1-p)*f0+p*f1))/(1-v)^2},0,1,rel.tol=1e-10)$value;uniroot(fun,c(-4,2),tol=1e-10)$root}
po<-data.frame(group1_probability=c(.5,.3),beta_star=c(po_root(.5),po_root(.3)));write.csv(po,file.path(root,'data/ch16-po-target.csv'),row.names=FALSE)
# Finite risk set rank identities independently verified by enumeration.
rankcheck<-do.call(rbind,lapply(c(2,3,5,10),function(m){p<-((1:m)-.5)/m;y<-qlogis(p);data.frame(risk_n=m,mean_p=mean(p),var_p=mean((p-.5)^2),formula_p=(m^2-1)/(12*m^2),mean_logit=mean(y),var_logit=mean(y^2))}));stopifnot(max(abs(rankcheck$var_p-rankcheck$formula_p))<1e-12);write.csv(rankcheck,file.path(root,'data/ch16-rank-check.csv'),row.names=FALSE)
out<-capture.output({cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n');cat('Teaching piecewise two-group model, fixed tau=8; target is equation16.9 truncated at tau.\n');print(limits);print(summarysim);cat('Weighted target vs simple event-time beta mean:',limit(0,8,TRUE),integ(function(t)ifelse(t<=2,log(3),log(.5))*fm(t))/integ(fm),'\n');cat('1800-person teaching example estimates',est,'\n');cat('Ordinary/sandwich SE:',sqrt(vcov(normalfit)[1,1]),sqrt(vcov(sandwichfit)[1,1]),'\n');cat('399 full-process patient bootstrap weighted-beta CI:',ci,'\n');cat('Custom Cox score verified vs coxph, tie-free and tied KM scores agree.\n');print(summary2);cat('PO alpha=2, full infinite horizon:\n');print(po);print(rankcheck);cat('No PHMM, phmm/coxme or original simulation tables refit; all patient-level data constructed.\n')})
writeLines(out,file.path(root,'code/chapter-16-results.txt'));cat(out,sep='\n')
