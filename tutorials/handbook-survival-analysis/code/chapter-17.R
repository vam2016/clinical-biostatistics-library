# Constructed cohort. No original radiation/breast cancer patient records.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
library(survival);options(digits=8,width=130);set.seed(20261027)
savecsv<-function(d,name)write.csv(d,file.path(root,paste0('data/ch17-',name,'.csv')),row.names=FALSE)
gen<-function(n=2000){x<-rnorm(n);z<-rbinom(n,1,.4);T<-rexp(n,.009*exp(.6*x+.3*z));C<-pmin(rexp(n,.02),8);proxy<-x+rnorm(n,sd=.7);s<-cut(proxy,quantile(proxy,c(0,.6,.85,1)),include.lowest=TRUE,labels=FALSE);data.frame(id=1:n,x=x,z=z,proxy=proxy,stratum=s,time=pmin(T,C),event=as.integer(T<=C))}
ncc<-function(d,k=2){events<-which(d$event==1);lapply(seq_along(events),function(j){i<-events[j];pool<-which(d$time>=d$time[i]&d$id!=d$id[i]);ids<-c(i,sample(pool,min(k,length(pool))));q<-d[ids,];q$case<-as.integer(ids==i);q$set<-j;q})}
ccfit<-function(d,sub,method='Prentice',strat=FALSE){q<-d[d$event==1|sub,];q$subcohort<-sub[d$event==1|sub];if(strat)cch(Surv(time,event)~x+z,data=q,subcoh=~subcohort,id=~id,stratum=~stratum,cohort.size=table(d$stratum),method=method) else cch(Surv(time,event)~x+z,data=q,subcoh=~subcohort,id=~id,cohort.size=nrow(d),method=method)}
d<-gen();nr<-do.call(rbind,ncc(d));sub<-d$id%in%sample(d$id,250);ss<-rep(FALSE,nrow(d));for(s in 1:3){ii<-which(d$stratum==s);ss[sample(ii,c(80,85,85)[s])]<-TRUE}
full<-coxph(Surv(time,event)~x+z,d);fncc<-clogit(case~x+z+strata(set),nr,method='exact');fp<-ccfit(d,sub);fw<-ccfit(d,sub,'LinYing');fii<-ccfit(d,ss,'II.Borgan',TRUE)
fits<-list(full=full,NCC=fncc,Prentice=fp,LinYing=fw,BorganII=fii)
res<-do.call(rbind,lapply(names(fits),function(m){f<-fits[[m]];b<-coef(f);v<-vcov(f);data.frame(method=m,term=names(b),beta=unname(b),SE=sqrt(diag(v)),HR=exp(b))}));savecsv(res,'estimates');d$subcohort<-sub;d$stratified_subcohort<-ss;savecsv(d,'teaching-cohort');savecsv(nr,'ncc-rows')
# Direct scalar log-pseudo-likelihood fixes z coefficient at the fitted vector,
# and checks gradients of the risk-set formulas against all fitted points.
score<-function(b,kind,sub){ll<-rep(0,2);info<-matrix(0,2,2);X<-as.matrix(d[c('x','z')]);rr<-exp(X%*%b);w<-rep(1,nrow(d));if(kind=='IPW')w[d$event==0]<-sum(d$event==0)/sum(sub&d$event==0)
 for(i in which(d$event==1)){risk<-d$time>=d$time[i];if(kind=='P')risk<-risk&(sub|d$id==d$id[i]) else risk<-risk&(sub|d$event==1);wt<-rr[risk]*w[risk];xx<-X[risk,,drop=FALSE];mu<-colSums(xx*wt)/sum(wt);ll<-ll+X[i,]-mu;info<-info+crossprod(sweep(xx,2,mu),sweep(xx,2,mu)*wt)/sum(wt)};list(score=ll,info=info)}
checkP<-score(coef(fp),'P',sub);checkW<-score(coef(fw),'IPW',sub)
stopifnot(max(abs(checkP$score))<1e-3,max(abs(checkW$score))<1e-3)
naive<-sqrt(diag(solve(checkP$info)));savecsv(data.frame(term=c('x','z'),Prentice_design_SE=sqrt(diag(vcov(fp))),curvature_only_SE=naive),'variance-comparison')
# Absolute-risk sums, using all cases + weighted noncases, same point as LinYing.
w<-ifelse(d$event==1,1,ifelse(sub,sum(d$event==0)/sum(sub&d$event==0),0));X<-as.matrix(d[c('x','z')]);ev<-sort(d$time[d$event==1]);b<-coef(fw)
jumps<-sapply(ev,function(t)1/sum(w[d$time>=t]*exp(X[d$time>=t,,drop=FALSE]%*%b)));savecsv(data.frame(time=ev,jump=jumps,H0=cumsum(jumps)),'baseline')
# Fixed cohort resampling would measure design variation only; here regenerate
# the whole cohort and the phase-II samples on every replicate.
sims<-list();for(r in 1:120){dd<-gen(1800);ss0<-dd$id%in%sample(dd$id,225);nn<-do.call(rbind,ncc(dd));ff<-list(full=coxph(Surv(time,event)~x+z,dd),NCC=clogit(case~x+z+strata(set),nn,method='exact'),Prentice=ccfit(dd,ss0));sims[[r]]<-do.call(rbind,lapply(names(ff),function(m){f<-ff[[m]];data.frame(draw=r,method=m,beta=unname(coef(f)[1]),SE=sqrt(vcov(f)[1,1]))}))}
sim<-do.call(rbind,sims);savecsv(sim,'simulation');sm<-do.call(rbind,lapply(split(sim,sim$method),function(q)data.frame(method=q$method[1],mean_beta=mean(q$beta),SD=sd(q$beta),mean_SE=mean(q$SE),coverage=mean(abs(q$beta-.6)<=1.96*q$SE),MCSE_mean=sd(q$beta)/sqrt(nrow(q)))));savecsv(sm,'simulation-summary')
# Independent numerical checks for interactive figures.
micro<-data.frame(id=1:7,entry=c(0,0,0,0,1,2,3),exit=c(2,4,5,7,6,8,9),event=c(1,1,0,1,0,1,0),x=c(1,0,1,0,1,0,1),sub=c(1,0,1,0,0,1,0));savecsv(micro,'micro-cohort')
cm<-data.frame(n_low=80,n_high=c(10,20,40,80),m_low=1,m_high=1,HR=2);cm$p_high<-with(cm,HR*n_high/(n_low+HR*n_high));savecsv(cm,'countermatching')
k<-1:10;savecsv(data.frame(controls=k,null_relative_efficiency=k/(k+1),SE_multiplier=sqrt((k+1)/k)),'null-efficiency')
smallrisk<-function(s,t,hr=2,correct=TRUE){H<-function(v).01*v;if(correct)1-exp(-hr*(H(t)-H(s))) else 1-exp(-hr*H(t)*10)}
fixture<-data.frame(s=2,t=6,HR=2,Hdiff=.04,risk=smallrisk(2,6));savecsv(fixture,'absolute-fixture')
cost<-c(full=nrow(d),NCC=length(unique(nr$id)),Prentice=sum(sub|d$event==1),BorganII=sum(ss|d$event==1));savecsv(data.frame(method=names(cost),assayed=unname(cost)),'assay-counts')
out<-capture.output({cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n');cat('2000 constructed people; events',sum(d$event),'\n');print(res);print(cost);cat('Prentice direct score',checkP$score,'IPW direct score',checkW$score,'\n');print(data.frame(designSE=sqrt(diag(vcov(fp))),curvatureOnly=naive));print(sm);print(cm);print(fixture);cat('120 regenerated cohorts; no radiation data refit, no NCC re-use/calibration/full missing-covariate ML fitted.\n')})
writeLines(out,file.path(root,'code/chapter-17-results.txt'));cat(out,sep='\n')
