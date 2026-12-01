# Constructed data only: prediction, marginal discovery, closed testing are distinct targets.
a<-commandArgs(FALSE);s<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(s),'..'))
options(digits=8,width=130);library(survival);source(file.path(root,'code/highdim-tools.R'));set.seed(20261022)
# 30 weak conditional signals in correlated blocks; n_train=120 < p=240.
n<-360;p<-240;X<-matrix(rnorm(n*p),n,p)
for(k in 0:5){ix<-k*40+1:40;X[,ix]<-sqrt(.6)*rnorm(n)+sqrt(.4)*X[,ix]}
age<-rnorm(n);truth<-rep(0,p);truth[c(1:10,81:90,161:170)]<-rep(c(.08,-.08,.08),each=10);eta<-.35*age+drop(X%*%truth)
T<-rexp(n,.15*exp(eta));C<-pmin(rexp(n,.10),8);d<-data.frame(id=1:n,time=pmin(T,C),event=as.integer(T<=C),age=age,X)
write.csv(d,file.path(root,'data/ch15-highdim-teaching.csv'),row.names=FALSE);write.csv(data.frame(variable=paste0('X',1:p),beta=truth),file.path(root,'data/ch15-conditional-truth.csv'),row.names=FALSE)
Z<-cbind(age,X);tr<-1:120;te<-121:360;fold<-sample(rep(1:4,30));lambdas<-c(.8,.4,.2,.1,.05,.025,.0125,.00625)
standard<-function(a,b){mu<-colMeans(a);ss<-apply(a,2,sd);list(a=scale(a,mu,ss),b=scale(b,mu,ss),mu=mu,sd=ss)}
uno<-function(t,e,r,tau=3){sf<-survfit(Surv(t,1-e)~1);idx<-findInterval(t-1e-10,sf$time);G<-c(1,sf$surv)[idx+1];nu<-de<-0;for(i in which(e==1&t<=tau)){j<-which(t>t[i]);w<-1/G[i]^2;nu<-nu+w*sum((r[i]>r[j])+.5*(r[i]==r[j]));de<-de+w*length(j)};nu/de}
baseline<-function(t,e,r,tau=3){sum(vapply(which(e==1&t<=tau),function(i)1/sum(exp(r[t>=t[i]])),numeric(1)))}
brier<-function(t,e,pred,tau=3){sf<-survfit(Surv(t,1-e)~1);Gleft<-function(u){j<-which(sf$time<u);if(length(j))tail(sf$surv[j],1) else 1};g<-vapply(t,Gleft,numeric(1));gt<-Gleft(tau+1e-10);mean(ifelse(t<=tau&e==1,pred^2/g,ifelse(t>tau,(1-pred)^2/gt,0)))}
performance<-cvrows<-coefs<-list()
for(mix in c(1,0)){
 cv<-matrix(NA,4,length(lambdas));maxkkt<-0
 for(k in 1:4){
  ii<-tr[fold!=k];sc<-standard(Z[ii,],Z[tr,]);loss_all<-lossfun(sc$b,d$time[tr],d$event[tr]);loss_tr<-lossfun(sc$a,d$time[ii],d$event[ii]);start<-NULL
  for(j in seq_along(lambdas)){fit<-fitprox(sc$a,d$time[ii],d$event[ii],lambdas[j],mix,start,tol=1e-5);start<-fit$coef;maxkkt<-max(maxkkt,fit$kkt);cv[k,j]<--length(tr)*loss_all(start)+length(ii)*loss_tr(start)}
 }
 best<-which.max(colSums(cv));sc<-standard(Z[tr,],Z[te,]);fit<-fitprox(sc$a,d$time[tr],d$event[tr],lambdas[best],mix,tol=1e-6)
 rtr<-drop(sc$a%*%fit$coef);rte<-drop(sc$b%*%fit$coef);pred<-exp(-baseline(d$time[tr],d$event[tr],rtr)*exp(rte));sel<-abs(fit$coef[-1])>1e-7
 name<-if(mix==1)'Lasso' else 'Ridge';cvrows[[name]]<-data.frame(method=name,lambda=lambdas,CVPL=colSums(cv));coefs[[name]]<-fit$coef/sc$sd
 performance[[name]]<-data.frame(method=name,lambda=lambdas[best],selected_genes=sum(sel),conditional_TP=sum(sel&truth!=0),conditional_FP=sum(sel&truth==0),conditional_FN=sum(!sel&truth!=0),test_C=uno(d$time[te],d$event[te],rte),test_Brier3=brier(d$time[te],d$event[te],pred),max_fold_KKT=maxkkt,final_KKT=fit$kkt)
}
perf<-do.call(rbind,performance);write.csv(perf,file.path(root,'data/ch15-prediction-results.csv'),row.names=FALSE);write.csv(do.call(rbind,cvrows),file.path(root,'data/ch15-inner-cvpl.csv'),row.names=FALSE);write.csv(data.frame(variable=c('age',paste0('X',1:p)),do.call(cbind,coefs)),file.path(root,'data/ch15-coefficients.csv'),row.names=FALSE)
# Suppressor: eta=X1-rho X2 is exactly independent of X2 in a joint normal design.
set.seed(20261023);N<-3000;rho<-.8;x2<-rnorm(N);x1<-rho*x2+sqrt(1-rho^2)*rnorm(N);TT<-rexp(N,.1*exp(x1-rho*x2));CC<-rexp(N,.08);u<-pmin(TT,CC);de<-as.integer(TT<=CC)
f1<-coxph(Surv(u,de)~x1);f2<-coxph(Surv(u,de)~x2);fj<-coxph(Surv(u,de)~x1+x2)
supp<-data.frame(model=c('Marginal_X1','Marginal_X2','Joint_X1','Joint_X2'),coefficient=c(coef(f1),coef(f2),coef(fj)),SE=c(sqrt(diag(vcov(f1))),sqrt(diag(vcov(f2))),sqrt(diag(vcov(fj)))));supp$P<-2*pnorm(-abs(supp$coefficient/supp$SE));write.csv(supp,file.path(root,'data/ch15-suppressor-results.csv'),row.names=FALSE)
# Eight p-values, chosen solely as a small algorithmic example.
pv<-c(.001,.008,.009,.010,.020,.030,.040,.900);methods<-c('bonferroni','holm','hochberg','hommel','BH','BY')
adj<-data.frame(index=1:8,p=pv,sapply(methods,function(m)p.adjust(pv,m)));write.csv(adj,file.path(root,'data/ch15-adjusted-p.csv'),row.names=FALSE)
# Enumerate every nonempty intersection; closed p = max of local p over supersets.
m<-length(pv);masks<-1:(2^m-1);members<-lapply(masks,function(k)which(as.logical(intToBits(k)[1:m])))
local<-function(ind,kind){q<-sort(pv[ind]);if(kind=='simes')min(1,min(length(q)*q/seq_along(q))) else min(1,length(q)*min(q))}
closure<-function(kind){loc<-sapply(members,local,kind=kind);sapply(masks,function(k)max(loc[bitwAnd(masks,k)==k]))}
cs<-closure('simes');cb<-closure('bonferroni');stopifnot(max(abs(cs[2^(0:7)]-adj$hommel))<1e-12,max(abs(cb[2^(0:7)]-adj$holm))<1e-12)
sets<-list(first2=1:2,first4=1:4,first6=1:6,all=1:8,custom=c(1,3,7))
bounds<-do.call(rbind,lapply(names(sets),function(nm)do.call(rbind,lapply(c('simes','bonferroni'),function(kind){cl<-if(kind=='simes')cs else cb;inds<-sets[[nm]];upper<-max(c(0,sapply(members[cl>.05],function(i)length(intersect(i,inds)))));data.frame(set=nm,method=kind,size=length(inds),true_lower=length(inds)-upper,false_upper=upper)}))))
write.csv(bounds,file.path(root,'data/ch15-closed-bounds.csv'),row.names=FALSE);write.csv(data.frame(mask=masks,local_Simes=sapply(members,local,kind='simes'),closed_Simes=cs,closed_Bonferroni=cb),file.path(root,'data/ch15-closure.csv'),row.names=FALSE)
# FDR experiment: 10 nonnull Uniform(0,.005) p-values and 90 independent true-null Uniform(0,1).
set.seed(20261024);B<-2000;fd<-matrix(NA,B,3);colnames(fd)<-c('R','V','FDP')
for(b in 1:B){p<-c(runif(10,0,.005),runif(90));rr<-which(p.adjust(p,'BH')<=.05);V<-sum(rr>10);fd[b,]<-c(length(rr),V,V/max(length(rr),1))}
write.csv(data.frame(draw=1:B,fd),file.path(root,'data/ch15-fdr-replicates.csv'),row.names=FALSE)
out<-capture.output({cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n');cat('Teaching high-dimensional dataset: 120 training, 240 independent test, 240 genes, 30 weak conditional signals; clinical age unpenalized.\n');cat('Training/test events',sum(d$event[tr]),sum(d$event[te]),'\n');print(perf);cat('Four-fold CVPL is full-minus-training risk-set loglikelihood, not held-out-only partial likelihood.\n');cat('Gaussian suppressor, true conditional coefficients 1,-.8; marginal X2 independent of event time.\n');print(supp);print(adj);print(bounds);cat('All 255 intersections enumerated. Singleton closed p matches Hommel / Holm <1e-12.\n');cat('2000 independent-p teaching repetitions, BH q=.05: empirical FDR',mean(fd[,3]),'Monte Carlo SE',sd(fd[,3])/sqrt(B),'FWER',mean(fd[,2]>0),' fraction FDP>.05',mean(fd[,3]>.05),'\n');cat('No original Van de Vijver data refit. No penalized, glmnet, cherry or hommel package executed. All data constructed.\n')})
writeLines(out,file.path(root,'code/chapter-15-results.txt'));cat(out,sep='\n')
