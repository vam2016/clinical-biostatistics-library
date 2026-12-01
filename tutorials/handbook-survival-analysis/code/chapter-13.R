# Public survival::pbc, teaching reanalysis; not the book's original random splits.
args<-commandArgs(FALSE);script<-sub('^--file=','',args[grepl('^--file=',args)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=8,width=130);library(survival);set.seed(20261020)
data(pbc,package='survival');d<-pbc;d$event<-as.integer(d$status==2);d$years<-d$time/365.25;d$trial<-!is.na(d$trt)
write.csv(d,file.path(root,'data/ch13-pbc.csv'),row.names=FALSE,na='')
vars<-c('logbili','edema','age','stage','logalb','logprotime','ast','copper','ascites','trig','hepato','spiders','male','chol','alk.phos','platelet')
rawX<-function(d){data.frame(logbili=log(d$bili),edema=d$edema,age=d$age,stage=d$stage,logalb=log(d$albumin),logprotime=log(d$protime),ast=d$ast,copper=d$copper,ascites=d$ascites,trig=d$trig,hepato=d$hepato,spiders=d$spiders,male=as.integer(d$sex=='m'),chol=d$chol,alk.phos=d$alk.phos,platelet=d$platelet)}
# Fit imputation from the fitting subset only. A trial-stratum with no measured
# values uses the fitting-set overall median; no validation outcomes are used.
prep<-function(tr,va){
 a<-rawX(tr);b<-rawX(va)
 for(v in vars){
  fallback<-median(a[[v]],na.rm=TRUE);stopifnot(is.finite(fallback))
  for(g in c(FALSE,TRUE)){
   med<-median(a[[v]][tr$trial==g],na.rm=TRUE);if(!is.finite(med))med<-fallback
   a[[v]][tr$trial==g&is.na(a[[v]])]<-med;b[[v]][va$trial==g&is.na(b[[v]])]<-med
  }
 }
 list(train=data.frame(years=tr$years,event=tr$event,a),valid=data.frame(years=va$years,event=va$event,b))
}
fitcox<-function(a,vs){fo<-as.formula(paste('Surv(years,event) ~',if(length(vs))paste(vs,collapse='+') else '1'));coxph(fo,a,ties='breslow',x=TRUE,model=TRUE)}
forward<-function(a,k){
 chosen<-character();f<-fitcox(a,chosen);ic<-function(f)-2*f$loglik[length(f$loglik)]+k*length(coef(f));best<-ic(f)
 repeat{
  candidates<-setdiff(vars,chosen);if(!length(candidates))break
  fs<-lapply(candidates,function(v)fitcox(a,c(chosen,v)));ics<-sapply(fs,ic);j<-which.min(ics)
  if(ics[j]>=best-1e-8)break
  chosen<-c(chosen,candidates[j]);f<-fs[[j]];best<-ics[j]
 }
 list(fit=f,vars=chosen,ic=best)
}
score<-function(f,a){if(length(coef(f)))as.numeric(predict(f,a,type='lp',reference='zero')) else rep(0,nrow(a))}
# Explicit IPCW concordance. Earlier observed event must be <= tau; event-time
# ties excluded; score ties half credit. Requires the pooled censoring assumptions.
uno<-function(time,event,s,tau=8){
 sf<-survfit(Surv(time,1-event)~1);idx<-findInterval(time-1e-10,sf$time);g<-c(1,sf$surv)[idx+1]
 i<-which(event==1&time<=tau);num<-den<-0
 for(k in i){j<-which(time>time[k]);if(!length(j))next;w<-1/g[k]^2;num<-num+w*sum((s[k]>s[j])+.5*(s[k]==s[j]));den<-den+w*length(j)}
 if(den==0)NA_real_ else num/den
}
methods<-c('Forward_AIC','Forward_event_BIC','Full16')
models<-function(a){list(Forward_AIC=forward(a,2),Forward_event_BIC=forward(a,log(sum(a$event))),Full16=list(fit=fitcox(a,vars),vars=vars))}
# Stratify only the initial allocation by randomized / nonrandomized origin.
hold<-sort(c(sample(which(d$trial),156),sample(which(!d$trial),53)));dev<-setdiff(seq_len(nrow(d)),hold)
write.csv(data.frame(id=d$id,role=ifelse(seq_len(nrow(d))%in%hold,'holdout','development')),file.path(root,'data/ch13-split.csv'),row.names=FALSE)
M<-40;cv<-matrix(NA,M,3,dimnames=list(NULL,methods));size<-cv
for(r in 1:M){
 tr<-sample(dev,139);va<-setdiff(dev,tr);a<-prep(d[tr,],d[va,]);mm<-models(a$train)
 for(m in methods){cv[r,m]<-uno(a$valid$years,a$valid$event,score(mm[[m]]$fit,a$valid));size[r,m]<-length(mm[[m]]$vars)}
}
cvout<-data.frame(method=methods,mean_C=colMeans(cv),SD_across_splits=apply(cv,2,sd),median_size=apply(size,2,median));write.csv(cvout,file.path(root,'data/ch13-development-cv.csv'),row.names=FALSE)
# Primary choice uses development CV only. SD is split variability, not a SE.
winner<-methods[which.max(cvout$mean_C)];pr<-prep(d[dev,],d[hold,]);mm<-models(pr$train)
perf<-do.call(rbind,lapply(methods,function(m)data.frame(method=m,variables=length(mm[[m]]$vars),development_apparent_C=uno(pr$train$years,pr$train$event,score(mm[[m]]$fit,pr$train)),holdout_C=uno(pr$valid$years,pr$valid$event,score(mm[[m]]$fit,pr$valid)),chosen_in_development=m==winner)))
write.csv(perf,file.path(root,'data/ch13-performance.csv'),row.names=FALSE)
# Comparators on holdout are descriptive only; never used to change winner.
f<-mm[[winner]]$fit;sh<-score(f,pr$valid);sdv<-score(f,pr$train)
B<-399;boot<-rep(NA_real_,B)
for(r in 1:B){ii<-sample(seq_along(sh),replace=TRUE);boot[r]<-uno(pr$valid$years[ii],pr$valid$event[ii],sh[ii])}
ci<-quantile(boot,c(.025,.975),na.rm=TRUE);write.csv(data.frame(draw=1:B,C=boot),file.path(root,'data/ch13-holdout-bootstrap.csv'),row.names=FALSE)
# Thresholds learned on development, never selected using holdout outcomes.
cut<-quantile(sdv,c(1/3,2/3));grp<-cut(sh,c(-Inf,cut,Inf),labels=c('Low','Middle','High'));dd<-data.frame(pr$valid,score=sh,group=grp,id=d$id[hold]);write.csv(dd,file.path(root,'data/ch13-holdout-scores.csv'),row.names=FALSE)
km<-survfit(Surv(years,event)~group,dd);kms<-summary(km,rmean=8)$table;write.csv(kms,file.path(root,'data/ch13-holdout-rmst.csv'))
# Prespecified group comparison; conditional inference for a fixed trained rule.
lr<-survdiff(Surv(years,event)~group,dd)
# Pure-noise experiment differs from the book: select the best of 20 univariate
# fits in each of 300 independent training sets, then evaluate the locked score.
R<-300;noise<-matrix(NA,R,7);colnames(noise)<-c('minimum_naive_P','apparent_C','test_C','best_LR','AIC_selects_one','event_BIC_selects_one','training_events')
for(r in 1:R){
 n<-240;p<-20;X<-matrix(rnorm(n*p),n,p);T<-rexp(n,.12);C<-rexp(n,.08);t<-pmin(T,C);e<-as.integer(T<=C);tr<-1:120;te<-121:240
 fs<-lapply(1:p,function(j)coxph(Surv(t[tr],e[tr])~X[tr,j],ties='breslow'))
 lrs<-sapply(fs,function(f)2*diff(f$loglik));j<-which.max(lrs);s<-X[,j]*coef(fs[[j]])
 noise[r,]<-c(pchisq(lrs[j],1,lower.tail=FALSE),uno(t[tr],e[tr],s[tr],8),uno(t[te],e[te],s[te],8),lrs[j],lrs[j]>2,lrs[j]>log(sum(e[tr])),sum(e[tr]))
}
write.csv(data.frame(draw=1:R,noise),file.path(root,'data/ch13-noise-selection.csv'),row.names=FALSE)
# Independent hand check: no censoring, a perfectly ordered score has C=1,
# constant scores have C=.5, reversed scores C=0.
stopifnot(uno(1:4,rep(1,4),4:1,8)==1,uno(1:4,rep(1,4),rep(0,4),8)==.5,uno(1:4,rep(1,4),1:4,8)==0)
# Finite-sample ratio is not claimed unbiased; no external-validation claim.
out<-capture.output({
 cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n')
 cat('Public PBC rows=',nrow(d),' deaths=',sum(d$event),' transplanted=',sum(d$status==1),' censored=',sum(d$status==0),'\n')
 cat('Development / holdout:',length(dev),length(hold),'deaths',sum(d$event[dev]),sum(d$event[hold]),'\n')
 cat('40 repeated development splits: 139 fitting / 70 validation. tau=8 years. Breslow ties.\n');print(cvout)
 cat('Winner locked before holdout:',winner,'\n');print(perf);cat('Selected covariates:',paste(mm[[winner]]$vars,collapse=', '),'\n')
 cat('399 fixed-rule holdout bootstraps, valid=',sum(is.finite(boot)),' percentile CI:',ci,'\n');print(kms);cat('Prespecified group logrank P=',pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE),'\n')
 cat('300 pure-noise experiments, best of 20 univariate Cox fits; not stepwise full-subset search.\n')
 print(colMeans(noise));cat('Fraction min naive P<.05:',mean(noise[,1]<.05),'\n')
 cat('Independent no-censoring C checks passed. No glmnet, UnoC package, or original 200/5000-run procedure executed.\n')
})
writeLines(out,file.path(root,'code/chapter-13-results.txt'));cat(out,sep='\n')
