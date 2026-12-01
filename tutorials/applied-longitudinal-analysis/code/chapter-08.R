# Applied Longitudinal Analysis, chapter 8.
# Run: Rscript code/chapter-08.R. Original summaries and synthetic people are separate.
suppressPackageStartupMessages(library(nlme))
a<-commandArgs(FALSE);fpath<-sub('^--file=','',a[grepl('^--file=',a)])
root<-dirname(dirname(normalizePath(fpath)))
set.seed(20261022)
Gtrue<-matrix(c(4,-.6,-.6,.36),2,2)
rows<-lapply(1:60,function(i){
 n<-if(i %in% c(12,24)) 1 else 3+i%%4
 t<-c(0,.7,1.9,3.2,4.5,6)[1:n];if(n>1)t[-1]<-t[-1]+runif(n-1,-.06,.06)
 g<-as.integer(i>30);b<-drop(t(chol(Gtrue))%*%rnorm(2))
 data.frame(id=i,group=factor(g),time=t,y=20+.8*t+2*g+.5*g*t+b[1]+b[2]*t+rnorm(n,sd=1.2))
})
d<-do.call(rbind,rows)
write.csv(d,file.path(root,'data/chapter-08-teaching.csv'),row.names=FALSE)
fit<-lme(y~time*group,random=~time|id,data=d,method='REML',control=lmeControl(msMaxIter=300))
ri<-lme(y~time*group,random=~1|id,data=d,method='REML')
beta<-fixef(fit);G<-as.matrix(getVarCov(fit,type='random.effects'));s2<-fit$sigma^2
X<-model.matrix(~time*group,d);VB<-vcov(fit)
coefTab<-summary(fit)$tTable
print(coefTab);print(G);cat('residual variance',s2,'\n')
write.csv(coefTab,file.path(root,'data/chapter-08-teaching-fixed.csv'))
write.csv(G,file.path(root,'data/chapter-08-teaching-G.csv'))
# Independently reconstruct EBLUP and GLS covariance, compare to nlme.
A<-matrix(0,4,4);predrows<-list();blups<-list()
for(sid in unique(d$id)){
 di<-d[d$id==sid,];Xi<-model.matrix(~time*group,di);Zi<-cbind(1,di$time)
 Vi<-Zi%*%G%*%t(Zi)+diag(s2,nrow(di));Ki<-G%*%t(Zi)%*%solve(Vi)
 bi<-drop(Ki%*%(di$y-Xi%*%beta));A<-A+t(Xi)%*%solve(Vi,Xi)
 P0<-G-Ki%*%Zi%*%G;PEV<-P0+Ki%*%Xi%*%VB%*%t(Xi)%*%t(Ki)
 rb<-as.numeric(ranef(fit)[as.character(sid),])
 stopifnot(max(abs(rb-bi))<1e-6)
 blups[[length(blups)+1]]<-data.frame(id=sid,n=nrow(di),b0=bi[1],b1=bi[2],PEV0=PEV[1,1],PEV1=PEV[2,2])
 for(tstar in c(0,3,6)){
  nd<-data.frame(time=tstar,group=factor(di$group[1],levels=levels(d$group)))
  xx<-model.matrix(~time*group,nd);zz<-matrix(c(1,tstar),1,2)
  mu<-drop(xx%*%beta);muhat<-mu+drop(zz%*%bi)
  # Prediction error of latent individual mean, including beta uncertainty.
  w<-xx-zz%*%Ki%*%Xi
  vm<-drop(w%*%VB%*%t(w)+zz%*%P0%*%t(zz))
  predrows[[length(predrows)+1]]<-data.frame(id=sid,time=tstar,marginal=mu,individual=muhat,latent_SE=sqrt(vm),future_SE=sqrt(vm+s2))
 }
}
# nlme vcov uses the same GLS covariance in this fitted model.
stopifnot(max(abs(solve(A)-VB))<1e-6)
write.csv(do.call(rbind,blups),file.path(root,'data/chapter-08-teaching-blups.csv'),row.names=FALSE)
write.csv(do.call(rbind,predrows),file.path(root,'data/chapter-08-teaching-predictions.csv'),row.names=FALSE)
# A common time origin is a coordinate transformation when G is unstructured.
d$ct<-d$time-3
fc<-lme(y~ct*group,random=~ct|id,data=d,method='REML',control=lmeControl(msMaxIter=300))
T<-matrix(c(1,0,3,1),2,2);Gc<-as.matrix(getVarCov(fc,type='random.effects'))
cat('Centering: max prediction difference',max(abs(fitted(fit)-fitted(fc))),'; max G difference',max(abs(Gc-T%*%G%*%t(T))),'\n')
stopifnot(max(abs(fitted(fit)-fitted(fc)))<.002)
comparison<-data.frame(model=c('random_intercept','random_intercept_slope'),q=c(2,4),minus2REML=-2*c(as.numeric(logLik(ri)),as.numeric(logLik(fit))))
comparison$AICcov<-comparison$minus2REML+2*comparison$q
print(comparison);write.csv(comparison,file.path(root,'data/chapter-08-teaching-comparison.csv'),row.names=FALSE)
stat<-comparison$minus2REML[1]-comparison$minus2REML[2]
cat('RI vs RIS statistic',stat,'; textbook mixture chi1/chi2 p=',.5*pchisq(stat,1,lower.tail=FALSE)+.5*pchisq(stat,2,lower.tail=FALSE),'\n')
# Fixed-effect slope comparison with full covariance.
cc<-c(0,0,0,1);e<-drop(cc%*%beta);se<-sqrt(drop(cc%*%VB%*%cc))
cat('Teaching slope difference',e,'SE',se,'asymptotic CI',e+c(-1,1)*1.96*se,'\n')
# Book summary computations, not refits of original individuals.
fevG<-matrix(c(1.2207,-.0435,-.0435,.005),2,2)/100;fevE<-.3629/100
v<-function(t) drop(c(1,t)%*%fevG%*%c(1,t))+fevE
corr718<-drop(c(1,7)%*%fevG%*%c(1,18))/sqrt(v(7)*v(18))
cat('Book FEV corr ages7/18',corr718,'; exact height10pct ratio',exp(2.2372*log(1.1)),'\n')
pre<-.4171;post<-.4171+2.0471;preV<-1.6311;postV<-1.6311+2.7497-2*1.7505
cat('Book fat post variance',postV,'pre range',pre+c(-1,1)*1.96*sqrt(preV),'post range',post+c(-1,1)*1.96*sqrt(postV),'positive proportions',pnorm(pre/sqrt(preV)),pnorm(post/sqrt(postV)),'\n')
cat('Book ACTG early dual/triple log changes',16*-.0073,16*(-.0073+.0269),'late slope difference',.0269-.0277,'week40 level diff',.0269*40-.0277*24,'declining proportion triple',pnorm(-.0196/sqrt(.000923)),'\n')
crit<-uniroot(function(x).5*pchisq(x,1)+.5*pchisq(x,2)-.95,c(0,20))$root
cat('chi1/chi2 mixture .95 critical',crit,'\n')
# Hand-checkable figure math: random-intercept shrinkage.
stopifnot(abs((4*4/(4*4+16))-.5)<1e-12)
# Same n, different temporal spread: known beta/G; residuals are synthetic.
for(tt in list(c(0,1,2,3),c(0,.1,.2,.3))){
 Z<-cbind(1,tt);res<-3+1.2*tt+c(-.3,.2,-.1,.2)
 P<-solve(solve(Gtrue)+crossprod(Z)/1.44);bb<-drop(P%*%crossprod(Z,res)/1.44)
 print(c(spread=diff(range(tt)),b0=bb[1],b1=bb[2]))
}
cat(R.version.string,'; nlme',as.character(packageVersion('nlme')),'\n')
