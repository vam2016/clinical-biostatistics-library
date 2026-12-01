# Same teaching data as chapter 14. PQL, Laplace, AGHQ and first-order MQL.
a<-commandArgs(FALSE);self<-sub('^--file=','',a[grepl('^--file=',a)])
root<-normalizePath(file.path(dirname(self),'..')); library(nlme); library(MASS); library(lme4)
D<-read.csv(file.path(root,'data/ch14-binary-teaching.csv'));D$id<-factor(D$id)
# Fix working residual scale = 1, unlike glmmPQL's ordinary estimated scale.
pql<-glmmPQL(y~time*group,random=~1|id,family=binomial,data=D,niter=100,verbose=FALSE,control=lmeControl(sigma=1,maxIter=150,msMaxIter=150))
pqlFree<-glmmPQL(y~time*group,random=~1|id,family=binomial,data=D,niter=100,verbose=FALSE)
# First-order MQL: working response around fixed predictor, never fitted random effects.
X<-model.matrix(~time*group,D); beta<-coef(glm(y~time*group,binomial,data=D)); tau2<-1
trace<-NULL
for(it in 1:100){
 eta<-drop(X%*%beta); mu<-plogis(eta); delta<-pmax(mu*(1-mu),1e-8)
 D$zz<-eta+(D$y-mu)/delta; D$invwt<-1/delta
 fit<-lme(zz~time*group,random=~1|id,data=D,weights=varFixed(~invwt),method='ML',control=lmeControl(sigma=1,maxIter=150,msMaxIter=150))
 newb<-fixef(fit);newtau<-as.numeric(VarCorr(fit)[1,'Variance']);change<-max(abs(c(newb-beta,newtau-tau2)))
 trace<-rbind(trace,c(iteration=it,newb,tau2=newtau,change=change)); beta<-newb;tau2<-newtau
 if(change<1e-7)break
}
stopifnot(change<1e-7)
# MQL cluster sandwich on original binary scale; no extra finite-sample correction.
mu<-plogis(drop(X%*%beta));delta<-mu*(1-mu);B<-matrix(0,ncol(X),ncol(X));meat<-B
for(ii in split(seq_len(nrow(D)),D$id)){
 Xi<-X[ii,,drop=FALSE];d<-delta[ii]; V<-diag(d)+tau2*tcrossprod(d)
 Di<-d*Xi; Ui<-crossprod(Di,solve(V,D$y[ii]-mu[ii])); B<-B+crossprod(Di,solve(V,Di));meat<-meat+tcrossprod(Ui)
}
rob<-solve(B)%*%meat%*%solve(B)
readFit<-function(f,label,kind='glmer'){
 if(kind=='glmer')c(method=label,fixef(f),tau2=as.numeric(VarCorr(f)$id),scale=1,SEinteraction=sqrt(diag(vcov(f)))[4])
 else c(method=label,fixef(f),tau2=as.numeric(nlme::VarCorr(f)[1,'Variance']),scale=f$sigma^2,SEinteraction=sqrt(diag(vcov(f)))[4])
}
ctrl<-glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))
Q<-glmer(y~time*group+(1|id),data=D,family=binomial,nAGQ=40,control=ctrl)
L<-update(Q,nAGQ=1)
T<-rbind(readFit(Q,'AGHQ40'),readFit(L,'Laplace'),readFit(pql,'PQL-fixed-scale','pql'),readFit(pqlFree,'PQL-free-scale','pql'),c(method='MQL-first-order',beta,tau2=tau2,scale=1,SEinteraction=sqrt(diag(rob))[4]))
write.csv(T,file.path(root,'data/ch15-estimation-results.csv'),row.names=FALSE)
write.csv(trace,file.path(root,'data/ch15-mql-iterations.csv'),row.names=FALSE)
print(T);cat('MQL iterations',it,'final maximum change',change,'\n');cat('PQL logLik:',as.numeric(logLik(pql)),'\n');cat('MASS',as.character(packageVersion('MASS')),'nlme',as.character(packageVersion('nlme')),'\n')
