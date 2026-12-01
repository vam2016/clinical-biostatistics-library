# Actual original aggregate counts: book Table 16.1, printed page 480.
a<-commandArgs(FALSE);self<-sub('^--file=','',a[grepl('^--file=',a)])
root<-normalizePath(file.path(dirname(self),'..')); library(lme4)
A<-data.frame(sequence=rep(c('PA','AP'),each=4),y1=rep(c(1,1,0,0),2),y2=rep(c(1,0,1,0),2),count=c(6,0,6,22,9,4,2,18))
write.csv(A,file.path(root,'data/ch16-ecg-table16-1.csv'),row.names=FALSE)
D<-NULL;id<-0
for(i in seq_len(nrow(A)))if(A$count[i]>0)for(j in seq_len(A$count[i])){
 id<-id+1;D<-rbind(D,data.frame(id=id,period=0:1,trt=if(A$sequence[i]=='PA')0:1 else 1:0,y=c(A$y1[i],A$y2[i])))
};D$id<-factor(D$id)
write.csv(D,file.path(root,'data/ch16-ecg-expanded.csv'),row.names=FALSE)
Ks<-c(1,5,10,20,50,100);ctrl<-glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=300000))
fits<-lapply(Ks,function(k)glmer(y~trt+period+(1|id),data=D,family=binomial,nAGQ=k,control=ctrl))
T<-do.call(rbind,lapply(seq_along(Ks),function(i){m<-fits[[i]];c(K=Ks[i],fixef(m),tau2=as.numeric(VarCorr(m)$id),SEtrt=sqrt(diag(vcov(m)))[2])}))
write.csv(T,file.path(root,'data/ch16-ecg-agq.csv'),row.names=FALSE)
# Working independence GEE = pooled logistic root, with cluster sandwich.
g<-glm(y~trt+period,family=binomial,data=D);X<-model.matrix(g);p<-fitted(g);B<-crossprod(X,p*(1-p)*X)
U<-rowsum(X*drop(D$y-p),D$id);rob<-solve(B)%*%crossprod(U)%*%solve(B)
G<-data.frame(term=names(coef(g)),estimate=coef(g),robustSE=sqrt(diag(rob)))
write.csv(G,file.path(root,'data/ch16-ecg-independence-gee.csv'),row.names=FALSE)
# Corrected conditional likelihood on discordant pairs; .25 is a sensitivity weight,
# not a real patient. Two independent binomial terms, analytic solution and curvature.
ca<-.25;lrPA<-log(6/ca);lrAP<-log(4/2)
bt<-(lrPA+lrAP)/2; bp<-(lrPA-lrAP)/2;se<-.5*sqrt(1/6+1/ca+1/4+1/2)
C<-data.frame(correction=ca,trt=bt,period=bp,SEtrt=se,OR=exp(bt))
write.csv(C,file.path(root,'data/ch16-ecg-conditional-sensitivity.csv'),row.names=FALSE)
print(T); print(G); print(C)
cat('Pattern totals S=0,1,2:',sum(A$count[A$y1+A$y2==0]),sum(A$count[A$y1+A$y2==1]),sum(A$count[A$y1+A$y2==2]),'\n')
# Exact marginalization identity and its derivative, not a fitted marginal GLM.
M<-function(eta,tau)integrate(function(z)plogis(eta+tau*z)*dnorm(z),-Inf,Inf,rel.tol=1e-10)$value
V<-function(eta,tau)integrate(function(z){p<-plogis(eta+tau*z);p*(1-p)*dnorm(z)},-Inf,Inf,rel.tol=1e-10)$value
cat('Local attenuation at eta=0,tau=2:',V(0,2)/(M(0,2)*(1-M(0,2))),'approx',1/sqrt(1+.346*4),'\n')
