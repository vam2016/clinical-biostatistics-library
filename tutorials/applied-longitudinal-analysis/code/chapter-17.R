# Teaching simulation following book Section 17.4; new seed, not original figure data.
a<-commandArgs(FALSE);self<-sub('^--file=','',a[grepl('^--file=',a)]);root<-normalizePath(file.path(dirname(self),'..'))
library(nlme);set.seed(172022);N<-1000;tt<-1:5;rho<-.7;mu<-5+.25*tt
S<-outer(tt,tt,function(x,y)rho^abs(x-y));Y<-matrix(rnorm(N*5),N,5)%*%chol(S);Y<-sweep(Y,2,mu,'+');U<-matrix(runif(N*5),N,5)
fits<-NULL;means<-NULL;all<-NULL
for(mode in c('MCAR','MAR','MNAR')){
 R<-matrix(1,N,5)
 for(j in 2:5){ lp<--.5+if(mode=='MAR').5*(Y[,j-1]-mu[j-1]) else if(mode=='MNAR').5*(Y[,j]-mu[j]) else 0;R[,j]<-R[,j-1]*(U[,j]>plogis(lp)) }
 d<-data.frame(id=rep(1:N,each=5),time=rep(tt,N),y=as.vector(t(Y)),R=as.vector(t(R)));d$observed<-ifelse(d$R==1,d$y,NA)
 m<-gls(observed~time,correlation=corAR1(form=~time|id),data=d,na.action=na.omit,method='ML')
 o<-lm(observed~time,data=d);X<-model.matrix(o);res<-residuals(o);ids<-d$id[!is.na(d$observed)];Ui<-rowsum(X*drop(res),ids);bread<-solve(crossprod(X));rob<-bread%*%crossprod(Ui)%*%bread
 fits<-rbind(fits,data.frame(mechanism=mode,method=c('observed-normal-ML','working-independence'),intercept=c(coef(m)[1],coef(o)[1]),slope=c(coef(m)[2],coef(o)[2]),SEslope=c(sqrt(vcov(m)[2,2]),sqrt(rob[2,2]))))
 for(j in 1:5)means<-rbind(means,data.frame(mechanism=mode,time=j,true=mu[j],complete=mean(Y[,j]),observed=mean(Y[R[,j]==1,j]),n=sum(R[,j])))
 d$mechanism<-mode;all<-rbind(all,d)
}
write.csv(fits,file.path(root,'data/ch17-missing-fits.csv'),row.names=FALSE);write.csv(means,file.path(root,'data/ch17-missing-means.csv'),row.names=FALSE);write.csv(all,file.path(root,'data/ch17-teaching-missing.csv'),row.names=FALSE)
print(fits);print(means)
# MCAR within treatment groups, no differential change: LOCF creates an effect.
g0<-4;g1<-4;p0<-.9;p1<-.5
cat('True difference',g1-g0,'LOCF difference',p1*g1-p0*g0,'\n')
