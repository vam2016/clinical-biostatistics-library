# Teaching high-dimensional PH data and explicit proximal-gradient Cox fitting.
# No glmnet, pls or original breast-cancer patient data are used.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=7,width=120);library(survival);set.seed(20261025)
n<-360;p<-180;Z<-matrix(rnorm(n*p),n,p)
for(g in 0:5){ix<-(g*30+1):((g+1)*30);Z[,ix]<-sqrt(.6)*rnorm(n)+sqrt(.4)*Z[,ix]}
age<-rnorm(n);eta<-.35*age+.8*Z[,1]-.6*Z[,61]+.6*Z[,121]
T<-rexp(n,.12*exp(eta));C<-runif(n,1,9)
d<-data.frame(id=1:n,time=pmin(T,C),event=as.integer(T<=C),age=age,Z)
write.csv(d,file.path(root,'data/ch05-teaching.csv'),row.names=FALSE)
# Descending time: a risk set is a prefix. Data generated with no event-time ties.
lossfun<-function(X,time,event){
 o<-order(time,decreasing=TRUE);X<-X[o,,drop=FALSE];event<-event[o];nn<-nrow(X)
 function(b,gradient=FALSE){
  eta<-drop(X%*%b);shift<-max(eta);r<-exp(eta-shift);S<-cumsum(r)
  v<-sum(event*(log(S)+shift-eta))/nn
  if(!gradient)return(v)
  g<-drop(crossprod(X,r*rev(cumsum(rev(event/S)))-event))/nn
  list(value=v,gradient=g)
 }
}
fitprox<-function(X,time,event,lambda,mix,start=NULL,tol=1e-6){
 loss<-lossfun(X,time,event);pen<-c(0,rep(1,ncol(X)-1));b<-if(is.null(start))rep(0,ncol(X)) else start
 y<-b;momentum<-1;step<-1
 smooth<-function(v,gr=FALSE){a<-loss(v,gr);if(gr){a$value<-a$value+lambda*(1-mix)/2*sum(pen*v*v);a$gradient<-a$gradient+lambda*(1-mix)*pen*v;a}else a+lambda*(1-mix)/2*sum(pen*v*v)}
 for(it in 1:6000){
  a<-smooth(y,TRUE)
  repeat{
   raw<-y-step*a$gradient;nextb<-sign(raw)*pmax(abs(raw)-step*lambda*mix*pen,0);diff<-nextb-y
   if(smooth(nextb)<=a$value+sum(a$gradient*diff)+sum(diff*diff)/(2*step)+1e-12)break
   step<-step/2
  }
  g<-smooth(nextb,TRUE)$gradient;active<-abs(nextb)>1e-8
  kkt<-max(c(abs(g[pen==0]),abs(g[active&pen==1]+lambda*mix*sign(nextb[active&pen==1])),pmax(abs(g[!active&pen==1])-lambda*mix,0)))
  if(kkt<tol){b<-nextb;break}
  m<-(1+sqrt(1+4*momentum^2))/2;y<-nextb+(momentum-1)/m*(nextb-b);b<-nextb;momentum<-m
 }
 if(kkt>=tol)stop('Proximal fit failed KKT tolerance')
 list(coef=b,kkt=kkt,iterations=it)
}
uno<-function(time,event,score,tau=3){
 sf<-survfit(Surv(time,1-event)~1)
 Gleft<-function(t){ix<-which(sf$time<t);if(length(ix))tail(sf$surv[ix],1) else 1}
 num<-den<-0
 for(i in which(event==1 & time<tau)){
  j<-which(time>time[i]);if(!length(j))next;w<-1/Gleft(time[i])^2
  num<-num+w*sum((score[i]>score[j])+.5*(score[i]==score[j]));den<-den+w*length(j)
 }
 num/den
}
standardize<-function(a,b){mu<-colMeans(a);sd<-apply(a,2,sd);list(train=scale(a,mu,sd),test=scale(b,mu,sd))}
X<-as.matrix(d[,c('age',paste0('X',1:p))]);train<-1:120;test<-121:360
fold<-sample(rep(1:4,length.out=120));lambdas<-c(3.2,1.6,.8,.4,.2,.1,.05,.025,.0125)
ans<-list();cvrows<-list();coefficients<-list()
for(mix in c(0,.5,1)){
 cv<-matrix(NA,4,length(lambdas))
 for(k in 1:4){
  tr<-train[fold!=k];va<-train[fold==k];sc<-standardize(X[tr,],X[va,]);b<-NULL
  for(j in seq_along(lambdas)){
   fit<-fitprox(sc$train,d$time[tr],d$event[tr],lambdas[j],mix,b);b<-fit$coef
   cv[k,j]<-uno(d$time[va],d$event[va],drop(sc$test%*%b))
  }
 }
 best<-which.max(colMeans(cv));sc<-standardize(X[train,],X[test,]);fit<-fitprox(sc$train,d$time[train],d$event[train],lambdas[best],mix)
 b<-fit$coef;s1<-drop(sc$train%*%b);s2<-drop(sc$test%*%b)
 name<-c('Ridge','ElasticNet','Lasso')[match(mix,c(0,.5,1))]
 ans[[name]]<-data.frame(method=name,lambda=lambdas[best],genes=sum(abs(b[-1])>1e-7),inner_C=max(colMeans(cv)),train_C=uno(d$time[train],d$event[train],s1),test_C=uno(d$time[test],d$event[test],s2),KKT=fit$kkt)
 cvrows[[name]]<-data.frame(method=name,lambda=lambdas,C=colMeans(cv));coefficients[[name]]<-b
}
sc<-standardize(X[train,-1],X[test,-1]);pc<-svd(sc$train,nu=0,nv=5)$v
u1<-cbind(age=X[train,1],sc$train%*%pc);u2<-cbind(age=X[test,1],sc$test%*%pc)
fpc<-coxph(Surv(d$time[train],d$event[train])~u1,ties='breslow');bp<-coef(fpc)
ans[['PCR5']]<-data.frame(method='PCR5_preselected',lambda=NA,genes=p,inner_C=NA,train_C=uno(d$time[train],d$event[train],drop(u1%*%bp)),test_C=uno(d$time[test],d$event[test],drop(u2%*%bp)),KKT=NA)
res<-do.call(rbind,ans);write.csv(res,file.path(root,'data/ch05-performance.csv'),row.names=FALSE)
write.csv(do.call(rbind,cvrows),file.path(root,'data/ch05-inner-cv.csv'),row.names=FALSE)
write.csv(data.frame(variable=colnames(X),do.call(cbind,coefficients)),file.path(root,'data/ch05-coefficients.csv'),row.names=FALSE)
# Verify gradient and unpenalized small-dimensional special case independently.
Xs<-X[train,1:3];ll<-lossfun(Xs,d$time[train],d$event[train]);b0<-c(.1,-.2,.3);h<-1e-5
numericg<-sapply(1:3,function(j){v<-diag(3)[,j]*h;(ll(b0+v)-ll(b0-v))/(2*h)})
stopifnot(max(abs(numericg-ll(b0,TRUE)$gradient))<1e-7)
f0<-fitprox(Xs,d$time[train],d$event[train],0,0,tol=1e-8)
fc<-coxph(Surv(d$time[train],d$event[train])~Xs,ties='breslow')
stopifnot(max(abs(f0$coef-coef(fc)))<1e-5)
out<-capture.output({
 cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n')
 cat('Teaching data: training n=120, genomic p=180, test n=240; events=',sum(d$event[train]),sum(d$event[test]),'\n')
 cat('Four-fold inner CV uses fold-specific means/SDs; test set used only after tuning. Uno C at tau=3, half credit for score ties.\n');print(res)
 cat('Gradient maximum finite difference error:',max(abs(numericg-ll(b0,TRUE)$gradient)),'\n')
 cat('Unpenalized 3-variable beta difference vs coxph:',max(abs(f0$coef-coef(fc))),'\n')
 cat('Orthogonal quadratic teaching example z=1.2, lambda=.5: Lasso=',1.2-.5,'Ridge=',1.2/1.5,'EN mixing .5=',(1.2-.25)/1.25,'\n')
})
writeLines(out,file.path(root,'code/chapter-05-results.txt'));cat(out,sep='\n')
