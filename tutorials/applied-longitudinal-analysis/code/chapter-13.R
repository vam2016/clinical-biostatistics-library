# Self-written educational GEE. R base + MASS; no gee/geepack dependency.
# Complete synthetic data; no MCAR/MAR dropout analysis. HC0 cluster sandwich.
args<-commandArgs(FALSE);filearg<-sub('^--file=','',args[grepl('^--file=',args)]);root<-normalizePath(file.path(dirname(filearg),'..'))
gee_teach <- function(d,family=c('binomial','poisson'),working=c('independence','exchangeable','ar1')){
 family<-match.arg(family);working<-match.arg(working);d<-d[order(d$id,d$time),];X<-model.matrix(~group*time+x,d);y<-d$y;off<-if('exposure'%in%names(d))log(d$exposure) else rep(0,nrow(d));ids<-split(seq_len(nrow(d)),d$id)
 fam<-if(family=='binomial')binomial() else poisson();b<-coef(glm.fit(X,y,family=fam,offset=off));clip<-FALSE
 calc<-function(beta){
 eta<-as.vector(X%*%beta+off);mu<-if(family=='binomial')plogis(eta) else exp(eta);v<-if(family=='binomial')mu*(1-mu) else mu;der<-v
 if(any(v<1e-10)||any(!is.finite(v)))stop('Invalid mean variance')
 e<-(y-mu)/sqrt(v);phi<-if(family=='binomial')1 else mean(e^2)
 products<-unlist(lapply(ids,function(ii){if(working=='exchangeable'){E<-outer(e[ii],e[ii]);E[upper.tri(E)]}else if(working=='ar1'){e[ii[-length(ii)]]*e[ii[-1]]}else numeric()}))
 a<-if(length(products))mean(products)/phi else 0
 low<-if(working=='exchangeable')-1/(max(lengths(ids))-1)+.02 else -.95
 clipped<-a<low||a>.95;a<-max(low,min(.95,a))
 B<-matrix(0,ncol(X),ncol(X));U<-rep(0,ncol(X));scores<-matrix(NA,length(ids),ncol(X));dist<-numeric(length(ids));k<-0
 for(ii in ids){k<-k+1;n<-length(ii);R<-if(working=='exchangeable')matrix(a,n,n) else if(working=='ar1')a^abs(outer(seq_len(n),seq_len(n),'-')) else diag(n);diag(R)<-1
  V<-phi*outer(sqrt(v[ii]),sqrt(v[ii]))*R;Di<-X[ii,,drop=FALSE]*der[ii];ViD<-solve(V,Di);r<-y[ii]-mu[ii];ui<-as.vector(crossprod(ViD,r));B<-B+crossprod(Di,ViD);U<-U+ui;scores[k,]<-ui;dist[k]<-sum(r*solve(V,r))
 }
 list(B=B,U=U,scores=scores,mu=mu,a=a,phi=phi,clip=clipped,dist=dist)
 }
 for(it in 1:100){z<-calc(b);step<-as.vector(solve(z$B,z$U));clip<-clip||z$clip;b<-b+step;if(max(abs(step))<1e-10)break}
 if(it==100)stop('Nonconvergence');z<-calc(b);bread<-solve(z$B);sand<-bread%*%crossprod(z$scores)%*%bread
 stopifnot(max(abs(z$U))<1e-6,all(eigen(sand,symmetric=TRUE)$values>0))
 names(b)<-colnames(X);list(beta=b,model=bread,robust=sand,alpha=z$a,phi=z$phi,iterations=it,score_max=max(abs(z$U)),clipped=clip,scores=z$scores,mu=z$mu,ids=names(ids),dist=z$dist,X=X,data=d)
}
set.seed(13021);N<-220;n<-4;ids<-rep(1:N,each=n);t<-rep(0:3,N);g<-rep(rep(0:1,each=N/2),each=n);x<-rep(rnorm(N),each=n)
p<-plogis(-.8+.15*g+.2*t-.3*g*t+.25*x)
z<-rep(rnorm(N),each=n)*sqrt(.55)+rnorm(N*n)*sqrt(.45)
d<-data.frame(id=ids,group=g,time=t,x=x,y=as.integer(z<qnorm(p)))
work<-c('independence','exchangeable','ar1');fits<-setNames(lapply(work,function(w)gee_teach(d,'binomial',w)),work)
glm0<-glm(y~group*time+x,binomial(),data=d);stopifnot(max(abs(coef(glm0)-fits[[1]]$beta))<1e-7)
resultfun<-function(f,k){data.frame(model=k,term=names(f$beta),estimate=f$beta,model_se=sqrt(diag(f$model)),robust_se=sqrt(diag(f$robust)),alpha=f$alpha,phi=f$phi,iterations=f$iterations,score_max=f$score_max,alpha_clipped=f$clipped)}
br<-do.call(rbind,lapply(names(fits),function(k)resultfun(fits[[k]],k)))
# Shared-Gamma counts: exact marginal log mean, NB2 variance, time-varying correlations.
Nc<-150;nc<-4;dc<-data.frame(id=rep(1:Nc,each=nc),group=rep(rep(0:1,each=Nc/2),each=nc),time=rep(0:3,Nc),x=rep(rnorm(Nc),each=nc),exposure=rep(c(1,2,1.5,2.5),Nc))
mc<-with(dc,exposure*exp(.7-.2*group+.1*time-.15*group*time+.2*x));u<-rep(rgamma(Nc,shape=2,scale=.5),each=nc);dc$y<-rpois(nrow(dc),mc*u)
cfits<-setNames(lapply(work,function(w)gee_teach(dc,'poisson',w)),work);cr<-do.call(rbind,lapply(names(cfits),function(k)resultfun(cfits[[k]],k)))
# Ordinal GEE with exact within-occasion cumulative-indicator covariance,
# working independence BETWEEN occasions, sandwich clustered by person.
No<-180;no<-3;K<-4;od<-data.frame(id=rep(1:No,each=no),group=rep(rep(0:1,each=No/2),each=no),time=rep(0:2,No));oa<-c(-1.2,.4,1.7)
ox<-model.matrix(~group*time,od)[,-1];oe<-as.vector(ox%*%c(.1,.2,.15));oz<-sqrt(.5)*rep(rnorm(No),each=no)+sqrt(.5)*rnorm(nrow(od));ou<-pnorm(oz);FF<-sapply(oa,function(a)plogis(a+oe));od$y<-ordered(1+rowSums(ou>FF))
po<-MASS::polr(y~group*time,data=od,method='logistic',Hess=TRUE);bo<-c(po$zeta,-coef(po));oi<-split(seq_len(nrow(od)),od$id)
ocalc<-function(b){
 cuts<-b[1:3];if(any(diff(cuts)<=0))stop('Threshold order');eta<-as.vector(ox%*%b[4:6]);F<-sapply(cuts,function(a)plogis(a+eta));B<-matrix(0,6,6);U<-rep(0,6);sc<-matrix(0,No,6)
 for(i in seq_along(oi)){ui<-rep(0,6)
  for(j in oi[[i]]){fj<-F[j,];V<-outer(fj,fj,function(a,b)pmin(a,b))-outer(fj,fj);D<-cbind(diag(3),matrix(rep(ox[j,],each=3),3))*as.vector(fj*(1-fj));r<-as.numeric(as.integer(od$y[j])<=1:3)-fj;viD<-solve(V,D);B<-B+crossprod(D,viD);ui<-ui+as.vector(crossprod(viD,r))}
  sc[i,]<-ui;U<-U+ui
 };list(B=B,U=U,scores=sc)
}
for(ito in 1:60){o<-ocalc(bo);step<-as.vector(solve(o$B,o$U));a<-1;while(any(diff((bo+a*step)[1:3])<=0))a<-a/2;bo<-bo+a*step;if(max(abs(a*step))<1e-10)break}
o<-ocalc(bo);ov<-solve(o$B);os<-ov%*%crossprod(o$scores)%*%ov;stopifnot(max(abs(o$U))<1e-6,max(abs(bo-c(po$zeta,-coef(po))))<.001)
or<-data.frame(term=c('cut1','cut2','cut3','group','time','group_time'),estimate=bo,model_se=sqrt(diag(ov)),robust_se=sqrt(diag(os)),score_max=max(abs(o$U)))
# Exact deletion of three persons with largest score-norm, not automatic exclusion.
fe<-fits[['exchangeable']];ranki<-order(rowSums(fe$scores^2),decreasing=TRUE)[1:3]
del<-do.call(rbind,lapply(ranki,function(j){ident<-as.integer(fe$ids[j]);ff<-gee_teach(d[d$id!=ident,],'binomial','exchangeable');data.frame(id=ident,interaction_full=fe$beta['group:time'],interaction_deleted=ff$beta['group:time'],difference=ff$beta['group:time']-fe$beta['group:time'])}))
# Time-3 log OR contrasts, include coefficient covariance.
cc<-c(0,1,0,0,3);contrasts<-do.call(rbind,lapply(names(fits),function(k){f<-fits[[k]];est<-sum(cc*f$beta);se<-sqrt(as.numeric(t(cc)%*%f$robust%*%cc));data.frame(model=k,time=3,log_OR=est,se=se,OR=exp(est),lo=exp(est-1.96*se),hi=exp(est+1.96*se))}))
for(k in c('binary-teaching','count-teaching','ordinal-teaching','binary-results','count-results','ordinal-results','deletion','contrasts'))write.csv(switch(k,'binary-teaching'=d,'count-teaching'=dc,'ordinal-teaching'=od,'binary-results'=br,'count-results'=cr,'ordinal-results'=or,'deletion'=del,'contrasts'=contrasts),file.path(root,paste0('data/chapter-13-',k,'.csv')),row.names=FALSE)
# Tiny JS data payload for offline plots; generated only from this run.
num<-function(x)paste(sprintf('%.12g',x),collapse=',')
entries<-sapply(names(fits),function(k){f<-fits[[k]];ct<-contrasts[contrasts$model==k,];paste0('"',k,'":{beta:[',num(f$beta),'],modelSE:[',num(sqrt(diag(f$model))),'],robustSE:[',num(sqrt(diag(f$robust))),'],alpha:',num(f$alpha),',iterations:',f$iterations,',contrast:[',num(c(ct$OR,ct$lo,ct$hi)),']}')})
writeLines(paste0('window.ALAGEEData={',paste(entries,collapse=','),'};'),file.path(root,'assets/gee-data.js'))
print(br[br$term=='group:time',]);print(cr[cr$term=='group:time',]);print(or);print(del);print(contrasts)
# Exact asymptotic feedback counterexample with scalar slope, zero intercept.
set.seed(13521);nf<-100000;aa<-1;xx1<-rnorm(nf);ee1<-rnorm(nf);xx2<-aa*ee1+rnorm(nf);xx<-cbind(xx1,xx2);yy<-xx+cbind(ee1,rnorm(nf))
fr<-do.call(rbind,lapply(c(0,.3,.6,.9),function(r){W<-solve(matrix(c(1,r,r,1),2));bh<-sum((xx%*%W)*yy)/sum((xx%*%W)*xx);target<-1-r*aa/(2+aa^2);stopifnot(abs(bh-target)<.015);data.frame(working_rho=r,estimate=bh,probability_limit=target)}))
write.csv(fr,file.path(root,'data/chapter-13-feedback.csv'),row.names=FALSE);print(fr)
