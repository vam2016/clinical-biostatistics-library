# Teaching interval-censoring. No original CMV or breast-cancer records.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
library(survival);options(digits=8,width=135);set.seed(20261028)
savecsv<-function(d,name)write.csv(d,file.path(root,paste0('data/ch18-',name,'.csv')),row.names=FALSE)
# Finite cell representation; last cell (5, infinity] has representative 6
# solely for interval membership, NOT an estimated exact event time.
d<-data.frame(id=1:10,L=c(0,0,1,2,3,4,1,2,0,3),R=c(1,2,3,4,5,Inf,4,5,3,Inf));grid<-1:6
A<-t(vapply(1:nrow(d),function(i)as.numeric(grid>d$L[i]&grid<=d$R[i]),numeric(6)))
ll<-function(p)sum(log(A%*%p));p<-rep(1/6,6);trace<-data.frame(iteration=0,loglik=ll(p),t(p));names(trace)[3:8]<-paste0('p',1:6)
for(k in 1:100000){q<-as.vector(A%*%p);newp<-p*colSums(A/q)/nrow(A);p<-newp;trace<-rbind(trace,c(k,ll(p),p));g<-colSums(A/as.vector(A%*%p));if(max(g-nrow(A))<1e-9)break}
stopifnot(max(g-nrow(A))<1e-8,all(diff(trace$loglik)>-1e-10),abs(sum(p)-1)<1e-12)
opt<-optim(rep(0,5),function(b){v<-c(b,0);pp<-exp(v-max(v));-ll(pp/sum(pp))},method='BFGS',control=list(maxit=20000,reltol=1e-13));stopifnot(abs(-opt$value-ll(p))<1e-5)
fit<-survfit(Surv(L,R,type='interval2')~1,d,se.fit=FALSE)
savecsv(d,'ten-intervals');savecsv(data.frame(cell=c('(0,1]','(1,2]','(2,3]','(3,4]','(4,5]','(5,infinity]'),mass=p,gradient=g),'npmle');savecsv(trace,'em-trace');savecsv(as.data.frame(A),'incidence-matrix')
# Parametric Weibull PH, expressed as AFT in survreg; random inspection phases
# are independent of T conditional on z. Administrative observation ends at 12.
n<-700;z<-rbinom(n,1,.5);shape<-1.3;T<-(-log(runif(n))/(.05*exp(log(1.7)*z)))^(1/shape);phase<-runif(n,.2,2.5);L<-R<-numeric(n)
for(i in 1:n){vis<-seq(phase[i],12,by=2.5);lo<-vis[vis<T[i]];hi<-vis[vis>=T[i]];L[i]<-if(length(lo))max(lo) else 0;R[i]<-if(length(hi))min(hi) else Inf}
big<-data.frame(id=1:n,z=z,L=L,R=R);savecsv(big,'weibull-teaching')
f<-survreg(Surv(L,R,type='interval2')~z,big,dist='weibull');sigma<-f$scale;loghr<--coef(f)['z']/sigma;gr<-c(0,-1/sigma,coef(f)['z']/sigma);se<-sqrt(as.numeric(t(gr)%*%vcov(f)%*%gr));shapehat<-1/sigma
# Midpoint imputation with right censoring retained; never recommended as truth.
big$mid<-ifelse(is.finite(R),(L+R)/2,L);big$detected<-is.finite(R);mid<-coxph(Surv(mid,detected)~z,big)
# Correct manual likelihood vs survreg value, using stable log differences.
nll<-function(v){a<-v[1];b<-v[2];sh<-exp(v[3]);HL<-exp(a+b*z)*L^sh;HR<-exp(a+b*z)*R^sh;sum(HL-log(-expm1(-(HR-HL))))}
man<-optim(c(-3,.4,0),nll,method='BFGS',control=list(reltol=1e-12,maxit=2000));stopifnot(abs(man$value+as.numeric(logLik(f)))<1e-5,abs(man$par[2]-loghr)<1e-4)
pr<-data.frame(method=c('interval Weibull PH','midpoint Cox'),logHR=c(loghr,coef(mid)),SE=c(se,sqrt(vcov(mid)[1,1])),HR=exp(c(loghr,coef(mid))));savecsv(pr,'regression-results')
# Repeat to show differences over 120 independent cohorts, not one lucky draw.
rs<-replicate(120,{zz<-rbinom(500,1,.5);tt<-(-log(runif(500))/(.05*exp(log(1.7)*zz)))^(1/shape);ph<-runif(500,.2,5);ll0<-rr<-numeric(500);for(i in 1:500){vis<-seq(ph[i],12,by=5);a<-vis[vis<tt[i]];b<-vis[vis>=tt[i]];ll0[i]<-if(length(a))max(a) else 0;rr[i]<-if(length(b))min(b) else Inf};dd<-data.frame(z=zz,L=ll0,R=rr);ff<-survreg(Surv(L,R,type='interval2')~z,dd,dist='weibull');m<-ifelse(is.finite(rr),(ll0+rr)/2,ll0);fm<-coxph(Surv(m,is.finite(rr))~zz);c(interval=-coef(ff)['z']/ff$scale,midpoint=coef(fm))});rs<-t(rs);colnames(rs)<-c('interval','midpoint');savecsv(data.frame(draw=1:120,rs),'imputation-simulation')
# Analytic checks used in graphs.
lam<-.2;savecsv(data.frame(lambda=lam,L=2,R=5,interval_mass=exp(-lam*2)-exp(-lam*5),midpoint_density=lam*exp(-lam*3.5)),'mass-fixture')
clayton<-function(u,v,theta)if(theta==0)u*v else (u^(-theta)+v^(-theta)-1)^(-1/theta)
biv<-do.call(rbind,lapply(c(0,.5,1,2,4),function(th){F<-function(a,b)clayton(1-exp(-.2*a),1-exp(-.3*b),th);data.frame(theta=th,rectangle_probability=F(5,4)-F(2,4)-F(5,1)+F(2,1),kendall_tau=th/(th+2))}));savecsv(biv,'bivariate-fixture')
cr<-data.frame(t=c(5,10,20),lambda1=.03,lambda2=.01);cr$F1<-.75*(-expm1(-.04*cr$t));cr$F2<-.25*(-expm1(-.04*cr$t));cr$S<-exp(-.04*cr$t);stopifnot(max(abs(cr$F1+cr$F2+cr$S-1))<1e-14);savecsv(cr,'competing-fixture')
out<-capture.output({cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n');cat('10 intervals finite-cell EM iterations',k,'loglik',ll(p),'max KKT excess',max(g-10),'\n');print(data.frame(cell=1:6,mass=p,gradient=g));cat('Independent softmax/BFGS likelihood',-opt$value,'\n');print(fit);cat('700 teaching patients, finite/right intervals',sum(is.finite(R)),sum(!is.finite(R)),'\n');print(pr);cat('Weibull shape',shapehat,'manual likelihood difference',man$value+as.numeric(logLik(f)),'\n');print(data.frame(method=colnames(rs),mean=colMeans(rs),SD=apply(rs,2,sd)));print(biv);print(cr);cat('No semi-parametric IC-PH, original CMV/breast data, or informative-inspection joint model fitted. No NPMLE pointwise CI claimed.\n')})
writeLines(out,file.path(root,'code/chapter-18-results.txt'));cat(out,sep='\n')
