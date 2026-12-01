# CHD counts transcribed and visually checked against book Table 11.4, printed p309.
args<-commandArgs(FALSE);f<-sub('^--file=','',args[grepl('^--file=',args)]);root<-normalizePath(file.path(dirname(f),'..'))
d <- data.frame(person_years=c(5268.2,2542,1140.7,614.6,4451.1,2243.5,1153.6,925,1366.8,497,238.1,146.3,1251.9,640,374.5,338.2),smoke=rep(c(0,10,20,30),4),bp=rep(c(0,1),each=8),type=rep(rep(c(0,1),each=4),2),chd=c(20,16,13,3,41,24,27,17,8,9,3,7,29,21,7,12))
m1<-glm(chd~smoke+offset(log(person_years)),poisson(),data=d)
m2<-glm(chd~smoke+offset(log(person_years)),quasipoisson(),data=d)
m3<-MASS::glm.nb(chd~smoke+offset(log(person_years)),data=d)
m4<-glm(chd~smoke+bp+type+offset(log(person_years)),poisson(),data=d)
m5<-glm(chd~smoke+bp+type+offset(log(person_years)),quasipoisson(),data=d)
models<-list(poisson=m1,quasipoisson=m2,negative_binomial=m3,adjusted_poisson=m4,adjusted_quasipoisson=m5)
r<-do.call(rbind,lapply(names(models),function(k){m<-models[[k]];co<-summary(m)$coef;data.frame(model=k,term=rownames(co),estimate=co[,1],se=co[,2],ratio=exp(co[,1]),lo=exp(co[,1]-1.96*co[,2]),hi=exp(co[,1]+1.96*co[,2]))}))
stopifnot(max(abs(coef(m1)-coef(m2)))<1e-10)
# Explicit logistic IRLS on simulated independent observations; no BPD refit.
set.seed(11021);z<-data.frame(x=rnorm(400));z$y<-rbinom(nrow(z),1,plogis(-.4+.9*z$x));X<-model.matrix(~x,z);b<-c(0,0)
for(it in 1:50){eta<-as.vector(X%*%b);mu<-plogis(eta);w<-mu*(1-mu);zz<-eta+(z$y-mu)/w;bn<-solve(crossprod(X,w*X),crossprod(X,w*zz));if(max(abs(bn-b))<1e-10){b<-bn;break};b<-bn}
g<-glm(y~x,binomial(),data=z);stopifnot(max(abs(b-coef(g)))<1e-7)
# Independent ordinal teaching data; polr uses logit P(Y<=k)=zeta_k-X beta.
a<-c(-1.2,.4,1.7);u<-runif(400);eta<-.6*z$x;Y<-1L+(u>plogis(a[1]-eta))+(u>plogis(a[2]-eta))+(u>plogis(a[3]-eta))
od<-data.frame(y=ordered(Y),x=z$x);op<-MASS::polr(y~x,data=od,Hess=TRUE);pr<-predict(op,type='probs');stopifnot(max(abs(rowSums(pr)-1))<1e-12,all(pr>=0))
write.csv(d,file.path(root,'data/chd-table-11-4.csv'),row.names=FALSE)
write.csv(r,file.path(root,'data/chapter-11-chd-results.csv'),row.names=FALSE)
write.csv(z,file.path(root,'data/chapter-11-binary-teaching.csv'),row.names=FALSE)
write.csv(od,file.path(root,'data/chapter-11-ordinal-teaching.csv'),row.names=FALSE)
check<-data.frame(item=c('phi_unadjusted','phi_adjusted','NB2_alpha','logistic_intercept','logistic_slope','polr_slope','IRLS_iterations'),value=c(summary(m2)$dispersion,summary(m5)$dispersion,1/m3$theta,coef(g),coef(op),it))
write.csv(check,file.path(root,'data/chapter-11-checks.csv'),row.names=FALSE)
print(r);print(check)
# Joint observed information for beta and log(size), compared with glm.nb's covariance.
Xn<-model.matrix(~smoke,d)
nll<-function(par)-sum(dnbinom(d$chd,mu=d$person_years*exp(Xn%*%par[1:2]),size=exp(par[3]),log=TRUE))
pn<-c(coef(m3),log(m3$theta)); H<-optimHess(pn,nll); jointse<-sqrt(diag(solve(H)))[1:2]
nbcheck<-data.frame(term=names(coef(m3)),estimate=coef(m3),glm_nb_se=sqrt(diag(vcov(m3))),joint_observed_se=jointse)
write.csv(nbcheck,file.path(root,'data/chapter-11-nb-information.csv'),row.names=FALSE);print(nbcheck)
