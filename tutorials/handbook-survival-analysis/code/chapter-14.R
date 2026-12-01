# Exact conjugate censored exponential model comparison + genuine two-model RJ.
# All individual times are constructed for teaching; not original clinical data.
args<-commandArgs(FALSE);script<-sub('^--file=','',args[grepl('^--file=',args)][1]);root<-normalizePath(file.path(dirname(script),'..'))
options(digits=9,width=125);set.seed(20261021)
d<-data.frame(id=1:12,x=rep(0:1,each=6),time=c(1,2,3,4,3,5,2,3,4,5,6,6),event=c(1,1,1,1,0,0,1,0,1,0,0,0))
write.csv(d,file.path(root,'data/ch14-exponential-teaching.csv'),row.names=FALSE)
a<-1;b<-5;prior1<-.5
stats<-function(d,m){if(m==0)list(c(d=sum(d$event),Y=sum(d$time))) else lapply(0:1,function(x)c(d=sum(d$event[d$x==x]),Y=sum(d$time[d$x==x])))}
lmarg<-function(d,m,a=1,b=5){sum(vapply(stats(d,m),function(z)a*log(b)-lgamma(a)+lgamma(a+z['d'])-(a+z['d'])*log(b+z['Y']),numeric(1)))}
post1<-function(a=1,b=5,p=.5){plogis(lmarg(d,1,a,b)-lmarg(d,0,a,b)+qlogis(p))}
posteriorS<-function(t,x,m,a=1,b=5){z<-stats(d,m)[[if(m==0)1 else x+1]];((b+z['Y'])/(b+z['Y']+t))^(a+z['d'])}
criterion<-function(m){
 zs<-stats(d,m);Dbar<-Dmean<-0
 for(z in zs){A<-a+z['d'];B<-b+z['Y'];Dbar<-Dbar-2*z['d']*(digamma(A)-log(B))+2*z['Y']*A/B;Dmean<-Dmean-2*z['d']*log(A/B)+2*z['Y']*A/B}
 lcpo<-sapply(1:nrow(d),function(i)lmarg(d,m,a,b)-lmarg(d[-i,],m,a,b))
 data.frame(model=m,log_marginal=lmarg(d,m),Dbar=Dbar,D_at_posterior_mean=Dmean,pD=Dbar-Dmean,DIC=2*Dbar-Dmean,LPML=sum(lcpo))
}
crit<-rbind(criterion(0),criterion(1));write.csv(crit,file.path(root,'data/ch14-exact-criteria.csv'),row.names=FALSE)
# Verify each CPO against the direct leave-one-out posterior predictive integral.
cp<-do.call(rbind,lapply(0:1,function(m)do.call(rbind,lapply(1:nrow(d),function(i){
 z<-stats(d[-i,],m)[[if(m==0)1 else d$x[i]+1]];A<-a+z['d'];B<-b+z['Y'];u<-d$time[i];de<-d$event[i]
 direct<-if(de)A*B^A/(B+u)^(A+1) else (B/(B+u))^A
 ratio<-exp(lmarg(d,m)-lmarg(d[-i,],m));stopifnot(abs(direct-ratio)<1e-12)
 data.frame(model=m,id=i,event=de,CPO=direct,log_CPO=log(direct))
}))))
write.csv(cp,file.path(root,'data/ch14-cpo.csv'),row.names=FALSE)
# Integrate the normalized prior times event likelihood independently.
for(m in 0:1){for(z in stats(d,m)){
 val<-integrate(function(l)l^z['d']*exp(-z['Y']*l)*dgamma(l,a,b),0,Inf,rel.tol=1e-10)$value
 analytic<-exp(a*log(b)-lgamma(a)+lgamma(a+z['d'])-(a+z['d'])*log(b+z['Y']))
 stopifnot(abs(val/analytic-1)<1e-7)
}}
# Sensitivity + BMA; fixed prior model odds. b is a rate in the same time unit.
sens<-do.call(rbind,lapply(c(.5,1,5,20,50,100),function(bb){pp<-post1(a,bb,prior1);data.frame(prior_rate=bb,BF10=exp(lmarg(d,1,a,bb)-lmarg(d,0,a,bb)),post_M1=pp,S5_x1=(1-pp)*posteriorS(5,1,0,a,bb)+pp*posteriorS(5,1,1,a,bb))}))
write.csv(sens,file.path(root,'data/ch14-prior-sensitivity.csv'),row.names=FALSE)
pp<-post1();curves<-do.call(rbind,lapply(0:1,function(x){tt<-seq(0,20,by=.1);s0<-posteriorS(tt,x,0);s1<-posteriorS(tt,x,1);data.frame(x=x,time=tt,M0=s0,M1=s1,BMA=(1-pp)*s0+pp*s1)}));write.csv(curves,file.path(root,'data/ch14-bma-survival.csv'),row.names=FALSE)
# RJ target includes every likelihood/prior normalizing factor needed by dimension.
logjoint<-function(m,lambda){z<-stats(d,m);sum(vapply(seq_along(z),function(j)z[[j]]['d']*log(lambda[j])-z[[j]]['Y']*lambda[j]+dgamma(lambda[j],a,b,log=TRUE),numeric(1)))+log(if(m)prior1 else 1-prior1)}
# Birth: (lambda,u)->(lambda0=lambda*exp(u),lambda1=lambda*exp(-u)).
# Auxiliary u~N(0,.6^2), dimension 1+1=2+0, Jacobian magnitude 2*lambda.
# Death is the exact inverse. Both model-proposal probabilities are one.
rj<-function(seed,N=80000,warm=10000){
 set.seed(seed);m<-0L;lambda<-.15;path<-integer(N);acc<-c(0,0);proposed<-c(0,0)
 for(it in 1:N){
  # Refresh within-model parameters exactly from their conditional posterior.
  zs<-stats(d,m);lambda<-vapply(zs,function(z)rgamma(1,a+z['d'],b+z['Y']),numeric(1))
  old<-m
  if(m==0){u<-rnorm(1,0,.6);lp<-c(lambda*exp(u),lambda*exp(-u));logr<-logjoint(1,lp)-logjoint(0,lambda)-dnorm(u,0,.6,log=TRUE)+log(2*lambda);candidate<-1L}
  else{ll<-sqrt(prod(lambda));u<-.5*log(lambda[1]/lambda[2]);lp<-ll;logr<-logjoint(0,ll)-logjoint(1,lambda)+dnorm(u,0,.6,log=TRUE)-log(2*ll);candidate<-0L}
  proposed[old+1]<-proposed[old+1]+1
  if(log(runif(1))<min(0,logr)){m<-candidate;lambda<-lp;acc[old+1]<-acc[old+1]+1};path[it]<-m
 }
 v<-path[(warm+1):N];ac<-acf(v,plot=FALSE,lag.max=2000)$acf[-1];pairs<-head(ac,2*floor(length(ac)/2));sums<-pairs[seq(1,length(pairs),2)]+pairs[seq(2,length(pairs),2)];positive<-if(any(sums<=0))sums[seq_len(which(sums<=0)[1]-1)] else sums;ess<-length(v)/(1+2*sum(positive));ess<-min(length(v),ess)
 list(path=v,post=mean(v),ESS=ess,MCSE=sqrt(var(v)/ess),birth_accept=acc[1]/proposed[1],death_accept=acc[2]/proposed[2])
}
chains<-lapply(c(513,914,1315,1716),rj);diag<-do.call(rbind,lapply(seq_along(chains),function(k){r<-chains[[k]];data.frame(chain=k,post_M1=r$post,ESS=r$ESS,MCSE=r$MCSE,birth_accept=r$birth_accept,death_accept=r$death_accept)}))
mat<-do.call(cbind,lapply(chains,function(r)r$path));halves<-cbind(mat[1:35000,],mat[35001:70000,]);W<-mean(apply(halves,2,var));BB<-nrow(halves)*var(colMeans(halves));rhat<-sqrt(((nrow(halves)-1)/nrow(halves)*W+BB/nrow(halves))/W)
write.csv(diag,file.path(root,'data/ch14-rj-diagnostics.csv'),row.names=FALSE)
write.csv(data.frame(iteration=seq(100,70000,by=100),sapply(chains,function(r)cumsum(r$path)[seq(100,70000,by=100)]/seq(100,70000,by=100))),file.path(root,'data/ch14-rj-running-probability.csv'),row.names=FALSE)
stopifnot(all(abs(diag$post_M1-pp)<5*diag$MCSE+.002),abs(mean(diag$post_M1)-pp)<.01)
# Conditional SSVS example, independent normal-mixture prior, no Cox refit.
inclusion<-function(beta,tau=.1,slab=1,p=.2)plogis(qlogis(p)+dnorm(beta,0,slab,log=TRUE)-dnorm(beta,0,tau,log=TRUE))
ss<-data.frame(beta=c(0,.2,.4,.6),prob=inclusion(c(0,.2,.4,.6)));write.csv(ss,file.path(root,'data/ch14-ssvs-conditional.csv'),row.names=FALSE)
out<-capture.output({
 cat('R',as.character(getRversion()),'; base R only; constructed 12-person right-censored data.\n');print(do.call(rbind,stats(d,1)))
 cat('Gamma shape=1, rate=5, prior model probability M1=.5.\n');print(crit)
 cat('BF10=',exp(diff(crit$log_marginal)),' P(M1|D)=',pp,'\n');print(sens)
 cat('Exact LOO CPO agrees with marginal-ratio identity <1e-12; normalized-prior quadrature verified.\n')
 cat('4 genuine RJ chains; 80000 iterations each, discard 10000. Exact conjugate within-model refresh.\n');print(diag);cat('Classical split Rhat for model indicator=',rhat,'\n')
 cat('Conditional SSVS probabilities, not a complete SSVS fit:\n');print(ss)
 cat('No Stan, JAGS, Cox gamma-process original method, or original clinical case refit. No censored L-measure computed.\n')
})
writeLines(out,file.path(root,'code/chapter-14-results.txt'));cat(out,sep='\n')
