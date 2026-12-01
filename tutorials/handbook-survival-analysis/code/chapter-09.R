# AIDSSI公开原始数据的教学再分析，非原书 K=10 / 非正规先验 / Gibbs 的逐数复现。
# 来源 https://github.com/hputter/mstate/blob/master/data/aidssi.RData
# aidssi 定义 https://hputter.github.io/mstate/reference/aidssi.html
# CS/M/FS：共同4段，正规先验，4条随机游走Metropolis链。仅base R。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))))
out<-function(z,n)write.csv(z,file.path(root,'data',n),row.names=FALSE)
d0<-read.csv(file.path(root,'data/ch09-aidssi.csv'));d<-subset(d0,!is.na(ccr5));x<-as.integer(d$ccr5=='WM');t<-d$time;y<-d$status;n<-nrow(d)
cat('Complete genotype:',n,'; groups\n');print(table(d$ccr5));print(table(y))
cuts<-c(0,3,6,10,15);K<-length(cuts)-1;ends<-cuts[-1];starts<-cuts[-length(cuts)]
E<-sapply(1:K,function(k)pmax(0,pmin(t,ends[k])-starts[k]));idx<-findInterval(t,cuts,left.open=TRUE);idx<-pmax(1,pmin(K,idx));stopifnot(max(t)<15)
logadd<-function(a,b){m<-pmax(a,b);m+log(exp(a-m)+exp(b-m))}
# 各行贡献事件联合密度 f_j 或删失生存 S；不把最终死因作为条件除去 p_j。
loglik<-function(p,model){
 if(any(!is.finite(p)) || any(abs(p)>30))return(rep(-1e100,n))
 l1<-exp(p[1:K]);b1<-p[K+1];l2<-exp(p[(K+2):(2*K+1)]);b2<-p[2*K+2]
 r1<-exp(x*b1);r2<-exp(x*b2);H1<-drop(E%*%l1)*r1;H2<-drop(E%*%l2)*r2
 h1<-p[idx]+x*b1;h2<-p[K+1+idx]+x*b2
 if(model=='CS')return((y==1)*h1+(y==2)*h2-H1-H2)
 if(model=='M'){
  eta<-p[2*K+3]+p[2*K+4]*x;lp<-plogis(eta,log.p=TRUE);lq<-plogis(eta,lower.tail=FALSE,log.p=TRUE)
  return(ifelse(y==1,lp+h1-H1,ifelse(y==2,lq+h2-H2,logadd(lp-H1,lq-H2))))
 }
 Hinf<-(sum(diff(cuts)*l1)+exp(p[2*K+3]))*r1
 # S=exp(-H1)-exp(-Hinf)*(1-exp(-H2))；log1p避免接近相消。
 logS<- -H1+log1p(-exp(-Hinf+H1)*(-expm1(-H2)))
 ifelse(y==1,h1-H1,ifelse(y==2,h2-H2-Hinf,logS))
}
logprior<-function(p,model){
 rates<-c(1:K,(K+2):(2*K+1));v<-sum(.5*p[rates]-5*exp(p[rates])) # Gamma(.5,rate5)，含log变换Jacobian
 v<-v+sum(dnorm(p[c(K+1,2*K+2)],0,1.5,log=TRUE))
 if(model=='M')v<-v+sum(dnorm(p[(2*K+3):(2*K+4)],0,1.5,log=TRUE))
 if(model=='FS')v<-v+p[2*K+3]-exp(p[2*K+3]) # Gamma(1,1)，含Jacobian
 v
}
# 经典split Rhat + 初始正序列自相关 ESS；不是秩归一化诊断。
diagone<-function(ch){N<-length(ch[[1]]);z<-do.call(cbind,lapply(ch,function(v)cbind(v[1:(N/2)],v[(N/2+1):N])));m<-nrow(z);W<-mean(apply(z,2,var));B<-m*var(colMeans(z));rh<-sqrt(((m-1)/m*W+B/m)/W)
 ess<-sum(sapply(ch,function(v){ac<-as.numeric(acf(v,plot=FALSE,lag.max=min(3000,length(v)-1))$acf)[-1];nn<-2*floor(length(ac)/2);pairs<-colSums(matrix(ac[1:nn],2));pos<-if(any(pairs<=0))which(pairs<=0)[1]-1 else length(pairs);length(v)/max(1,1+2*sum(pairs[seq_len(pos)]))}));c(Rhat=rh,ESS=ess)}
# 固定分段下精确概率，不使用 e^{-单个原因累计风险} 冒充 CIF。
predict1<-function(p,model,time,z){l1<-exp(p[1:K]);b1<-p[K+1];l2<-exp(p[(K+2):(2*K+1)]);b2<-p[2*K+2];r1<-exp(z*b1);r2<-exp(z*b2)
 ee<-pmax(0,pmin(time,ends)-starts);H1<-sum(ee*l1)*r1;H2<-sum(ee*l2)*r2
 if(time>15){H2<-H2+(time-15)*l2[K]*r2;H1<-H1+if(model=='FS')exp(p[2*K+3])*(-expm1(-(time-15)))*r1 else (time-15)*l1[K]*r1}
 if(model=='M'){pr<-plogis(p[2*K+3]+p[2*K+4]*z);F<-c(pr*(-expm1(-H1)),(1-pr)*(-expm1(-H2)));return(c(S=1-sum(F),F1=F[1],F2=F[2]))}
 if(model=='FS'){Hinf<-(sum(diff(cuts)*l1)+exp(p[2*K+3]))*r1;F<-c(-expm1(-H1),exp(-Hinf)*(-expm1(-H2)));return(c(S=1-sum(F),F1=F[1],F2=F[2]))}
 ss<-1;F<-c(0,0);for(k in 1:K){u<-l1[k]*r1;v<-l2[k]*r2;dur<-ee[k];mass<-ss*(-expm1(-(u+v)*dur));F<-F+mass*c(u,v)/(u+v);ss<-ss*exp(-(u+v)*dur)}
 if(time>15){u<-l1[K]*r1;v<-l2[K]*r2;mass<-ss*(-expm1(-(u+v)*(time-15)));F<-F+mass*c(u,v)/(u+v);ss<-ss*exp(-(u+v)*(time-15))}
 c(S=ss,F1=F[1],F2=F[2])
}
validate_likelihood <- function(){
 for(model in c('CS','M','FS')){
  pp<-c(rep(log(.08),K),-.5,rep(log(.12),K),.3);if(model=='M')pp<-c(pp,.2,-.3);if(model=='FS')pp<-c(pp,log(.4))
  LL<-loglik(pp,model);err<-numeric(n)
  for(i in seq_len(n)){
   v<-predict1(pp,model,t[i],x[i]);eps<-1e-5
   val<-if(y[i]==0)v[1] else (predict1(pp,model,t[i]+eps,x[i])[1+y[i]]-predict1(pp,model,t[i]-eps,x[i])[1+y[i]])/(2*eps)
   err[i]<-abs(log(val)-LL[i])
  }
  cat('Likelihood vs derivative of CIF / S:',model,'maximum log error',max(err),'\n');stopifnot(max(err)<1e-7)
 }
}
validate_likelihood()

set.seed(91019);summaries<-metrics<-predictions<-differences<-traces<-list()
for(model in c('CS','M','FS')){
 p0<-c(rep(log(.06),K),-1,rep(log(.06),K),-.3);if(model=='M')p0<-c(p0,0,-.5);if(model=='FS')p0<-c(p0,log(.2))
 target<-function(p)sum(loglik(p,model))+logprior(p,model)
 opt<-optim(p0,function(p)-target(p),method='BFGS',hessian=TRUE,control=list(maxit=1500,reltol=1e-10));stopifnot(opt$convergence==0)
 ev<-eigen(opt$hessian,symmetric=TRUE);V<-ev$vectors%*%diag(1/pmax(ev$values,1e-5))%*%t(ev$vectors);R<-chol(V)
 nch<-4;burn<-6000;keep<-18000;P<-length(p0);chains<-vector('list',nch);acc<-numeric(nch)
 for(ch in 1:nch){p<-opt$par+drop(rnorm(P)%*%R)*.5;lp<-target(p);scale<-2.38/sqrt(P);batch<-0;accepted<-0;draws<-matrix(0,keep,P)
  for(it in 1:(burn+keep)){q<-p+scale*drop(rnorm(P)%*%R);lq<-target(q);ok<-is.finite(lq)&&log(runif(1))<lq-lp;if(ok){p<-q;lp<-lq;batch<-batch+1;if(it>burn)accepted<-accepted+1}
   if(it<=burn&&it%%100==0){scale<-scale*exp(max(-.2,min(.2,batch/100-.234)));batch<-0}
   if(it>burn)draws[it-burn,]<-p
  };chains[[ch]]<-draws;acc[ch]<-accepted/keep
 }
 draws<-do.call(rbind,chains);nm<-c(paste0('lambda1_',1:K),'beta1',paste0('lambda2_',1:K),'beta2',if(model=='M')c('phi0','phi1')else if(model=='FS')'lambda1_tail');colnames(draws)<-nm
 nat<-draws;rates<-c(1:K,(K+2):(2*K+1),if(model=='FS')2*K+3);nat[,rates]<-exp(nat[,rates])
 dg<-t(sapply(1:P,function(j)diagone(lapply(chains,function(z)z[,j]))));sm<-data.frame(model,parameter=nm,mean=colMeans(nat),SD=apply(nat,2,sd),lower=apply(nat,2,quantile,.025),upper=apply(nat,2,quantile,.975),Rhat=dg[,1],ESS=dg[,2]);summaries[[model]]<-sm
 cat('\nMODEL',model,'acceptance:',round(acc,3),'\n');print(sm)
 # 1800抽样用于似然积分近似与后验预测；诊断用未抽稀全链。
 ix<-round(seq(1,nrow(draws),length.out=1800));dd<-draws[ix,,drop=FALSE];LL<-sapply(1:nrow(dd),function(i)loglik(dd[i,],model));dev<- -2*colSums(LL)
 avg<-colMeans(nat);avg[rates]<-log(avg[rates]);devmean<- -2*sum(loglik(avg,model));pD<-mean(dev)-devmean
 logcpo<-apply(-LL,1,function(v){m<-max(v);-m-log(mean(exp(v-m)))})
 # 6个抽样块的LPML波动用于暴露普通harmonic CPO的蒙特卡洛不稳定，不是正式SE。
 blockLP<-sapply(1:6,function(b){L<-LL[,((b-1)*300+1):(b*300),drop=FALSE];sum(apply(-L,1,function(v){m<-max(v);-m-log(mean(exp(v-m)))}))})
 metrics[[model]]<-data.frame(model,K,DIC=devmean+2*pD,pD,LPML=sum(logcpo),LPML_block_min=min(blockLP),LPML_block_max=max(blockLP),minESS=min(sm$ESS),maxRhat=max(sm$Rhat))
 rr<-list();kk<-0
 for(z in 0:1)for(tm in seq(0,15,.25)){
  pp<-t(apply(dd,1,predict1,model=model,time=tm,z=z));stopifnot(max(abs(rowSums(pp)-1))<1e-10,min(pp)> -1e-10,max(pp)<1+1e-10)
  kk<-kk+1;rr[[kk]]<-data.frame(model,x=z,time=tm,S=mean(pp[,1]),F1=mean(pp[,2]),F1_lower=quantile(pp[,2],.025),F1_upper=quantile(pp[,2],.975),F2=mean(pp[,3]),F2_lower=quantile(pp[,3],.025),F2_upper=quantile(pp[,3],.975))
 };predictions[[model]]<-do.call(rbind,rr)
 dr<-sapply(1:nrow(dd),function(i)predict1(dd[i,],model,8,1)[2]-predict1(dd[i,],model,8,0)[2]);differences[[model]]<-data.frame(model,t=8,mean=mean(dr),lower=quantile(dr,.025),upper=quantile(dr,.975),Pr_below0=mean(dr<0))
 tr<-do.call(rbind,lapply(1:4,function(ch)data.frame(model,chain=ch,iteration=seq(1,keep,by=30),beta1=chains[[ch]][seq(1,keep,by=30),K+1])));traces[[model]]<-tr
}
out(do.call(rbind,summaries),'ch09-posterior-summary.csv');out(do.call(rbind,metrics),'ch09-model-metrics.csv');out(do.call(rbind,predictions),'ch09-posterior-curves.csv');out(do.call(rbind,differences),'ch09-risk-difference.csv');out(do.call(rbind,traces),'ch09-traces.csv')
print(do.call(rbind,metrics));print(do.call(rbind,differences));cat('CHECKS PASSED: observed likelihoods finite; all predicted probabilities valid and sum to one.\n');print(sessionInfo())
