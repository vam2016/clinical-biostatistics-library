# 独立教学资料，非原书膀胱癌再拟合；base R collapsed Metropolis。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261023)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch23-',n,'.csv')),row.names=FALSE)
m<-60;Y<-rgamma(m,shape=2,rate=2);d<-data.frame(cluster=rep(1:m,each=2),z=rbinom(2*m,1,.5));tt<-rexp(2*m,.12*exp(-.5*d$z)*rep(Y,each=2));cc<-pmin(12,rexp(2*m,.025));d$t<-pmin(tt,cc);d$event<-as.integer(tt<=cc);wcsv(d,'teaching-pairs')
D<-rowsum(d$event,d$cluster)[,1];DZ<-rowsum(d$event*d$z,d$cluster)[,1];T0<-rowsum(d$t*(1-d$z),d$cluster)[,1];T1<-rowsum(d$t*d$z,d$cluster)[,1]
li<-function(p,mixed=TRUE){la<-exp(p[1]);b<-p[2];H<-la*(T0+exp(b)*T1);v<-D*p[1]+b*DZ;if(!mixed)return(v-H);ph<-exp(p[3]);aa<-1/ph;v+lgamma(aa+D)-lgamma(aa)-D*log(aa)-(aa+D)*log1p(H/aa)}
# lambda~Gamma(2,rate10), beta~N(0,1.5²), SD(Y)~halfNormal(1).
logp<-function(p,mixed){if(any(!is.finite(p))||abs(p[1])>20||abs(p[2])>15||mixed&&(p[3]< -14||p[3]>6))return(-Inf);sum(li(p,mixed))+2*p[1]-10*exp(p[1])-.5*(p[2]/1.5)^2+if(mixed).5*p[3]-.5*exp(p[3])else 0}
sample1<-function(start,mixed){p<-start;dim<-length(p);sc<-c(.15,.22,.45)[1:dim];n<-20000;burn<-4000;out<-matrix(NA,n-burn,dim);ac<-rep(0,dim);window<-rep(0,dim);lp<-logp(p,mixed)
 for(it in 1:n){for(j in 1:dim){q<-p;q[j]<-p[j]+rnorm(1,0,sc[j]);lq<-logp(q,mixed);if(log(runif(1))<lq-lp){p<-q;lp<-lq;ac[j]<-ac[j]+1;window[j]<-window[j]+1}}
 if(it<=burn&&it%%200==0){sc<-sc*exp(.4*(window/200-.35));window[]<-0};if(it>burn)out[it-burn,]<-p};list(draw=out,accept=ac/n)}
rhat<-function(arr){n<-length(arr[[1]]);W<-mean(sapply(arr,var));B<-n*var(sapply(arr,mean));sqrt(((n-1)/n*W+B/n)/W)}
ess<-function(v){ac<-acf(v,lag.max=min(1500,length(v)-1),plot=FALSE)$acf[-1];pair<-ac[seq(1,length(ac)-1,2)]+ac[seq(2,length(ac),2)];keep<-cumprod(pair>0);length(v)/(1+2*sum(pair*keep))}
models<-list();summ<-list()
for(mix in c(FALSE,TRUE)){name<-if(mix)'gamma'else'none';chains<-lapply(1:4,function(k)sample1(c(log(.08+.03*k),-.8+.3*k,if(mix)log(.15+.2*k)),mix));raw<-do.call(rbind,lapply(chains,`[[`,'draw'));post<-cbind(lambda=exp(raw[,1]),beta=raw[,2]);if(mix)post<-cbind(post,phi=exp(raw[,3]),tauSD=exp(raw[,3]/2));L<-t(apply(raw,1,li,mixed=mix));lm<-function(v){a<-max(v);a+log(mean(exp(v-a)))};cpo<-apply(L,2,function(x)-lm(-x));Dbar<-mean(-2*rowSums(L));# D at posterior mean on lambda,beta,phi scale
 pbar<-c(log(mean(post[,1])),mean(post[,2]),if(mix)log(mean(post[,3])));Dhat<- -2*sum(li(pbar,mix));pD<-Dbar-Dhat;dic<-Dbar+pD
 wcsv(as.data.frame(post),paste0(name,'-posterior'));wcsv(data.frame(cluster=1:m,logCPO=cpo),paste0(name,'-cpo'))
 # Four contiguous pieces reveal instability of ordinary harmonic CPO estimate.
 chunk<-sapply(split(seq_len(nrow(L)),rep(1:4,each=nrow(L)/4)),function(ix)sum(apply(L[ix,,drop=FALSE],2,function(x)-lm(-x))))
 # classical split Rhat: eight half chains; ESS summed from stationary independent chains.
 rh<-sapply(seq_len(ncol(raw)),function(j)rhat(unlist(lapply(chains,function(ch)list(ch$draw[1:8000,j],ch$draw[8001:16000,j])),recursive=FALSE)))
 es<-sapply(seq_len(ncol(raw)),function(j)sum(sapply(chains,function(ch)ess(ch$draw[,j]))))
 summ[[name]]<-data.frame(model=name,LPML=sum(cpo),Dbar=Dbar,D_at_mean=Dhat,pD=pD,DIC=dic,CPO_piece_min=min(chunk),CPO_piece_max=max(chunk),max_classical_split_Rhat=max(rh),min_ACF_ESS=min(es));models[[name]]<-list(post=post,chains=chains,summary=apply(post,2,function(x)c(mean=mean(x),quantile(x,c(.025,.975)))),rhat=rh,ess=es)
}
wcsv(do.call(rbind,summ),'model-comparison')
# MCMC trace (first 400 kept iterations of each chain), frozen offline values.
tr<-do.call(rbind,lapply(1:4,function(k)data.frame(chain=k,iteration=1:400,lambda=exp(models$gamma$chains[[k]]$draw[1:400,1]),beta=models$gamma$chains[[k]]$draw[1:400,2],phi=exp(models$gamma$chains[[k]]$draw[1:400,3]))));wcsv(tr,'trace')
js<-paste0('window.HSA23Trace=',paste0('[',paste(apply(tr,1,function(r)paste0('[',paste(r,collapse=','),']')),collapse=','),'];'));pp<-models$gamma$post[round(seq(1,nrow(models$gamma$post),length.out=1000)),c('lambda','phi')];pj<-paste0('window.HSA23Posterior=[',paste(apply(pp,1,function(r)paste0('[',paste(r,collapse=','),']')),collapse=','),'];');writeLines(paste(js,pj,sep='\n'),file.path(root,'assets','chapter23-data.js'))
# 校正后的附录B配方，与直接标准正态积分交叉核对。
Dtest<-2;gtest<-3;kap<-.7;nu2<-1/(1+gtest*kap^2);mu<-nu2*kap*(Dtest-gtest)
straight<-integrate(function(z)exp(Dtest*kap*z-gtest*exp(kap*z))*dnorm(z),-12,12,rel.tol=1e-11)$value
remainder<-function(z)exp(-gtest*(expm1(kap*z)-kap*z-.5*kap^2*z^2))
shifted<-sqrt(nu2)*exp(mu^2/(2*nu2)-gtest)*integrate(function(z)remainder(z)*dnorm(z,mu,sqrt(nu2)),-12,12,rel.tol=1e-11)$value;stopifnot(abs(straight-shifted)<1e-9)
wcsv(data.frame(D=Dtest,g=gtest,kappa=kap,direct=straight,completed_square=shifted),'quadrature')
sink(file.path(root,'code','chapter-23-results.txt'));cat(R.version.string,'\n教学60簇120人，事件',sum(d$event),'\n');for(nm in names(models)){cat('\n',nm,'\n');print(models[[nm]]$summary);cat('classical split Rhat',models[[nm]]$rhat,'\nACF ESS',models[[nm]]$ess,'\nacceptance\n');print(sapply(models[[nm]]$chains,`[[`,'accept'))};print(do.call(rbind,summ));cat('附录B积分核对',straight,shifted,'\n');cat('无WinBUGS/Stan调用；原书膀胱癌、半参数Gamma过程、空间/动态脆弱性未执行。CPO为普通harmonic估计，非逐簇真正留一重拟合。\n');sink()
