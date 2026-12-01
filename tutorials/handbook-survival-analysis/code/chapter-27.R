# 家族先证者抽样：虚构、完全观察的连续年龄资料，不重拟合Cache County。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261027)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch27-',n,'.csv')),row.names=FALSE)
N<-5000;dep<-1.44;v<-rgamma(N,1/dep,1);u<-(1+rexp(N)/v)^(-1/dep);w<-(1+rexp(N)/v)^(-1/dep);pop<-data.frame(id=1:N,t0=-log(u)/.08,t1=-log(w)/.1);pop$case<-as.integer(pop$t0<=5);pop$q<-ifelse(pop$case==1,.8,.12);pop$selected<-rbinom(N,1,pop$q);d<-pop[pop$selected==1,];wcsv(d,'sample')
ll<-function(p,d){l0<-exp(p[1]);l1<-exp(p[2]);a<-exp(p[3]);lu<- -l0*d$t0;lv<- -l1*d$t1;aa<- -a*lu;bb<- -a*lv;mx<-pmax(aa,bb);logB<-mx+log(exp(aa-mx)+exp(bb-mx)-exp(-mx));log1p(a)-(1+a)*(lu+lv)-(2+1/a)*logB+log(l0)+lu+log(l1)+lv}
fit<-function(d,type){obj<-function(p){z<-ll(p,d);if(type=='ascertainment')z<-z+log(d$q)-log(.12+.68*(-expm1(-exp(p[1])*5)));-sum(if(type=='IPW')z/d$q else z)};optim(log(c(.08,.1,1.44)),obj,method='L-BFGS-B',lower=log(c(.005,.005,.05)),upper=log(c(.5,.5,8)),hessian=TRUE)}
f<-lapply(c('unadjusted','IPW','ascertainment'),function(m)fit(d,m));tab<-data.frame(method=c('unadjusted','IPW','ascertainment'),lambda0=sapply(f,function(z)exp(z$par[1])),lambda1=sapply(f,function(z)exp(z$par[2])),a=sapply(f,function(z)exp(z$par[3])));tab$risk_relative_5<- -expm1(-5*tab$lambda1);wcsv(tab,'estimates')
# 重抽独立家族，保留已选样本设计；拟合正确选择密度。
boots<-replicate(99,{z<-fit(d[sample.int(nrow(d),replace=TRUE),],'ascertainment');exp(z$par)});wcsv(data.frame(lambda0=boots[1,],lambda1=boots[2,],a=boots[3,]),'bootstrap')
C<-function(u,v,a)(u^(-a)+v^(-a)-1)^(-1/a)
refs<-do.call(rbind,lapply(c(.2,1.44,3),function(a)do.call(rbind,lapply(c(2,5,10),function(t){u<-exp(-.1*t);v<-exp(-.08*5);cc<-C(u,v,a);cu<-cc^(1+a)*u^(-a-1);hno<-.1*u*cu/cc;hby<-.1*u*(1-cu)/(u-cc);data.frame(a=a,t=t,cross=1+a,historyHR=hby/hno,cumulativeRR=(1-u-v+cc)/((1-u)*(1-v)))}))));wcsv(refs,'reference')
sink(file.path(root,'code','chapter-27-results.txt'));cat(R.version.string,'\n人口5000独立家庭，完全观察两名成员；选中',nrow(d),'家庭\n');cat('人口/样本先证者病例比例',mean(pop$case),mean(d$case),'\n');cat('人口/样本/已知概率IPW亲属5年发病率',mean(pop$t1<=5),mean(d$t1<=5),weighted.mean(d$t1<=5,1/d$q),'\n');print(tab,row.names=FALSE);cat('99次独立家族bootstrap校正模型参数95%百分位区间\n');print(apply(boots,1,quantile,c(.025,.975)));print(refs,row.names=FALSE);cat('没有删失/延迟进入/死亡竞争；此抽样示例不是病例对照家族通用软件。未重拟合Cache County。\n');sink()
stopifnot(all(sapply(f,`[[`,'convergence')==0))
