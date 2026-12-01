library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261030)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch30-',n,'.csv')),row.names=FALSE)
n<-300;x<-rnorm(n);W<-rgamma(n,shape=1/.8,rate=1/.8);T0<-rexp(n,.12*W*exp(.25*x));T1<-rexp(n,.12*W*exp(.25*x-.45));C0<-pmin(6,rexp(n,.06));C1<-pmin(6,rexp(n,.10));d<-data.frame(pair=1:n,x=x,t0=pmin(T0,C0),e0=as.integer(T0<=C0),t1=pmin(T1,C1),e1=as.integer(T1<=C1));wcsv(d,'pairs');long<-rbind(data.frame(pair=1:n,z=0,x=x,t=d$t0,e=d$e0),data.frame(pair=1:n,z=1,x=x,t=d$t1,e=d$e1))
f1<-coxph(Surv(t,e)~z+x,long);f2<-coxph(Surv(t,e)~z+x+cluster(pair),long);f3<-coxph(Surv(t,e)~z+strata(pair),long);f4<-coxph(Surv(t,e)~z+x+frailty(pair,distribution='gamma'),long)
model<-function(f,nm){b<-coef(f)['z'];se<-sqrt(vcov(f)['z','z']);data.frame(model=nm,beta=unname(b),SE=se,HR=exp(b),lower=exp(b-1.96*se),upper=exp(b+1.96*se))};models<-do.call(rbind,list(model(f1,'working Cox'),model(f2,'marginal robust'),model(f3,'pair stratified'),model(f4,'gamma shared frailty')));wcsv(models,'models')
# 每组KM及对个体经验权重的精确一阶导数；两组相同pair顺序。
km<-function(t,e,tau,IF=FALSE){N<-length(t);es<-sort(unique(t[e==1&t<=tau]));S<-1;infl<-numeric(N);last<-0;area<-0
 for(tt in es){area<-area+(tt-last)*S;Y<-sum(t>=tt);dn<-sum(t==tt&e==1);if(IF){if(Y==dn)stop('No tail support');infl<-infl-N*((t==tt&e==1)-dn/Y*(t>=tt))/(Y-dn)};S<-S*(1-dn/Y);last<-tt}
 area<-area+(tau-last)*S;list(S=S,area=area,IF=if(IF)S*infl else NULL)}
grid<-do.call(rbind,lapply(seq(1,5,by=.1),function(tau){a<-km(d$t0,d$e0,tau,TRUE);b<-km(d$t1,d$e1,tau,TRUE);v0<-sum(a$IF^2)/n^2;v1<-sum(b$IF^2)/n^2;cv<-sum(a$IF*b$IF)/n^2;data.frame(tau=tau,S0=a$S,S1=b$S,difference=b$S-a$S,se=sqrt(v0+v1-2*cv),independentSE=sqrt(v0+v1),covariance=cv,RMST0=a$area,RMST1=b$area)}));wcsv(grid,'km-reference')
# 成对bootstrap：相同下标同时抽两位成员，重算KM和RMST。
boot<-t(replicate(499,{ii<-sample.int(n,replace=TRUE);a<-km(d$t0[ii],d$e0[ii],3);b<-km(d$t1[ii],d$e1[ii],3);c(S0=a$S,S1=b$S,delta=b$S-a$S,rmst=b$area-a$area)}));wcsv(as.data.frame(boot),'pair-bootstrap')
# 无删失时影响函数退化为存活指标减其平均；权重差分核验。
cc0<-km(T0,rep(1,n),3,TRUE);stopifnot(max(abs(cc0$IF-((T0>3)-mean(T0>3))))<1e-10)
kmw<-function(t,e,tau,w){S<-1;for(tt in sort(unique(t[e==1&t<=tau])))S<-S*(1-sum(w[t==tt&e==1])/sum(w[t>=tt]));S};base<-km(d$t0,d$e0,3,TRUE);eps<-1e-5;der<-sapply(c(1,20,75,151),function(j){w<-rep(1,n);w[j]<-w[j]+eps;(kmw(d$t0,d$e0,3,w)-base$S)/eps});err<-max(abs(der-base$IF[c(1,20,75,151)]/n));stopifnot(err<1e-7)
first0<-d$t0<d$t1;use<-ifelse(first0,d$e0,d$e1)==1;a1<-sum(use&!first0);a0<-sum(use&first0);stratExact<-log(a1/a0);stopifnot(abs(stratExact-coef(f3)[1])<1e-8)
# 模拟中已知潜在C，用共同min(C0,C1)展示截尾代价，非从实际事件时间臆造C。
cmin<-pmin(C0,C1);cc<-data.frame(pair=1:n,t0=pmin(T0,cmin),e0=as.integer(T0<=cmin),t1=pmin(T1,cmin),e1=as.integer(T1<=cmin));pooledT<-c(cc$t0,cc$t1);pooledE<-c(cc$e0,cc$e1);evs<-sort(pooledT[pooledE==1]);ss<-cumprod(sapply(evs,function(t)sum(pooledT>=t)/(sum(pooledT>=t)+1)));scores<-sapply(seq_along(pooledT),function(i){j<-sum(evs<=pooledT[i]);s<-if(j==0)1 else ss[j];if(pooledE[i])1-2*s else 1-s});Delta<-scores[1:n]-scores[n+1:n];Zppw<-sum(Delta)/sqrt(sum(Delta^2));ne<-sum(abs(Delta)>1e-12)
# 浏览器数据固定导出。
arr<-function(x)paste0('[',paste(apply(x,1,function(r)paste0('[',paste(format(r,digits=15,trim=TRUE),collapse=','),']')),collapse=','),']')
kmcurve<-function(t,e){ts<-sort(unique(t[e==1]));ss<-sapply(ts,function(tt)km(t,e,tt)$S);rbind(c(0,1),cbind(ts,ss),c(6,tail(ss,1)))}
writeLines(paste0('window.HSA30DATA={grid:',arr(as.matrix(grid)),',S0:',arr(kmcurve(d$t0,d$e0)),',S1:',arr(kmcurve(d$t1,d$e1)),'};'),file.path(root,'assets','chapter30-data.js'))
sink(file.path(root,'code','chapter-30-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n300对虚构数据，条件beta−.45；不等独立删失，行政6年\n');cat('事件',sum(d$e0),sum(d$e1),'可比较第一事件对数',sum(use),'先失败试验/对照',a1,a0,'\n');print(models,row.names=FALSE);cat('分层beta精确计数等式',stratExact,'\n');print(grid[abs(grid$tau-3)<1e-8,],row.names=FALSE);cat('499对bootstrap：差值SE',sd(boot[,3]),'两组KM协方差',cov(boot[,1],boot[,2]),'\n');print(apply(boot,2,quantile,c(.025,.975)));cat('个体权重有限差分导数最大差',err,'\n共同潜在C下事件',sum(cc$e0),sum(cc$e1),'PPW有效对',ne,'Z',Zppw,'双侧P',2*pnorm(-abs(Zppw)),'\n');cat('已验证无删失影响函数退化为二元指标。未重拟合原书HCT、Akritas/GSR/Dabrowska/Murray解析方差或伪值GEE；不提供当前移植治疗选择建议。\n');sink()
