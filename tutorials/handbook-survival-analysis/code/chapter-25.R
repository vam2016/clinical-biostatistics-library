# 教学聚类竞争风险；非原书骨髓移植资料。
library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261025)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch25-',n,'.csv')),row.names=FALSE)
K<-120;m<-4;Y<-rgamma(K,2,rate=2);d<-data.frame(id=1:(K*m),center=rep(1:K,each=m),z=rbinom(K*m,1,.5));r1<-.08*exp(.4*d$z);r2<-.05*exp(-.3*d$z);T<-rexp(nrow(d),(r1+r2)*rep(Y,each=m));cause<-ifelse(runif(nrow(d))<r1/(r1+r2),1,2);C<-pmin(10,rexp(nrow(d),.025));d$time<-pmin(T,C);d$status<-ifelse(T<=C,cause,0);d$event<-factor(d$status,levels=0:2,labels=c('censor','cause1','cause2'));wcsv(d,'clustered-data')
fgfit<-function(q,keep=FALSE){fg<-finegray(Surv(time,event)~z+center+id,data=q,etype='cause1',id=id);fit<-coxph(Surv(fgstart,fgstop,fgstatus)~z,data=fg,weights=fgwt,cluster=center);bh<-basehaz(fit,centered=FALSE);H5<-tail(c(0,bh$hazard[bh$time<=5]),1);v<-c(beta=coef(fit)[1],F1_z0=1-exp(-H5),F1_z1=1-exp(-H5*exp(coef(fit)[1])));if(keep)return(list(value=v,se=sqrt(vcov(fit)[1,1]),rows=nrow(fg)));v}
f<-fgfit(d,TRUE);cs<-coxph(Surv(time,status==1)~z,d,cluster=center)
B<-199;boot<-matrix(NA,B,3);for(b in 1:B){sel<-sample(1:K,K,replace=TRUE);q<-do.call(rbind,lapply(seq_along(sel),function(j){v<-d[d$center==sel[j],];v$center<-j;v$id<-seq_len(nrow(v))+(j-1)*m;v}));boot[b,]<-fgfit(q)};colnames(boot)<-names(f$value);wcsv(data.frame(replicate=1:B,boot),'cluster-bootstrap')
# 共同Gamma的解析CIF及联合CIF；发生原因给定Y仍按固定比例选取。
L<-function(x,ph)if(ph==0)exp(-x)else(1+ph*x)^(-1/ph)
calc<-function(t,ph,lambda2=.05){q<-.08+lambda2;p<-.08/q;F<-p*(1-L(q*t,ph));F11<-p*p*(1-2*L(q*t,ph)+L(2*q*t,ph));if(ph==0){H<-.08*t;H11<-.08^2*t*t}else{a<-ph*q;H<-.08/a*log1p(a*t);H11<-.08^2*(1+ph)/(a*a)*log((1+a*t)^2/(1+2*a*t))};c(F1=F,F11=F11,psi=F11/F^2,integratedCS=H11/H^2,localCS=1+ph,rho=(F11-F^2)/(F*(1-F)))}
ref<-do.call(rbind,lapply(c(0,.5,1,2),function(ph)do.call(rbind,lapply(c(1,5,10),function(t)data.frame(phi=ph,t=t,t(calc(t,ph)))))));wcsv(ref,'analytic-reference')
# 单独4000对、同一模型、无Z，独立删失率.03；固定5年联合CIF用已知G进行IPCW。
n<-4000;ph<-.5;y<-rgamma(n,1/ph,rate=1/ph);T1<-rexp(n,.13*y);T2<-rexp(n,.13*y);c1<-ifelse(runif(n)<.08/.13,1,2);c2<-ifelse(runif(n)<.08/.13,1,2);C1<-pmin(12,rexp(n,.03));C2<-pmin(12,rexp(n,.03));pair<-data.frame(pair=1:n,x1=pmin(T1,C1),x2=pmin(T2,C2),cause1=ifelse(T1<=C1,c1,0),cause2=ifelse(T2<=C2,c2,0));wcsv(pair,'pairs')
v<-with(pair,as.numeric(x1<=5&cause1==1&x2<=5&cause2==1)*exp(.03*(x1+x2)));ipw<-mean(v);bivboot<-replicate(199,mean(sample(v,n,replace=TRUE)));wcsv(data.frame(replicate=1:199,F11=bivboot),'joint-ipcw-bootstrap')
# 独立成员反例：双重累计风险的和不能直接取负指数作为总体联合生存。
s<-5;t<-5;trueS<-exp(-.13*s-.13*t);badS<-exp(-.13^2*s*t);stopifnot(abs(trueS-badS)>.1)
sink(file.path(root,'code','chapter-25-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n120簇480人教学数据，状态计数\n');print(table(d$status));cat('Fine-Gray展开行数',f$rows,'\n');print(f$value);cat('工作中心夹心SE',f$se,'\n');cat('原因1 Cox beta与SE',coef(cs),sqrt(vcov(cs)[1,1]),'\n');cat('199次整簇bootstrap，全程重估删失权重和FG\n');print(apply(boot,2,quantile,c(.025,.975)));cat('单独4000对的5年F11 IPCW估计',ipw,'理论',calc(5,.5)['F11'],'区间',quantile(bivboot,c(.025,.975)),'\n');print(ref);cat('独立反例：真实联合S',trueS,'错误exp(-sum double hazard)',badS,'\n');cat('未运行crrSC/mets，未拟合随机次分布风险或原书383人病例；已知G的二元IPCW是教学补充。\n');sink()
