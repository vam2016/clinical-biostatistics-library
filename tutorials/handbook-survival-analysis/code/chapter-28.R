library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261028)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch28-',n,'.csv')),row.names=FALSE)
D<-function(hr,p=.5,power=.9,alpha=.05)(qnorm(1-alpha/2)+qnorm(power))^2/(p*(1-p)*log(hr)^2)
DF<-function(hr,p=.5,power=.9,alpha=.05)(qnorm(1-alpha/2)+qnorm(power))^2/(p*(1-p))*((p+(1-p)*hr)/(1-hr))^2
psi<-function(lI,lC=0,loss=0,A=1.5,F=2.5){l<-lI+lC+loss;if(A==0)return(lI/l*(-expm1(-l*F)));lI/l*(1-exp(-l*F)*(-expm1(-l*A))/(l*A))}
cases<-do.call(rbind,lapply(list(c(.35,.29,0,.83),c(.26,.19,.14,.73)),function(v){ps<-mean(c(psi(v[1],v[3]),psi(v[2],v[3])));data.frame(l0=v[1],l1=v[2],competing=v[3],hr_rounded=v[4],D_rounded=D(v[4]),Freedman=DF(v[4]),D_consistent=D(v[2]/v[1]),psi0=psi(v[1],v[3]),psi1=psi(v[2],v[3]),psi=ps,N_roundedHR=D(v[4])/ps,N_consistent=D(v[2]/v[1])/ps)}));wcsv(cases,'book-recalculation')
ref<-do.call(rbind,lapply(c(0,1.5,3),function(A)do.call(rbind,lapply(c(0,.14,.3),function(c)data.frame(A=A,competing=c,psi0=psi(.26,c,.02,A,2.5),psi1=psi(.19,c,.02,A,2.5),N=D(.19/.26)/mean(c(psi(.26,c,.02,A,2.5),psi(.19,c,.02,A,2.5))))))));wcsv(ref,'reference')
# 一般独立入组积分与指数解析式交叉检查。
check<-abs(psi(.26,.14,.02)-integrate(function(u).26/.42*(-expm1(-.42*(4-u)))/1.5,0,1.5,rel.tol=1e-11)$value);stopifnot(check<1e-10)
ps<-mean(c(psi(.26,.14,.02),psi(.19,.14,.02)));n<-2*ceiling(D(.19/.26)/ps/2)
sim<-function(hr){z<-rep(0:1,each=n/2);entry<-runif(n,0,1.5);ti<-rexp(n,.26*hr^z);tc<-rexp(n,.14);cl<-rexp(n,.02);t<-pmin(ti,tc,cl,4-entry);ev<-as.integer(ti==t);lr<-survdiff(Surv(t,ev)~z);c(reject=lr$chisq>qchisq(.95,1),events=sum(ev))}
mc<-lapply(c(1,.19/.26),function(h){r<-replicate(1000,sim(h));p<-mean(r[1,]);data.frame(hr=h,N=n,replications=1000,rejection=p,MCSE=sqrt(p*(1-p)/1000),mean_events=mean(r[2,]))});mc<-do.call(rbind,mc);wcsv(mc,'simulation')
# 非劣效：坏事件HR，H0>=M；单侧alpha .025，假定真HR=1。
NI<-D(1/1.3) # 与单侧.025的相同分位数代数一致。
# 三臂全局logrank的局部非中心卡方规划。
b<-log(c(1,.8,.65));p<-rep(1/3,3);v<-sum(p*(b-sum(p*b))^2);crit<-qchisq(.95,2);nc<-uniroot(function(x)1-pchisq(crit,2,ncp=x)-.9,c(0,100))$root
sink(file.path(root,'code','chapter-28-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n');print(cases,row.names=FALSE);cat('均匀入组解析/直接积分误差',check,'\n教学固定N、独立失访率.02、CS logrank模拟\n');print(mc,row.names=FALSE);cat('非劣效M1.3 HRtrue1 事件数',NI,'\n三臂全局局部近似：非中心参数',nc,'Var(logHR)',v,'所需事件',nc/v,'\n');cat('本章模拟不拟合Fine-Gray/多臂/整群/时变协变量，不是4D个体资料重分析。\n');sink()
