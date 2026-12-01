# 教学模拟，不是原书指定随机样本或 AHEAD 原始患者资料。
library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261021)
write<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch21-',n,'.csv')),row.names=FALSE)
n<-1000;R<-ifelse(rbinom(n,1,.5)==1,runif(n),Inf);T<-rexp(n);d<-data.frame(id=1:n,time=pmin(T,2),event=as.integer(T<=2),response=R);d$ever<-as.integer(R<=d$time);write(d,'response-cohort')
naive<-coxph(Surv(time,event)~ever,d);td<-list();for(i in 1:n){x<-d[i,];cut<-min(x$time,x$response);td[[length(td)+1]]<-data.frame(id=i,start=0,stop=cut,event=if(cut==x$time)x$event else 0,responded=0);if(x$response<x$time)td[[length(td)+1]]<-data.frame(id=i,start=x$response,stop=x$time,event=x$event,responded=1)};td<-do.call(rbind,td);write(td,'response-time-dependent');tfit<-coxph(Surv(start,stop,event)~responded,td)
LM<-function(s){q<-d[d$time>s,];q$responded<-as.integer(q$response<=s);fit<-coxph(Surv(time-s,event)~responded,q);data.frame(s=s,n=nrow(q),responders=sum(q$responded),events=sum(q$event),beta=coef(fit)[1],se=sqrt(vcov(fit)[1,1]))}
lms<-do.call(rbind,lapply(seq(.1,1.5,.1),LM));write(lms,'landmarks')
# 共享基线演示使用先划分患者的训练和测试资料。真实过程为三状态Markov。
n2<-1500;paths<-list();full<-list()
for(i in 1:n2){u<-rexp(1,.17);sw<-runif(1)<.12/.17;death<-if(sw)u+rexp(1,.18)else u;C<-min(8,rexp(1,.025));full[[i]]<-data.frame(id=i,switch=if(sw)u else Inf,death=death,censor=C,time=min(death,C),event=as.integer(death<=C))}
co<-do.call(rbind,full);trainid<-sample(1:n2,1000);co$set<-ifelse(co$id%in%trainid,'train','test');write(co,'dynamic-cohort')
grid<-c(.5,1,2,3,4);w<-3
stack<-do.call(rbind,lapply(grid,function(s){q<-co[co$time>s,];data.frame(id=q$id,s=s,u=(s-2)/2,start=s,stop=pmin(q$time,s+w),event=as.integer(q$event==1&q$time<=s+w),HD=as.integer(q$switch<=s),set=q$set)}));stack$HDu<-stack$HD*stack$u;write(stack,'landmark-stack')
tr<-stack[stack$set=='train',];te<-stack[stack$set=='test',]
# 绝对时间作为风险时间；strata(s)各地标独立基线，HD效应沿s线性变化。
fit<-coxph(Surv(start,stop,event)~HD+HDu+strata(s),data=tr,cluster=id,x=TRUE,model=TRUE)
bh<-basehaz(fit,centered=FALSE)
H<-function(s,t){b<-bh[as.character(bh$strata)==paste0('s=',s),];v<-b$hazard[b$time<=t];if(length(v))tail(v,1)else 0}
te$pred<-mapply(function(s,hd,u)exp(-(H(s,s+w)-H(s,s))*exp(coef(fit)[1]*hd+coef(fit)[2]*hd*u)),te$s,te$HD,te$u)
occ<-function(t){c(exp(-.17*t),.12*(exp(-.18*t)-exp(-.17*t))/(.17-.18))};te$truth<-ifelse(te$HD==1,exp(-.18*w),sum(occ(w)))
# 已知教学删失机制G(u|C>s)=exp(-.025u)，不从测试结局调参。
lookup<-co[match(te$id,co$id),];tau<-lookup$time-te$s;dead<-lookup$event==1&tau<=w;alive<-tau>w
te$brier_term<-as.numeric(dead)*te$pred^2/exp(-.025*pmin(tau,w))+as.numeric(alive)*(1-te$pred)^2/exp(-.025*w)
metric<-do.call(rbind,lapply(grid,function(s){q<-te[te$s==s,];data.frame(s=s,n=nrow(q),events=sum(q$event),brier=mean(q$brier_term),mean_pred=mean(q$pred),mean_truth=mean(q$truth),rmse_truth=sqrt(mean((q$pred-q$truth)^2)))}));write(te,'heldout-predictions');write(metric,'heldout-metrics')
# 独立数值核对PH近似：两个等长阶段，基线.1，早期HR2晚期HR1/2。
exact<-.5*.1*2+.5*.1*.5; beta_exact<-log(exact/.1);beta_arithmetic<-(log(2)+log(.5))/2
# 每个图数值和固定地标共有基线累计风险差的例子。
checks<-data.frame(item=c('response_LM0.5','dynamic_PD_3','dynamic_HD_3','AHEAD_current_beta75','AHEAD_current_beta90','baseline_difference_survival','horizon_exact_beta','weighted_beta_approx'),value=c(lms$beta[lms$s==.5],sum(occ(3)),exp(-.18*3),1.024,1.024-1.460+.538,exp(-(.02*8^2-.02*5^2)),beta_exact,beta_arithmetic));write(checks,'analytic-checks')
# 离线图直接嵌入本次模拟的实际估计，不用浏览器随机数重抽。
js<-paste0('window.HSA21Landmarks=',paste0('[',paste(apply(lms,1,function(r)paste0('{s:',r['s'],',n:',r['n'],',responders:',r['responders'],',beta:',r['beta'],',se:',r['se'],'}')),collapse=','),'];'))
writeLines(js,file.path(root,'assets','chapter21-data.js'))
sink(file.path(root,'code','chapter-21-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n教学数据\n');print(data.frame(model=c('naive ever','time-dependent','landmark .5'),beta=c(coef(naive),coef(tfit),lms$beta[lms$s==.5]),se=c(sqrt(vcov(naive)[1,1]),sqrt(vcov(tfit)[1,1]),lms$se[lms$s==.5])),row.names=FALSE);print(lms,row.names=FALSE);cat('\n训练1000人/测试500人，按患者划分后展开\n');print(coef(summary(fit)));print(metric,row.names=FALSE);print(checks,row.names=FALSE);cat('未运行dynpred，未执行数据驱动选择、bootstrap或AHEAD重拟合。\n');sink()
