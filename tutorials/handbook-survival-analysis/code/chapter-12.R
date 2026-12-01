# 900名独立教学患者的连贯移植过程；不是原书916例CIBMTR个体资料。
# 首事件=TRM/复发；复发后还可死亡。因此总体死亡与首次事件数据不同。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));library(survival)
out<-function(z,n)write.csv(z,file.path(root,'data',n),row.names=FALSE)
set.seed(121019);n<-900;resistant<-rbinom(n,1,.2);A<-rbinom(n,1,plogis(-2.7+1.4*resistant));rt1<-.012*4^A*1.5^resistant;rt2<-.004*1.1^A*1.5^resistant
E<-rexp(n);Ttrm<-ifelse(E<=12*rt1,E/rt1,12+(E-12*rt1)/rt2);Trel<-rexp(n,.018*.9^A*2^resistant);first<-pmin(Ttrm,Trel);J<-ifelse(Ttrm<Trel,1L,2L);death<-ifelse(J==1,first,Trel+rexp(n,.04*1.5^resistant));C<-pmin(rexp(n,.003),96)
d<-data.frame(id=1:n,A,resistant,time=pmin(death,C),dead=as.integer(death<=C),first=pmin(first,C),status=ifelse(first<=C,J,0L));out(d,'ch12-transplant-teaching.csv');cat('Teaching group counts and resistance:\n');print(with(d,table(A,resistant)));print(table(d$status));cat('Overall deaths:',sum(d$dead),'\n')
# 总体生存：时间效应必须按风险时间更新，不能用每人最终观察时间划组。
long<-survSplit(Surv(time,dead)~.,d,cut=12,episode='period',start='start',end='stop');long$early<-long$A*as.integer(long$period==1);long$late<-long$A*as.integer(long$period==2)
piece<-coxph(Surv(start,stop,dead)~early+late+resistant,data=long,ties='breslow');print(summary(piece)$coefficients);out(data.frame(parameter=names(coef(piece)),HR=exp(coef(piece)),lower=exp(confint(piece)[,1]),upper=exp(confint(piece)[,2])),'ch12-piecewise-cox.csv')
# 比较不同切点仅作数据驱动选择示例，不把最终CI当成包含搜索误差的CI。
cutres<-do.call(rbind,lapply(c(6,9,12,18,24),function(cut){l<-survSplit(Surv(time,dead)~.,d,cut=cut,episode='period',start='start',end='stop');l$early<-l$A*(l$period==1);l$late<-l$A*(l$period==2);f<-coxph(Surv(start,stop,dead)~early+late+resistant,l,ties='breslow');data.frame(cut,loglik=f$loglik[2])}));print(cutres);out(cutres,'ch12-cutpoint-teaching.csv')
# 按组分层Cox的直接标准化生存，和按组分别展开Fine-Gray后的分层模型。
models<-function(d){
 os<-coxph(Surv(time,dead)~strata(A,resistant),d,ties='breslow')
 ex<-do.call(rbind,lapply(0:1,function(a){s<-d[d$A==a,];s$state<-factor(s$status,levels=0:2,labels=c('censor','TRM','relapse'));g<-finegray(Surv(first,state)~resistant+id,data=s,etype='TRM');g$A<-a;g}))
 fg<-coxph(Surv(fgstart,fgstop,fgstatus)~resistant+strata(A),ex,weights=fgwt,cluster=id,robust=TRUE,ties='breslow')
 list(os=os,fg=fg)
}
std_curve<-function(fit,d,times,type='S'){
 bh<-basehaz(fit,centered=FALSE);b<-coef(fit)[1];rr<-list();k<-0
 if(type=='S' && length(coef(fit))==0){q<-mean(d$resistant);for(a in 0:1)for(t in times){ps<-sapply(0:1,function(cc){bb<-bh[bh$strata==paste0('A=',a,', resistant=',cc),];H<-if(any(bb$time<=t))tail(bb$hazard[bb$time<=t],1)else 0;exp(-H)});k<-k+1;rr[[k]]<-data.frame(A=a,time=t,estimate=(1-q)*ps[1]+q*ps[2])};return(do.call(rbind,rr))}
 for(a in 0:1){base<-bh[bh$strata==paste0('A=',a),];if(nrow(base)==0)stop('Missing baseline stratum')
  for(t in times){H<-if(any(base$time<=t))tail(base$hazard[base$time<=t],1)else 0;prob<-exp(-H*exp(b*d$resistant));if(type=='F')prob<-1-prob;k<-k+1;rr[[k]]<-data.frame(A=a,time=t,estimate=mean(prob))}
 };do.call(rbind,rr)
}
m<-models(d);grid<-seq(0,96,1);os<-std_curve(m$os,d,grid);fg<-std_curve(m$fg,d,grid,'F');out(os,'ch12-standardized-survival.csv');out(fg,'ch12-standardized-trm.csv')
# 分层模型只放开A基线；其余协变量的结构仍需诊断。
workingOS<-coxph(Surv(time,dead)~resistant+strata(A),d,ties='breslow');print(cox.zph(workingOS)$table);out(std_curve(workingOS,d,grid),'ch12-working-ph-survival.csv')
cat('Final standardized S uses fully stratified A x resistance Cox baselines; no common resistance HR assumed.\n')
# 逐人bootstrap全部拟合步骤，固定共同目标样本分布随抽样改变，估计总体标准化目标。
set.seed(121020);B<-199;boot<-matrix(NA,B,4);colnames(boot)<-c('S0_24','S1_24','F0_24','F1_24')
for(b in 1:B){ds<-d[sample.int(n,replace=TRUE),];ds$id<-1:n;z<-tryCatch(suppressWarnings({mm<-models(ds);c(std_curve(mm$os,ds,24)$estimate,std_curve(mm$fg,ds,24,'F')$estimate)}),error=function(e)rep(NA,4));boot[b,]<-z}
ok<-complete.cases(boot);cat('Bootstrap success:',sum(ok),'/',B,'\n');stopifnot(sum(ok)>=.95*B)
point<-c(std_curve(m$os,d,24)$estimate,std_curve(m$fg,d,24,'F')$estimate);summ<-data.frame(quantity=colnames(boot),estimate=point,lower=apply(boot[ok,,drop=FALSE],2,quantile,.025),upper=apply(boot[ok,,drop=FALSE],2,quantile,.975));print(summ)
diffs<-cbind(S0_minus_S1=boot[,1]-boot[,2],F1_minus_F0=boot[,4]-boot[,3]);difres<-data.frame(quantity=colnames(diffs),estimate=c(point[1]-point[2],point[4]-point[3]),lower=apply(diffs[ok,,drop=FALSE],2,quantile,.025),upper=apply(diffs[ok,,drop=FALSE],2,quantile,.975));print(difres);out(summ,'ch12-bootstrap-points.csv');out(difres,'ch12-bootstrap-differences.csv');out(data.frame(replication=1:B,boot),'ch12-bootstrap-draws.csv')
# 已知过程的状态概率递推：活且未复发p0，活且已复发p1，TRM F1；剩余为复发后死亡。
truth<-function(t,a,c){p0<-1;p1<-F1<-0;for(k in 1:2){dt<-if(k==1)min(t,12)else max(0,t-12);if(dt==0)next;lT<-(if(k==1).012*4^a else .004*1.1^a)*1.5^c;lR<-.018*.9^a*2^c;lD<-.04*1.5^c;q<-lT+lR;old<-p0;F1<-F1+old*lT/q*(-expm1(-q*dt));p1<-p1*exp(-lD*dt)+old*lR*(exp(-lD*dt)-exp(-q*dt))/(q-lD);p0<-old*exp(-q*dt)};c(S=p0+p1,F1=F1,F2=1-p0-F1,relapsed_alive=p1)}
tr<-do.call(rbind,lapply(0:1,function(a)do.call(rbind,lapply(grid,function(t){q<-mean(d$resistant);v<-(1-q)*truth(t,a,0)+q*truth(t,a,1);data.frame(A=a,time=t,S=v[1],F1=v[2],F2=v[3],relapsed_alive=v[4])}))));out(tr,'ch12-process-truth.csv');stopifnot(all(tr$S>=0),all(tr$F1>=0),all(tr$F2>=0),max(abs((tr$S-tr$relapsed_alive)+tr$F1+tr$F2-1))<1e-12)
cat('CHECKS PASSED: coherent multistate probability mass; standardized predictions bounded; bootstrap refits G and outcomes.\n');print(sessionInfo())
