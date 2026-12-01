# 竞争风险教学模拟；仅需 survival。实际执行，独立删失。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))))
out<-function(x,n)write.csv(x,file.path(root,'data',n),row.names=FALSE)
library(survival)
# 六人手算：time2竞争，time3删失，time4目标，time5目标，time6竞争，time7删失。
toy<-data.frame(id=1:6,time=2:7,status=c(2,0,1,1,2,0));out(toy,'ch08-aj-toy.csv')
aj<-function(d){times<-sort(unique(d$time[d$status>0]));S<-1;F<-c(0,0);net<-1;rows<-list()
 for(k in seq_along(times)){t<-times[k];Y<-sum(d$time>=t);dn<-sapply(1:2,function(j)sum(d$time==t & d$status==j));old<-S;F<-F+old*dn/Y;S<-S*(1-sum(dn)/Y);net<-net*(1-dn[1]/Y);rows[[k]]<-data.frame(t,Y,d1=dn[1],d2=dn[2],S,F1=F[1],F2=F[2],wrong_1KM=1-net)}
 do.call(rbind,rows)}
hand<-aj(toy);print(hand);stopifnot(max(abs(hand$S+hand$F1+hand$F2-1))<1e-12);out(hand,'ch08-aj-steps.csv')
# 单独的独立指数生成器仅用于产生已知可观测律，不假定真实病人的潜在时间独立。
set.seed(81019);n<-3000;x<-rbinom(n,1,.5);l1<-.1*.8^x;l2<-.4*.2^x
T<-rexp(n,l1+l2);J<-ifelse(runif(n)<l1/(l1+l2),1L,2L);C<-pmin(rexp(n,.025),10)
d<-data.frame(id=1:n,x,time=pmin(T,C),status=ifelse(T<=C,J,0L));d$state<-factor(d$status,levels=0:2,labels=c('censor','target','competing'))
out(d[,1:4],'ch08-competing-teaching.csv')
f1<-coxph(Surv(time,status==1)~x,d,ties='breslow');f2<-coxph(Surv(time,status==2)~x,d,ties='breslow')
fg<-finegray(Surv(time,state)~x+id,data=d,etype='target')
fFG<-coxph(Surv(fgstart,fgstop,fgstatus)~x,data=fg,weights=fgwt,cluster=id,robust=TRUE,ties='breslow')
models<-list(CS_target=f1,CS_competing=f2,FG_target=fFG)
res<-do.call(rbind,lapply(names(models),function(nm){z<-models[[nm]];data.frame(model=nm,ratio=exp(coef(z)[1]),lower=exp(confint(z)[1]),upper=exp(confint(z)[2]))}));print(res);out(res,'ch08-regression.csv')
# 根据两个拟合原因别风险，用分段常数累计风险的指数转移产生合法概率。
b1<-basehaz(f1,centered=FALSE);b2<-basehaz(f2,centered=FALSE)
events<-sort(unique(c(b1$time,b2$time)));H<-function(b)stepfun(b$time,c(0,b$hazard))(events)
dh1<-diff(c(0,H(b1)));dh2<-diff(c(0,H(b2)))
pred<-do.call(rbind,lapply(0:1,function(z){S<-1;F1<-F2<-0;rr<-vector('list',length(events));for(k in seq_along(events)){u<-dh1[k]*exp(coef(f1)*z);v<-dh2[k]*exp(coef(f2)*z);w<-u+v;if(w>0){mass<-S*(-expm1(-w));F1<-F1+mass*u/w;F2<-F2+mass*v/w;S<-S*exp(-w)};rr[[k]]<-data.frame(x=z,t=events[k],S,F1,F2)};do.call(rbind,rr)}))
stopifnot(max(abs(pred$S+pred$F1+pred$F2-1))<1e-12)
out(pred,'ch08-cox-prediction.csv');print(pred[unlist(lapply(0:1,function(z)max(which(pred$x==z & pred$t<=5)))),])
# Aalen事件时点最小二乘：dB_j=(X'YX)^-1 X'dN_j；相同设计下可加封闭性。
X<-cbind(1,d$x);B1<-B2<-Ball<-c(0,0);maxerr<-0
for(t in sort(unique(d$time[d$status>0]))){at<-d$time>=t;xtx<-crossprod(X[at,,drop=FALSE]);if(rcond(xtx)<1e-12)next
 d1<-as.integer(d$time==t & d$status==1);d2<-as.integer(d$time==t & d$status==2)
 B1<-B1+solve(xtx,crossprod(X,d1));B2<-B2+solve(xtx,crossprod(X,d2));Ball<-Ball+solve(xtx,crossprod(X,d1+d2));maxerr<-max(maxerr,abs(B1+B2-Ball))}
cat('Aalen addition maximum error:',maxerr,'\n');stopifnot(maxerr<1e-10)
cat('CHECKS PASSED: AJ mass, Cox exponential-transition mass, Aalen addition.\n');print(sessionInfo())
