# MASS公开Melanoma数据的教学再分析。固定3/5/7年；非原书155时点分析的逐数复现。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));source(file.path(root,'code/probability-tools.R'));library(survival);data(Melanoma,package='MASS')
out<-function(z,n)write.csv(z,file.path(root,'data',n),row.names=FALSE)
d<-transform(Melanoma,id=seq_len(nrow(Melanoma)),time=time/365.25,status=ifelse(status==1,1,ifelse(status==3,2,0)),lt=log(thickness));out(d,'ch11-melanoma.csv');print(table(d$status));tt<-c(3,5,7)
getG<-function(d,query,method){
 if(method=='KM'){fit<-survfit(Surv(time,status==0)~1,d);ix<-vapply(query,function(u)sum(fit$time<u),1L);return(c(1,fit$surv)[ix+1])}
 fit<-coxph(Surv(time,status==0)~sex+ulcer+lt,data=d,ties='breslow');b<-basehaz(fit,centered=FALSE);ix<-vapply(query,function(u)sum(b$time<u),1L);H<-c(0,b$hazard)[ix+1];eta<-drop(as.matrix(d[,c('sex','ulcer','lt')])%*%coef(fit));exp(-H*exp(eta))
}
make_stack<-function(d,times,method='Cox'){
 # 加权应答：0贡献也保留，不是删除未知状态后拟合。
 G<-getG(d,d$time,method);nr<-nrow(d);J<-length(times)
 dat<-data.frame(id=rep(seq_len(nr),each=J),time=factor(rep(times,nr)),sex=rep(d$sex,each=J),ulcer=rep(d$ulcer,each=J),lt=rep(d$lt,each=J),Y=as.vector(t(outer(as.integer(d$status==1)/G,rep(1,J))*outer(d$time,times,'<='))))
 attr(dat,'minGevent')<-min(G[d$status==1 & d$time<=max(times)]);dat
}
fitdata<-function(d,times,method,link,variance=TRUE){st<-make_stack(d,times,method);X<-cbind(1*outer(as.integer(st$time),seq_along(times),'=='),as.matrix(st[,c('sex','ulcer','lt')]));colnames(X)<-c(paste0('time',seq_along(times)),'sex','ulcer','lt');z<-mean_fit(X,st$Y,st$id,link,constrain=link=='log');z$minGevent<-attr(st,'minGevent');z}
rr<-list();k<-0
for(method in c('KM','Cox'))for(link in c('logit','cloglog','log')){
 z<-fitdata(d,tt,method,link);k<-k+1;rr[[k]]<-data.frame(method,link,parameter=names(z$coef),estimate=z$coef,fixedG_SE=z$fixed_response_SE,convergence=z$convergence,score=z$score,max_prediction=max(z$fitted),minGevent=z$minGevent)
}
results<-do.call(rbind,rr);print(subset(results,parameter=='ulcer'));out(results,'ch11-regression.csv')
# 相同删失模型和链接，仅改变固定预先规定的时点。
gridres<-do.call(rbind,lapply(list(5,c(3,5,7),seq(2,7,length.out=10)),function(times){z<-fitdata(d,times,'Cox','logit');data.frame(n_times=length(times),parameter=names(z$coef),estimate=z$coef,fixedG_SE=z$fixed_response_SE,convergence=z$convergence)}));out(gridres,'ch11-time-grids.csv')
# 完整流程bootstrap：每次按人重抽，重估Cox G，再拟合均值模型；固定研究时间窗。
set.seed(111019);B<-399;original<-fitdata(d,tt,'Cox','logit');boot<-matrix(NA,B,3,dimnames=list(NULL,c('sex','ulcer','lt')))
for(b in 1:B){ds<-d[sample.int(nrow(d),replace=TRUE),];ds$id<-1:nrow(ds);z<-tryCatch(suppressWarnings(fitdata(ds,tt,'Cox','logit')),error=function(e)NULL);if(!is.null(z)&&z$convergence==0&&z$score<1e-3)boot[b,]<-z$coef[c('sex','ulcer','lt')]}
ok<-complete.cases(boot);cat('Bootstrap successful:',sum(ok),'/',B,'\n');stopifnot(sum(ok)>=.95*B)
bi<-data.frame(parameter=colnames(boot),estimate=original$coef[colnames(boot)],fixedG_SE=original$fixed_response_SE[match(colnames(boot),names(original$coef))],bootstrap_SE=apply(boot[ok,,drop=FALSE],2,sd),percentile_lower=apply(boot[ok,,drop=FALSE],2,quantile,.025),percentile_upper=apply(boot[ok,,drop=FALSE],2,quantile,.975));bi$wald_lower<-bi$estimate-1.96*bi$bootstrap_SE;bi$wald_upper<-bi$estimate+1.96*bi$bootstrap_SE;print(bi);out(bi,'ch11-bootstrap-summary.csv');out(data.frame(replication=1:B,boot),'ch11-bootstrap-draws.csv')
# 精确教学机制的Monte Carlo：X二元各半，F(1.5|X)=.2/.4，G(1.5|X)=.9/.45。
# 所有目标事件在1发生，其余人在2发生竞争事件，C=.5或3；条件独立。
set.seed(111020);sim<-matrix(0,300,4);colnames(sim)<-c('F0_pooled','F1_pooled','F0_cond','F1_cond')
for(b in 1:300){n<-800;x<-rbinom(n,1,.5);N<-rbinom(n,1,.2+.2*x);seen<-rbinom(n,1,.9-.45*x);gm<-mean(seen);gx<-sapply(0:1,function(z)mean(seen[x==z]));sim[b,]<-c(sapply(0:1,function(z)mean(seen[x==z]*N[x==z]/gm)),sapply(0:1,function(z)mean(seen[x==z]*N[x==z]/gx[z+1])))}
sm<-data.frame(method=colnames(sim),mean=colMeans(sim),truth=c(.2,.4,.2,.4),SD=apply(sim,2,sd));sm$bias<-sm$mean-sm$truth;print(sm);out(sm,'ch11-censoring-simulation.csv')
# 六人例：逆删失加权应答与AJ一致，无删失特例回到完整状态。
toy<-data.frame(time=2:7,status=c(2,0,1,1,2,0));G<-getG(toy,toy$time,'KM');Y<-as.integer(toy$time<=5 & toy$status==1)/G;stopifnot(abs(mean(Y)-jack_targets(toy,5)$F)<1e-12);print(data.frame(toy,G,response5=Y))
out(make_stack(d,tt,'Cox'),'ch11-stacked.csv');cat('CHECKS PASSED: weighted response vs AJ; bootstrap pipeline completed; log constrained predictions <=1.\n');stopifnot(all(results$max_prediction<=1+1e-7),all(results$convergence==0));print(sessionInfo())
