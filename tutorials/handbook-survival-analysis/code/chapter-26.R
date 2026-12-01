# 一维随机截距、线性时间趋势、指数条件基线的完整联合MLE；教学数据。
library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261026)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch26-',n,'.csv')),row.names=FALSE)
N<-180;mu0<-1;mut<-.12;sdB<-.7;sig<-.5;lam<-.06;alpha<-.8;b<-rnorm(N,0,sdB);E<-rexp(N);k<-alpha*mut;T<-log1p(E*k/(lam*exp(alpha*(mu0+b))))/k;C<-pmin(5,rexp(N,.02));obs<-pmin(T,C);event<-as.integer(T<=C)
long<-do.call(rbind,lapply(1:N,function(i){tt<-(0:4)[0:4<obs[i]];data.frame(id=i,t=tt,y=mu0+mut*tt+b[i]+rnorm(length(tt),0,sig))}));surv<-data.frame(id=1:N,time=obs,event=event);wcsv(long,'longitudinal');wcsv(surv,'survival')
ni<-tabulate(long$id,N);agg<-function(v)as.numeric(rowsum(v,long$id));st<-agg(long$t);st2<-agg(long$t^2);sy<-agg(long$y);sy2<-agg(long$y^2);syt<-agg(long$y*long$t)
# Golub-Welsch对标准正态权重求积，权重总和1。
quad<-function(Q){J<-matrix(0,Q,Q);J[cbind(1:(Q-1),2:Q)]<-sqrt(1:(Q-1));J<-J+t(J);e<-eigen(J,symmetric=TRUE);list(z=e$values,w=e$vectors[1,]^2)}
q45<-quad(45);q90<-quad(90)
comp<-function(p){m0<-p[1];mt<-p[2];s2<-exp(2*p[3]);v<-exp(2*p[4]);rs<-sy-ni*m0-mt*st;rss<-sy2+ni*m0*m0+mt*mt*st2-2*m0*sy-2*mt*syt+2*m0*mt*st;llY<- -.5*(ni*log(2*pi*s2)+log1p(ni*v/s2)+rss/s2-v*rs^2/(s2*(s2+ni*v)));list(llY=llY,bmean=v*rs/(s2+ni*v),bvar=v*s2/(s2+ni*v))}
lljoint<-function(p,Q=q45){if(any(!is.finite(p))||abs(p[1])>10||abs(p[2])>5||any(abs(p[3:5])>8)||abs(p[6])>6)return(rep(-1e10,N));cc<-comp(p);bb<-outer(cc$bmean,rep(1,length(Q$z)))+outer(sqrt(cc$bvar),Q$z);k<-p[6]*p[2];timepart<-if(abs(k)<1e-7)obs*(1+k*obs/2)else expm1(k*obs)/k;cum<-exp(p[5]+p[6]*(p[1]+bb))*timepart;haz<-p[5]+p[6]*(p[1]+p[2]*obs+bb);logTerms<-haz*event-cum;mx<-apply(logTerms,1,max);cc$llY+mx+log(as.numeric(exp(logTerms-mx)%*%Q$w))}
nll<-function(p)-sum(lljoint(p));starts<-list(c(1,.1,log(.6),log(.6),log(.06),.6),c(.8,.15,log(.4),log(.8),log(.1),1));fits<-lapply(starts,function(p)optim(p,nll,method='BFGS',control=list(maxit=500,reltol=1e-10),hessian=TRUE));best<-fits[[which.min(sapply(fits,`[[`,'value'))]];p<-best$par;stopifnot(max(sapply(fits,`[[`,'value'))-min(sapply(fits,`[[`,'value'))<1e-5)
quadDiff<-abs(sum(lljoint(p,q90))-sum(lljoint(p,q45)));stopifnot(quadDiff<1e-5)
V<-solve(best$hessian);est<-c(mu0=p[1],mut=p[2],sigma=exp(p[3]),sdB=exp(p[4]),lambda=exp(p[5]),alpha=p[6]);se<-sqrt(diag(V))*c(1,1,exp(p[3]),exp(p[4]),exp(p[5]),1);wcsv(data.frame(parameter=names(est),estimate=unname(est),se=se),'estimates')
# LVCF工作Cox；每条区间只使用已观察值。
lvcf<-do.call(rbind,lapply(1:N,function(i){q<-long[long$id==i,];data.frame(id=i,start=q$t,stop=c(q$t[-1],obs[i]),y=q$y,event=c(rep(0,nrow(q)-1),event[i]))}));naive<-coxph(Surv(start,stop,event)~y,lvcf)
# 单独纵向ML后插入潜在截距；展示两阶段，非联合MLE。
lfit<-optim(p[1:4],function(x)-sum(comp(x)$llY),method='BFGS',control=list(reltol=1e-10));cc<-comp(lfit$par);surv$latent_pred<-lfit$par[1]+cc$bmean;twostage<-coxph(Surv(time,event)~latent_pred,surv)
# 个人动态预测的独立积分：已知教学参数，不是全参数不确定性。
H<-function(t,b,al=.8){k<-al*.12; .06*exp(al*(1+b))*if(abs(k)<1e-10)t else expm1(k*t)/k}
predict1<-function(w,rbar,sigma=.5,s=2,n=3){var<-(1/.7^2+n/sigma^2)^(-1);mean<-var*n*rbar/sigma^2;den<-integrate(function(b)exp(-H(s,b))*dnorm(b,mean,sqrt(var)),-8,8,rel.tol=1e-11)$value;num<-integrate(function(b)exp(-H(s+w,b))*dnorm(b,mean,sqrt(var)),-8,8,rel.tol=1e-11)$value;num/den}
refs<-do.call(rbind,lapply(c(-1,0,1),function(r)do.call(rbind,lapply(c(.25,.5,1),function(si)data.frame(rbar=r,sigma=si,w=3,pred=predict1(3,r,si))))));wcsv(refs,'dynamic-reference')
# 真潜在轨迹vs带误差观测的单人教学显示。
one<-data.frame(t=0:4,truth=1.2+.12*(0:4),noise=c(.6,-.5,.4,-.7,.3));wcsv(one,'one-patient')
sink(file.path(root,'code','chapter-26-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n教学180人，纵向测量',nrow(long),'事件',sum(event),'\n完整联合MLE，全部6参数共同估计\n');print(data.frame(parameter=names(est),estimate=unname(est),se=se));cat('多初值loglik',-sapply(fits,`[[`,'value'),'\n45/90节点对数似然差',quadDiff,'\n信息矩阵最小特征值',min(eigen(best$hessian,symmetric=TRUE)$values),'\n');cat('纵向关联alpha：LVCF/两阶段/联合\n');print(data.frame(method=c('LVCF Cox','two-stage Cox','joint ML'),alpha=c(coef(naive),coef(twostage),est[6]),se=c(sqrt(vcov(naive)[1,1]),sqrt(vcov(twostage)[1,1]),se[6])));cat('前两项SE未包含完整轨迹估计/机制误差，不能当完整联合推断\n');print(refs,row.names=FALSE);cat('未运行JM/JMbayes/lcmm，未重拟合原书AIDS病例；无随机斜率或复杂访视过程拟合，无bootstrap外部验证。\n');sink()
