# 教学共享Gamma脆弱性：300个独立簇，每簇2人，指数条件基线。
library(survival)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261022)
write<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch22-',n,'.csv')),row.names=FALSE)
m<-300;phi<-.8;lambda<-.12;beta<-.7;Y<-rgamma(m,shape=1/phi,rate=1/phi)
d<-data.frame(id=1:(2*m),cluster=rep(1:m,each=2),z=rbinom(2*m,1,.5));T<-rexp(2*m,lambda*exp(beta*d$z)*rep(Y,each=2));C<-pmin(8,rexp(2*m,.04));d$time<-pmin(T,C);d$event<-as.integer(T<=C);write(d,'paired-data');write(data.frame(cluster=1:m,true_Y=Y),'simulation-truth')
# 基于簇汇总的精确积分似然；无观测真Y输入。
prepare<-function(q){split(q,q$cluster)}
nll<-function(p,qs){lam<-exp(p[1]);b<-p[2];ph<-exp(p[3]);aa<-1/ph;total<-0
 for(q in qs){D<-sum(q$event);H<-sum(lam*exp(b*q$z)*q$time);total<-total+D*log(lam)+b*sum(q$event*q$z)+lgamma(aa+D)-lgamma(aa)-D*log(aa)-(aa+D)*log1p(H/aa)}
 -total}
qs<-prepare(d);starts<-list(c(log(.1),.5,log(.3)),c(log(.2),1,log(1.5)),c(log(.08),0,log(.8)))
fitfun<-function(qs,p=starts[[1]])optim(p,nll,qs=qs,method='BFGS',control=list(reltol=1e-10,maxit=300),hessian=TRUE)
fits<-lapply(starts,function(p)fitfun(qs,p));best<-fits[[which.min(sapply(fits,`[[`,'value'))]];stopifnot(max(sapply(fits,`[[`,'value'))-min(sapply(fits,`[[`,'value'))<1e-6)
p<-best$par;est<-c(lambda=exp(p[1]),beta=p[2],phi=exp(p[3]));cov<-solve(best$hessian);se<-sqrt(diag(cov))*c(est[1],1,est[3]);write(data.frame(parameter=names(est),estimate=unname(est),se=unname(se)),'estimates')
# 数值积分核对一个有事件的簇的边际似然。
k<-which(sapply(qs,function(q)sum(q$event))>0)[1];q<-qs[[k]];D<-sum(q$event);H<-sum(est[1]*exp(est[2]*q$z)*q$time);aa<-1/est[3];logconst<-D*log(est[1])+est[2]*sum(q$event*q$z)
integ<-integrate(function(y)exp(logconst)*y^D*exp(-H*y)*dgamma(y,aa,rate=aa),0,Inf,rel.tol=1e-10)$value
closed<-exp(-nll(p,list(q)));stopifnot(abs(integ-closed)<1e-9)
eps<-1e-5;score<-sapply(1:3,function(j){h<-rep(0,3);h[j]<-eps;(nll(p+h,qs)-nll(p-h,qs))/(2*eps)});stopifnot(max(abs(score))<.01)
post<-do.call(rbind,lapply(qs,function(q){D<-sum(q$event);H<-sum(est[1]*exp(est[2]*q$z)*q$time);data.frame(cluster=q$cluster[1],D=D,H=H,posterior_mean=(1+est[3]*D)/(1+est[3]*H))}));write(post,'posterior-means')
profile<-do.call(rbind,lapply(seq(.1,1.8,.05),function(ph){ff<-optim(p[1:2],function(x)nll(c(x,log(ph)),qs),method='BFGS');data.frame(phi=ph,loglik=-ff$value)}));write(profile,'phi-profile')
# 以簇为单位重新抽取；重新编号使重复抽到同簇仍是独立似然项。
B<-199;boot<-matrix(NA,B,3);conv<-rep(NA,B)
for(b in 1:B){ids<-sample(1:m,m,replace=TRUE);qq<-qs[ids];ff<-fitfun(qq,p);conv[b]<-ff$convergence;if(ff$convergence==0)boot[b,]<-c(exp(ff$par[1]),ff$par[2],exp(ff$par[3]))}
write(data.frame(replicate=1:B,lambda=boot[,1],beta=boot[,2],phi=boot[,3],convergence=conv),'cluster-bootstrap')
ci<-apply(boot,2,quantile,c(.025,.975),na.rm=TRUE)
plain<-coxph(Surv(time,event)~z,d);robust<-coxph(Surv(time,event)~z,d,cluster=cluster)
frail<-coxph(Surv(time,event)~z+frailty(cluster,distribution='gamma'),d)
# Gamma混合Poisson的计数分布；仅作独立教学机制。
yrec<-rgamma(2000,shape=1/phi,rate=1/phi);K<-rpois(2000,3*yrec);write(data.frame(id=1:2000,K=K),'recurrent-counts')
# 所有解析交互图由独立R复算。
checks<-data.frame(item=c('survivor_mean_phi.8_M2','HR_gamma_r2_phi.8_M2','HR_stable_r2_alpha.5','tau_gamma_phi.8','posterior_D2_H3','joint_gamma_S.2_tau.4','joint_stable_S.2_tau.4','twin_hazard_t5_t1.1','twin_hazard_t5_t1.4'),value=c(1/(1+.8*2),2*(1+.8*2)/(1+.8*2*2),2^.5,.8/(.8+2),(1+.8*2)/(1+.8*3),(2*.2^(-4/3)-1)^(-3/4),exp(-(2*(-log(.2))^(1/.6))^.6),.12*(1/.8+1)/(1/.8+.12*(5+1)),.12*(1/.8+1)/(1/.8+.12*(5+4))));write(checks,'analytic-checks')
sink(file.path(root,'code','chapter-22-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n教学数据；真实(lambda,beta,phi)=(.12,.7,.8)\n簇',m,'人数',nrow(d),'事件',sum(d$event),'\n');print(data.frame(parameter=names(est),estimate=unname(est),se=unname(se)));cat('多初值loglik:',-sapply(fits,`[[`,'value'),'\n数值积分/解析簇似然:',integ,closed,'\n最大数值梯度:',max(abs(score)),'\nHessian最小特征值:',min(eigen(best$hessian,symmetric=TRUE)$values),'\n');cat('簇bootstrap成功:',sum(conv==0),'/',B,'\n');print(ci);cat('Cox:普通/簇夹心/共享Gamma(不同模型与估计框架)\n');print(data.frame(model=c('ordinary','cluster robust','gamma frailty'),beta=c(coef(plain)[1],coef(robust)[1],coef(frail)[1]),se=c(sqrt(vcov(plain)[1,1]),sqrt(vcov(robust)[1,1]),sqrt(vcov(frail)[1,1]))));cat('复发计数：均值/方差',mean(K),var(K),'；理论3和10.2\n');print(checks,row.names=FALSE);cat('未运行coxme/frailtypack；未执行EM、非Gamma拟合、信息删失联合模型。\n');sink()
