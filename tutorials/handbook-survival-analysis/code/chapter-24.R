# 教学两阶段指数边际+Clayton依赖；base R，非原书双胞胎资料。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261024)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch24-',n,'.csv')),row.names=FALSE)
n<-400;alpha<-1.2;Y<-rgamma(n,1/alpha,rate=1/alpha);E1<-rexp(n)/Y;E2<-rexp(n)/Y;U1<-(1+alpha*E1)^(-1/alpha);U2<-(1+alpha*E2)^(-1/alpha)
T1<- -log(U1)/.1;T2<- -log(U2)/.15;C1<-pmin(15,rexp(n,.025));C2<-pmin(15,rexp(n,.025));d<-data.frame(pair=1:n,x1=pmin(T1,C1),x2=pmin(T2,C2),d1=as.integer(T1<=C1),d2=as.integer(T2<=C2));wcsv(d,'pairs')
loglik<-function(a,q,l1,l2){lu<- -l1*q$x1;lv<- -l2*q$x2;D<-q$d1+q$d2;logR<-log(exp(-a*lu)+exp(-a*lv)-1);sum(q$d1*log(l1)+q$d2*log(l2)-a*(q$d1*lu+q$d2*lv)+(q$d1*q$d2)*log1p(a)-(1/a+D)*logR)}
fit<-function(q){l1<-sum(q$d1)/sum(q$x1);l2<-sum(q$d2)/sum(q$x2);aa<-optimize(function(a)-loglik(a,q,l1,l2),c(.001,8))$minimum;c(lambda1=l1,lambda2=l2,alpha=aa,tau=aa/(aa+2))};est<-fit(d)
B<-199;boot<-t(replicate(B,fit(d[sample(1:n,n,replace=TRUE),])));wcsv(data.frame(replicate=1:B,boot),'pair-bootstrap');writeLines(paste0('window.HSA24Bootstrap=[',paste(apply(boot,1,function(r)paste0('[',paste(format(r,digits=15,trim=TRUE),collapse=','),']')),collapse=','),'];'),file.path(root,'assets','chapter24-data.js'))
# 错把第一阶段已知时的逆曲率，与重新拟合两阶段的bootstrap分开报告。
h<-1e-4;a0<-est[3];curveSE<-sqrt(1/(-(loglik(a0+h,d,est[1],est[2])-2*loglik(a0,d,est[1],est[2])+loglik(a0-h,d,est[1],est[2]))/h^2))
# 全部四种删失贡献的数值导数核对：边际事件密度另乘，不能把S当作所有贡献。
C<-function(u,v,a)(u^(-a)+v^(-a)-1)^(-1/a);u<-.4;v<-.6;h<-1e-4;aa<-1.2;r<-u^(-aa)+v^(-aa)-1
num<-c(C(u,v,aa),(C(u+h,v,aa)-C(u-h,v,aa))/(2*h),(C(u,v+h,aa)-C(u,v-h,aa))/(2*h),(C(u+h,v+h,aa)-C(u+h,v-h,aa)-C(u-h,v+h,aa)+C(u-h,v-h,aa))/(4*h*h))
ana<-c(r^(-1/aa),u^(-aa-1)*r^(-1/aa-1),v^(-aa-1)*r^(-1/aa-1),(1+aa)*(u*v)^(-aa-1)*r^(-1/aa-2));stopifnot(max(abs(num-ana))<1e-6);wcsv(data.frame(pattern=c('00','10','01','11'),analytic=ana,finite_difference=num),'derivatives')
# 单独完全观察的教学样本，用于秩依赖；不把本模拟被删失的真T当可见资料拟合。
ny<-rgamma(300,1/alpha,rate=1/alpha);A<-rexp(300)/ny;Bv<-rexp(300)/ny;tau_rank<-cor(A,Bv,method='kendall')
# 相同τ的局部关联与家族参数；Frank参数b=-log(原书alpha)。
franktau<-function(b){1-4/b+4/b^2*integrate(function(t)ifelse(abs(t)<1e-8,1,t/expm1(t)),0,b)$value}
ref<-list();for(tau in c(.1,.2,.4,.7)){b<-uniroot(function(b)franktau(b)-tau,c(.001,30),tol=1e-11)$root;for(s in c(.05,.2,.5,.9)){a<-2*tau/(1-tau);al<-1-tau;ref[[length(ref)+1]]<-data.frame(tau=tau,s=s,clayton=1+a,frank=b*s/(-expm1(-b*s)),gumbel=1+(1-al)/(-al*log(s)),frank_b=b)}};wcsv(do.call(rbind,ref),'cross-ratio-checks')
sink(file.path(root,'code','chapter-24-results.txt'));cat(R.version.string,'\n400对教学资料，事件数:',sum(d$d1),sum(d$d2),'\n真值(.1,.15,1.2)，两阶段估计\n');print(est);cat('仅固定边际曲率SE(alpha):',curveSE,'；两阶段bootstrap SE:',sd(boot[,3]),'\n');print(apply(boot,2,quantile,c(.025,.975)));cat('四种删失贡献导数最大差',max(abs(num-ana)),'\n独立完全观察300对Kendall tau:',tau_rank,'理论',alpha/(alpha+2),'\n');cat('未重拟合NAS-NRC双胞胎；未执行半参数Cox边际、三模型正式GOF或原书乘子过程检验。\n');sink()
