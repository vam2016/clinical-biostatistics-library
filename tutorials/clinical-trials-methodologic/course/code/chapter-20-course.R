# 虚构资料与原书公开汇总量的教学计算；未复现全部原始个体临床数据
# 双室中心药量解析式；固定总剂量10，初始为空
pkX <- function(t,duration=10,gamma=.1,lambda=.1,mu=.1) {
 s<-lambda+gamma+mu; roots<-c((-s+sqrt(s*s-4*mu*gamma))/2,(-s-sqrt(s*s-4*mu*gamma))/2)
 a<-roots[1];b<-roots[2]; A<-(a+mu)/(a-b);B<-(b+mu)/(b-a);rate<-10/duration
 impulseIntegral<-function(t)rate*(A*expm1(a*t)/a+B*expm1(b*t)/b)
 impulseIntegral(t)-ifelse(t>duration,impulseIntegral(pmax(0,t-duration)),0)
}
auc<-integrate(pkX,0,Inf,rel.tol=1e-8)$value
stopifnot(abs(auc-100)<1e-5)
# 六病例KM：事件1,3,4,6；删失2,5
time <- 1:6; status <- c(1,0,1,1,0,1)
et <- time[status==1]; risk <- sapply(et,function(t)sum(time>=t)); surv <- cumprod(1-1/risk)
print(data.frame(event_time=et,risk=risk,KM=surv))
stopifnot(abs(surv[2]-.625)<1e-12,abs(surv[3]-5/12)<1e-12)
# 与已安装R survival实现对照
if(requireNamespace("survival",quietly=TRUE)) {
 fit<-survival::survfit(survival::Surv(time,status)~1)
 stopifnot(max(abs(summary(fit,times=et)$surv-surv))<1e-12)
}
# OR示例与CAP chi-square尺度
print(list(OR=49*5/(15*14),CAP_p=pchisq(c(1.29,9.18),df=1,lower.tail=FALSE),
           rate68=68/96.3,CI_rate=(68/96.3)*exp(c(-1,1)*qnorm(.975)/sqrt(68))))
# 指数两组profile似然：虚构事件与暴露
dA<-30;dB<-45;TA<-100;TB<-100
profile<-function(logH){H<-exp(logH);lb<-(dA+dB)/(H*TA+TB);la<-H*lb;dA*log(la)-la*TA+dB*log(lb)-lb*TB}
hat<-log((dA/TA)/(dB/TB));maxl<-profile(hat)
roots<-sapply(c(-1,1),function(side)uniroot(function(x)maxl-profile(x)-log(10),
 if(side<0)c(hat-3,hat)else c(hat,hat+3))$root)
print(list(profile_MLE=exp(hat),R10=exp(roots)))
# bootstrap独立病例：完整重抽样，非标签置换
set.seed(20261018); y<-rexp(100,rate=.05)
boot<-replicate(5000,median(sample(y,replace=TRUE)))
print(c(median=median(y),SE=sd(boot),quantile(boot,c(.025,.975))))
print(p.adjust(c(.005,.019,.028,.041,.2),method="BH"))
write.csv(data.frame(key=c('auc20','or20','nnt20','supportlo20','pk10','pk20','pk80'),
 value=c(auc,((.1/.9)/(.2/.8)),10,.4-.2*sqrt(2*log(8)),pkX(10),pkX(20),pkX(80))) ,
 '/private/tmp/ct-course-16-20/refs20.csv',row.names=FALSE)
