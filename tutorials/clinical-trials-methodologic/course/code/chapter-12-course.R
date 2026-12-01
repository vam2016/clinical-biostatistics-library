# 第12章：教学模型，不是患者给药程序。不执行完整CRM或EWOC。
target <- 60+qlogis(.3)/.06
up <- function(p) (1-p)^3+3*p*(1-p)^5
pava <- function(v,w) {
 b<-list()
 for(i in seq_along(v)){
  b[[length(b)+1]]<-list(lo=i,hi=i,sum=v[i]*w[i],weight=w[i])
  while(length(b)>1){
   j<-length(b);a<-b[[j-1]];z<-b[[j]]
   if(a$sum/a$weight<=z$sum/z$weight) break
   b<-c(b[seq_len(j-2)],list(list(lo=a$lo,hi=z$hi,sum=a$sum+z$sum,weight=a$weight+z$weight)))
  }
 }
 ans<-numeric(length(v));for(z in b)ans[z$lo:z$hi]<-z$sum/z$weight
 ans
}
pooled<-pava(c(.25,.22,.27,.40,.32),c(3,6,6,6,3))
grid<-expand.grid(a=-1:1,b=-1:1)
M<-with(grid,cbind(1,a,b,a^2,a*b,b^2,a^3,a^2*b,a*b^2,b^3))
print(c(inverse=target,up30=up(.3),ewoc_q25=qlnorm(.25,log(60),.25),design_rank=qr(M)$rank,columns=ncol(M)))
print(pooled)
# 简化包络/外部知识敏感性：只抽参数，不拟合真实数据。
# 并非原书完整包络算法，也不宣称模型给出的分位是校准过的患者剂量。
set.seed(20261018)
B<-10000; d50<-runif(B,50,70); slope<-runif(B,.04,.08)
dose<-d50+qlogis(.3)/slope
print(c(repetitions=B,quantile(dose,c(.1,.5,.9))))
# 单剂量解析与相同规则的Monte Carlo交叉检查。
set.seed(20261019)
first<-rbinom(100000,3,.3);second<-rbinom(100000,3,.3)
selected<-(first==0)|(first==1 & second==0)
rate<-mean(selected);print(c(up_sim=rate,MCSE=sqrt(rate*(1-rate)/length(selected))))
stopifnot(abs(pooled[1]-.23)<1e-12,qr(M)$rank<ncol(M),abs(rate-up(.3))<.01)
