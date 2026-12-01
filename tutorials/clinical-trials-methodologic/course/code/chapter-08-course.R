# 第8章：虚构教学数据。解析计算 + 两次查看的零假设模拟。
K<-20;m<-20;rho<-.05;DE<-1+(m-1)*rho;print(c(DE=DE,Neff=K*m/DE))
a<-c(10,20,30);b<-c(12,23,31);dif<-b-a;paired<-sd(dif)/sqrt(3);independent<-sqrt(var(a)/3+var(b)/3)
print(c(diff=mean(dif),pairedSE=paired,independentSE=independent,lo=mean(dif)-qt(.975,2)*paired,hi=mean(dif)+qt(.975,2)*paired))
ci<- -.04+c(-1,1)*1.96*.015;print(c(lo=ci[1],hi=ci[2],NI=ci[1]>-.1,inferior=ci[2]<0))
set.seed(20261018); B<-100000L;z1<-rnorm(B);z2<-rnorm(B);zf<-(z1+z2)/sqrt(2)
p<-c(final=mean(zf>qnorm(.975)),unadjusted=mean(z1>qnorm(.975)|zf>qnorm(.975)),bonferroni=mean(z1>qnorm(1-.025/2)|zf>qnorm(1-.025/2)))
print(data.frame(method=names(p),rejection=unname(p),MCSE=sqrt(p*(1-p)/B)))
stopifnot(abs(DE-1.95)<1e-12,paired<independent,p['unadjusted']>p['final'])
